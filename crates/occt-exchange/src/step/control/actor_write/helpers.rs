//! Helpers from `STEPControl_ActorWrite.cxx` (hasGeometry / IsManifold /
//! UsedTolerance / getNMSSR / separateShape / mergeInfo / transferVertex).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::brep_tool::BRepTool;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Compound, Edge, Face, TopoShape};
use occt_topo::topo_tools::{
    children_keep_orientation, explorer_shapes, explorer_shapes_avoiding, is_same, shapes_of,
    AncestorMap,
};

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Msg;
use crate::if_select::interface::ModelEntity;
use crate::transfer::binder::{BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::super::write_params::{StepDataFactors, StepWriteParams};

/// STEP representation / topology item bound into FinderProcess.
///
/// Carries nested refs and numeric fields so TopoDSToStep makers emit real
/// geometry trees (CARTESIAN_POINT / DIRECTION / EDGE_CURVE / ...) instead of
/// bare type-name drafts.
#[derive(Debug, Clone)]
pub struct StepGeomItem {
    pub type_name: String,
    pub entity_id: Option<EntityId>,
    /// Nested STEP items (Init attributes that are entity refs).
    pub refs: Vec<Arc<StepGeomItem>>,
    /// Numeric / boolean payload (coords, scale, same_sense as 0/1).
    pub reals: Vec<f64>,
    pub name: String,
}

impl StepGeomItem {
    pub fn new(type_name: impl Into<String>) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: None,
            refs: Vec::new(),
            reals: Vec::new(),
            name: String::new(),
        }
    }

    pub fn with_id(type_name: impl Into<String>, id: EntityId) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: Some(id),
            refs: Vec::new(),
            reals: Vec::new(),
            name: String::new(),
        }
    }

    pub fn with_refs(mut self, refs: Vec<Arc<StepGeomItem>>) -> Self {
        self.refs = refs;
        self
    }

    pub fn with_reals(mut self, reals: Vec<f64>) -> Self {
        self.reals = reals;
        self
    }

    pub fn push_ref(&mut self, r: Arc<StepGeomItem>) {
        self.refs.push(r);
    }

    pub fn as_entity(&self) -> ModelEntity {
        ModelEntity::new(self.type_name.clone(), Arc::new(self.clone()) as _)
    }
}

/// `hasGeometry` (`ActorWrite.cxx:163-214`).
pub fn has_geometry(shape: &TopoShape) -> bool {
    match shape.shape_type() {
        ShapeType::Vertex => true,
        ShapeType::Edge => {
            let Some(edge) = Edge::wrap(shape.clone()) else {
                return false;
            };
            if BRepTool::edge_curve(&edge).is_some() {
                return true;
            }
            if BRepTool::edge_polygon3d(&edge).is_some() {
                return true;
            }
            // Residual: CurveOnSurface / Regularity / PolygonOnTriangulation
            // without a 3d curve (ActorWrite.cxx:179-181).
            false
        }
        ShapeType::Face => {
            let Some(face) = Face::wrap(shape.clone()) else {
                return false;
            };
            BRepTool::face_surface(&face).is_some()
        }
        _ => {
            for sub in children_keep_orientation(shape) {
                if !has_geometry(&sub) {
                    return false;
                }
            }
            true
        }
    }
}

/// `IsManifoldShape` (`ActorWrite.cxx:222-275`).
pub fn is_manifold_shape(shape: &TopoShape) -> bool {
    let b = TopoBuilder::new();
    let mut direct = Compound::new();
    for child in children_keep_orientation(shape) {
        if child.shape_type() != ShapeType::Compound {
            b.add_compound(&mut direct, &child);
        }
    }
    let map = AncestorMap::map_shapes_and_ancestors(&direct.0, ShapeType::Edge, ShapeType::Face);
    for i in 0..map.length() {
        let edge_sh = map.find_key(i);
        if let Some(edge) = Edge::wrap(edge_sh.clone()) {
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
        }
        if map.ancestors(i).len() > 2 {
            return false;
        }
    }
    true
}

/// `UsedTolerance` (`ActorWrite.cxx:664-691`).
pub fn used_tolerance(params: &StepWriteParams, mytoler: f64, _shape: &TopoShape) -> f64 {
    let mut tol = mytoler;
    let tolmod = params.write_precision_mode;
    if tol <= 0.0 && tolmod == 2 {
        tol = params.write_precision_val;
    }
    if tol <= 0.0 {
        // ShapeAnalysis_ShapeTolerance residual: use write_precision_val / default.
        tol = params.write_precision_val;
        if tol <= 0.0 {
            tol = 1.0e-7;
        }
        tol = Msg::intervalled(tol * 1.5, 3, false);
    }
    if tol == 0.0 {
        tol = 1.0e-7;
    }
    tol
}

/// `getNMSSRForGroup` (`ActorWrite.cxx:292-331`).
pub fn get_nmssr_for_group(
    shape_group: Option<&[TopoShape]>,
    fp: &FinderProcess,
) -> (Arc<StepGeomItem>, bool) {
    if let Some(group) = shape_group {
        for sh in group {
            if let Some(binder) = result_from_shape(fp, sh) {
                if let Some(item) = typed_geom_item(&binder) {
                    if item.type_name.contains("NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION") {
                        return (Arc::new(item), false);
                    }
                }
            }
        }
    }
    (
        Arc::new(StepGeomItem::new(
            "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        )),
        true,
    )
}

/// `mergeInfoForNM` (`ActorWrite.cxx:337-370`).
///
/// Remaps FACE binders from ShapeProcess_ShapeContext::Map originals onto
/// healed result shapes when a context is supplied.
pub fn merge_info_for_nm(fp: &FinderProcess, info: Option<&dyn std::any::Any>) {
    let Some(info) = info else {
        return;
    };
    let Some(ctx) = info.downcast_ref::<occt_topo::shape_process::ShapeProcessShapeContext>() else {
        return;
    };
    for (orig, res) in ctx.map().pairs() {
        if orig.shape_type() != ShapeType::Face {
            continue;
        }
        let Some(orig_binder) = result_from_shape(fp, orig) else {
            continue;
        };
        let res_mapper = shape_mapper(res.clone());
        fp.bind(res_mapper, orig_binder);
    }
}

/// `separateShapeToSoloVertex` (`ActorWrite.cxx:374-404`).
pub fn separate_shape_to_solo_vertex(shape: &TopoShape, vertices: &mut Vec<TopoShape>) -> bool {
    match shape.shape_type() {
        ShapeType::Compound => {
            for sub in children_keep_orientation(shape) {
                if !separate_shape_to_solo_vertex(&sub, vertices) {
                    return false;
                }
            }
            true
        }
        ShapeType::Vertex => {
            vertices.push(shape.clone());
            true
        }
        _ => {
            vertices.clear();
            false
        }
    }
}

/// `transferVertex` (`ActorWrite.cxx:746-776`).
pub fn transfer_vertex(
    fp: &FinderProcess,
    gss: &mut Vec<StepGeomItem>,
    shape: &TopoShape,
    factors: &StepDataFactors,
) -> bool {
    use occt_topo::shape::Vertex;
    let Some(v) = Vertex::wrap(shape.clone()) else {
        return false;
    };
    let mut tool = crate::step::topo_to_step::Tool::new(false, 1);
    let mut mk = crate::step::topo_to_step::MakeStepVertex::new();
    mk.init(&v, &mut tool, fp, factors, 0);
    if let Some(item) = mk.value() {
        gss.push((*item).clone());
        true
    } else {
        false
    }
}

pub fn transient_result(item: Arc<dyn std::any::Any + Send + Sync>) -> BinderHandle {
    let b = SimpleBinderOfTransient::new();
    b.set_result(item);
    b
}

pub fn typed_geom_item(binder: &BinderHandle) -> Option<StepGeomItem> {
    let simple = binder
        .as_any()
        .downcast_ref::<SimpleBinderOfTransient>()?;
    let res = simple.result()?;
    if let Some(item) = res.downcast_ref::<StepGeomItem>() {
        return Some(item.clone());
    }
    if let Some(ent) = res.downcast_ref::<ModelEntity>() {
        return Some(StepGeomItem::new(ent.type_name.clone()));
    }
    None
}

pub fn shape_mapper(shape: TopoShape) -> FinderHandle {
    ShapeMapper::new(shape)
}

pub fn collect_by_type(shape: &TopoShape, ty: ShapeType) -> Vec<TopoShape> {
    explorer_shapes(shape, ty)
}

pub fn collect_by_type_avoiding(
    shape: &TopoShape,
    ty: ShapeType,
    avoid: ShapeType,
) -> Vec<TopoShape> {
    explorer_shapes_avoiding(shape, ty, avoid)
}

pub fn direct_children(shape: &TopoShape) -> Vec<TopoShape> {
    children_keep_orientation(shape)
}

pub fn make_compound_of(shapes: &[TopoShape]) -> TopoShape {
    let b = TopoBuilder::new();
    b.make_compound_of(shapes).0
}

pub fn same_shape(a: &TopoShape, b: &TopoShape) -> bool {
    is_same(a, b)
}

pub fn shells_of_solid(solid: &TopoShape) -> Vec<TopoShape> {
    shapes_of(solid, ShapeType::Shell)
}
