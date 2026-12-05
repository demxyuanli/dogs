//! `TopoDSToStep_MakeTessellatedItem` (`TopoDSToStep_MakeTessellatedItem.cxx`).

use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_core::poly::poly_triangulation::PolyTriangulation;
use occt_core::poly::Triangulation;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Face, Shell};
use occt_topo::topo_tools::explorer_shapes;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeTessellatedItem`.
pub struct MakeTessellatedItem {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl Default for MakeTessellatedItem {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeTessellatedItem {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            value: None,
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }

    /// `Init(Face, …)` (`cxx:118-195`).
    pub fn init_face(
        &mut self,
        face: &Face,
        tool: &Tool,
        fp: &FinderProcess,
        prefer_surface_set: bool,
        factors: &StepDataFactors,
    ) {
        self.init_face_with_progress(
            face,
            tool,
            fp,
            prefer_surface_set,
            factors,
            &ProgressRange::default(),
        )
    }

    /// `Init(Face, …, theProgress)` (`cxx:118-195`).
    pub fn init_face_with_progress(
        &mut self,
        face: &Face,
        tool: &Tool,
        fp: &FinderProcess,
        prefer_surface_set: bool,
        factors: &StepDataFactors,
        the_progress: &ProgressRange,
    ) {
        let _ = fp;
        self.root.done = false;
        self.value = None;

        // `if (theProgress.UserBreak()) return;` (`cxx:126-129`).
        if the_progress.user_break() {
            return;
        }

        let Some(mesh) = BRepTool::face_triangulation(face) else {
            // OCCT: `Face not mapped to TessellatedItem` warning on FinderProcess.
            return;
        };

        let (coords, normals, indices, trias, nb_nodes) =
            init_triangulation_payload(&mesh, factors.length_factor);

        let has_geom_link = tool.is_bound(&face.0);
        let mut geom_link = StepGeomItem::new("FACE_OR_SURFACE");
        if has_geom_link {
            if let Some(topo) = tool.find(&face.0) {
                geom_link.push_ref(topo);
            }
        }

        let item = if has_geom_link {
            let mut face_item = StepGeomItem::new("TRIANGULATED_FACE");
            face_item.push_ref(coords);
            face_item.reals.push(nb_nodes as f64);
            face_item.push_ref(normals);
            face_item.reals.push(if has_geom_link { 1.0 } else { 0.0 });
            face_item.push_ref(Arc::new(geom_link));
            face_item.push_ref(indices);
            face_item.push_ref(trias);
            face_item
        } else if prefer_surface_set {
            let mut surf = StepGeomItem::new("TRIANGULATED_SURFACE_SET");
            surf.push_ref(coords);
            surf.reals.push(nb_nodes as f64);
            surf.push_ref(normals);
            surf.push_ref(indices);
            surf.push_ref(trias);
            surf
        } else {
            let mut face_item = StepGeomItem::new("TRIANGULATED_FACE");
            face_item.push_ref(coords);
            face_item.reals.push(nb_nodes as f64);
            face_item.push_ref(normals);
            face_item.reals.push(0.0);
            face_item.push_ref(Arc::new(geom_link));
            face_item.push_ref(indices);
            face_item.push_ref(trias);
            face_item
        };

        self.value = Some(Arc::new(item));
        self.root.done = true;
    }

    /// `Init(Shell, …)` (`cxx:201-271`).
    pub fn init_shell(
        &mut self,
        shell: &Shell,
        tool: &Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
    ) {
        self.init_shell_with_progress(shell, tool, fp, factors, &ProgressRange::default())
    }

    /// `Init(Shell, …, theProgress)` (`cxx:201-271`).
    pub fn init_shell_with_progress(
        &mut self,
        shell: &Shell,
        tool: &Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        the_progress: &ProgressRange,
    ) {
        self.root.done = false;
        self.value = None;

        // `if (theProgress.UserBreak()) return;` (`cxx:210-213`).
        if the_progress.user_break() {
            return;
        }

        // `for (anExp.Init(theShell, TopAbs_FACE); anExp.More(); anExp.Next(), ++aNbFaces)`
        // (`cxx:217-219`) — the face count sizes the scope below.
        let face_shapes = explorer_shapes(&shell.0, occt_topo::abs::ShapeType::Face);
        // `Message_ProgressScope aPS(theProgress, nullptr, aNbFaces)` (`cxx:221`).
        let a_ps = ProgressScope::new(the_progress, None, face_shapes.len() as f64, false);

        let mut tess_faces: Vec<Arc<StepGeomItem>> = Vec::new();
        for fsh in face_shapes {
            // `anExp.More() && aPS.More()`, `anExp.Next(), aPS.Next()` (`cxx:224`).
            if !a_ps.more() {
                break;
            }
            let a_face_range = a_ps.next_step();
            let Some(face) = Face::wrap(fsh) else {
                continue;
            };
            let mut mk = MakeTessellatedItem::new();
            mk.init_face_with_progress(&face, tool, fp, false, factors, &a_face_range);
            if mk.is_done() {
                if let Some(v) = mk.value() {
                    tess_faces.push(v);
                }
            }
        }
        if tess_faces.is_empty() {
            return;
        }

        let mut items = StepGeomItem::new("TESSELLATED_STRUCTURED_ITEM_LIST");
        for f in &tess_faces {
            items.push_ref(f.clone());
        }

        let mut tess_shell = StepGeomItem::new("TESSELLATED_SHELL");
        tess_shell.push_ref(Arc::new(items));
        let has_topo_link = tool.is_bound(&shell.0);
        tess_shell.reals.push(if has_topo_link { 1.0 } else { 0.0 });
        if has_topo_link {
            if let Some(fs) = tool.find(&shell.0) {
                tess_shell.push_ref(fs);
            }
        }

        self.value = Some(Arc::new(tess_shell));
        self.root.done = true;
    }
}

/// `InitTriangulation` (`cxx:41-78`): coordinates / normals / pnindex / triangles
/// scaled by `1/LengthFactor`.
fn init_triangulation_payload(
    mesh: &Triangulation,
    length_factor: f64,
) -> (
    Arc<StepGeomItem>,
    Arc<StepGeomItem>,
    Arc<StepGeomItem>,
    Arc<StepGeomItem>,
    usize,
) {
    let factor = if length_factor > 0.0 {
        length_factor
    } else {
        1.0
    };
    let mut poly = PolyTriangulation::from_basic(mesh);
    if !poly.has_normals() {
        poly.compute_normals();
    }

    let nb_nodes = poly.nb_nodes();
    let mut coords = StepGeomItem::new("COORDINATES_LIST");
    let mut points = StepGeomItem::new("CARTESIAN_POINT_LIST");
    for i in 0..nb_nodes {
        let p = poly.node(i);
        let mut cp = StepGeomItem::new("CARTESIAN_POINT");
        cp.reals
            .extend([p.x() / factor, p.y() / factor, p.z() / factor]);
        points.push_ref(Arc::new(cp));
    }
    coords.push_ref(Arc::new(points));

    let mut normals = StepGeomItem::new("NORMALS");
    for i in 0..nb_nodes {
        let n = poly.normal_opt(i).unwrap_or_else(|| occt_core::gp::GpPnt::new(0.0, 0.0, 1.0));
        normals.reals.extend([n.x(), n.y(), n.z()]);
    }

    let mut indices = StepGeomItem::new("PNINDEX");
    for i in 0..nb_nodes {
        indices.reals.push((i + 1) as f64);
    }

    let mut trias = StepGeomItem::new("TRIANGLES");
    for t in 0..poly.nb_triangles() {
        let tr = poly.triangle(t);
        // OCCT stores 1-based node indices (`cxx:74-76`).
        trias
            .reals
            .extend([(tr.n0 + 1) as f64, (tr.n1 + 1) as f64, (tr.n2 + 1) as f64]);
    }

    (
        Arc::new(coords),
        Arc::new(normals),
        Arc::new(indices),
        Arc::new(trias),
        nb_nodes,
    )
}

/// Convenience: face init returning the tessellated item when done.
pub fn make_tessellated_face(
    face: &Face,
    tool: &Tool,
    fp: &FinderProcess,
    prefer_surface_set: bool,
    factors: &StepDataFactors,
    the_progress: &ProgressRange,
) -> Option<Arc<StepGeomItem>> {
    let mut mk = MakeTessellatedItem::new();
    mk.init_face_with_progress(face, tool, fp, prefer_surface_set, factors, the_progress);
    mk.value()
}

/// Convenience: shell init.
pub fn make_tessellated_shell(
    shell: &Shell,
    tool: &Tool,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    the_progress: &ProgressRange,
) -> Option<Arc<StepGeomItem>> {
    let mut mk = MakeTessellatedItem::new();
    mk.init_shell_with_progress(shell, tool, fp, factors, the_progress);
    mk.value()
}
