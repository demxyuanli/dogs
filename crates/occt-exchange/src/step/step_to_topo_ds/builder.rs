//! `StepToTopoDS_Builder` (`StepToTopoDS_Builder.cxx`) — ActorRead Init arms.
//!
//! Dispatches geometric representation item types onto `Resolver` /
//! `StepToGeom` paths matching `Init(ManifoldSolidBrep|...|GeometricSet|
//! EdgeBased|FaceBased|Tessellated*)` in `cxx:119-1054` and ActorRead
//! `TransferEntity` (`STEPControl_ActorRead.cxx:1773-1968`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_geom::{Curve, Surface};
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Edge, Face, TopoShape};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::decode_step_geom_handles;
use crate::step::step_to_geom::{make_curve, make_surface, CurveInput, SurfaceInput};
use crate::step::transfer::{parse_ref_list, Record, Resolver};
use crate::transfer_brep::ShapeBinder;

/// `StepToTopoDS_BuilderError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BuilderError {
    BuilderDone,
    NoFaceMapped,
    #[default]
    BuilderOther,
}

/// `StepToTopoDS_Builder`.
#[derive(Debug, Default)]
pub struct Builder {
    done: bool,
    error: BuilderError,
    value: Option<TopoShape>,
    precision: f64,
    max_tol: f64,
    warnings: Vec<String>,
}

impl Builder {
    pub fn new() -> Self {
        Self {
            done: false,
            error: BuilderError::BuilderOther,
            value: None,
            precision: 1.0e-7,
            max_tol: 1.0,
            warnings: Vec::new(),
        }
    }

    pub fn set_precision(&mut self, p: f64) {
        self.precision = p;
    }

    pub fn set_max_tol(&mut self, t: f64) {
        self.max_tol = t;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn value(&self) -> Option<&TopoShape> {
        self.value.as_ref()
    }

    pub fn error(&self) -> BuilderError {
        self.error
    }

    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// ActorRead `TransferBRep_ShapeBinder` from Init result
    /// (`ActorRead.cxx:1947-1949`): binder with shape when done, else empty binder.
    pub fn to_shape_binder(&self) -> ShapeBinder {
        if self.done {
            if let Some(shape) = self.value.clone() {
                let binder = ShapeBinder::with_shape(shape);
                for w in &self.warnings {
                    binder.as_binder_handle().add_warning(w);
                }
                return binder;
            }
        }
        let binder = ShapeBinder::new();
        for w in &self.warnings {
            binder.as_binder_handle().add_warning(w);
        }
        binder
    }

    fn configure_resolver(&self, resolver: &mut Resolver<'_>, factors: &StepDataFactors) {
        if factors.length_factor > 0.0 {
            resolver.length_factor = factors.length_factor;
        }
        if factors.plane_angle_factor > 0.0 {
            resolver.plane_angle_factor = factors.plane_angle_factor;
        }
        if self.precision > 0.0 {
            resolver.precision = self.precision;
        }
        let _ = self.max_tol;
    }

    /// `Init` for a geometric representation item identified by file entity id
    /// and type name (`ActorRead.cxx:1822-1913` kind switch).
    pub fn init_geometric_item(
        &mut self,
        file_id: usize,
        type_name: &str,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        let ty = type_name.to_ascii_uppercase();
        if ty.contains("GEOMETRIC_SET") || ty.contains("GEOMETRIC_CURVE_SET") {
            self.init_geometric_set(file_id, records, factors);
            return;
        }
        if ty.contains("EDGE_BASED_WIREFRAME_MODEL") {
            self.init_edge_based(file_id, records, factors);
            return;
        }
        if ty.contains("FACE_BASED_SURFACE_MODEL") {
            self.init_face_based(file_id, records, factors);
            return;
        }
        if ty.contains("TESSELLATED_") {
            self.init_tessellated(file_id, &ty, records, factors);
            return;
        }

        let supported = ty.contains("FACETED_BREP")
            || ty.contains("BREP_WITH_VOIDS")
            || ty.contains("MANIFOLD_SOLID_BREP")
            || ty.contains("SHELL_BASED_SURFACE_MODEL")
            || ty == "CLOSED_SHELL"
            || ty == "OPEN_SHELL"
            || ty == "ADVANCED_FACE"
            || ty.contains("FACE_SURFACE");

        if !supported {
            self.done = false;
            self.error = BuilderError::BuilderOther;
            self.value = None;
            return;
        }

        let mut resolver = Resolver::new(records);
        self.configure_resolver(&mut resolver, factors);
        match resolver.resolve_shape(file_id) {
            Ok(shape) => {
                self.value = Some(shape);
                self.done = true;
                self.error = BuilderError::BuilderDone;
            }
            Err(_) => {
                self.value = None;
                self.done = false;
                self.error = BuilderError::BuilderOther;
            }
        }
    }

    /// `Init(GeometricSet)` (`cxx:702-897`): compound of mapped elements.
    pub fn init_geometric_set(
        &mut self,
        file_id: usize,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        self.value = None;
        self.done = false;
        self.warnings.clear();

        let Some(rec) = records.get(&file_id) else {
            self.error = BuilderError::BuilderOther;
            return;
        };
        // Elements list is typically args[1].
        let elems = rec
            .args
            .get(1)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        let nb_elem = elems.len();

        let mut resolver = Resolver::new(records);
        self.configure_resolver(&mut resolver, factors);
        let typed = decode_step_geom_handles(records);
        let b = TopoBuilder::new();
        let mut members: Vec<TopoShape> = Vec::new();

        for (i, &eid) in elems.iter().enumerate() {
            let Some(ent_rec) = records.get(&eid) else {
                self.warnings
                    .push(format!("Entity {} is a Null entity", i + 1));
                continue;
            };
            let ty = ent_rec.type_name.to_ascii_uppercase();

            // Cache hit (`cxx:725-729`): shape already bound under this id.
            if let Some(cached) = resolver.shape_cache.borrow().get(&eid).cloned() {
                members.push(cached);
                continue;
            }

            let mut res: Option<TopoShape> = None;

            // Curve arm (`cxx:740-796`), including CompositeCurve (`cxx:744-771`).
            if ty == "COMPOSITE_CURVE" {
                res = translate_composite_curve_lite(&b, eid, &typed, factors, &mut self.warnings);
            } else if is_curve_type(&ty) {
                if let Ok(c) = resolver.resolve_curve(eid) {
                    res = Some(edge_from_curve(&b, c));
                } else if let Some(h) = typed.get(&eid) {
                    if let Some(input) = CurveInput::from_handle(h) {
                        if let Some(c) = make_curve(&input, factors) {
                            res = Some(edge_from_curve(&b, c));
                        }
                    }
                }
            } else if ty == "CARTESIAN_POINT" {
                // Point arm (`cxx:799-811`).
                if let Ok(p) = resolver.resolve_point(eid) {
                    res = Some(b.make_vertex(p, 0.0).0);
                }
            } else if ty == "RECTANGULAR_COMPOSITE_SURFACE" {
                // `cxx:834-854`: compound of TranslateBoundedSurf on patches.
                res = translate_rectangular_composite(&b, eid, &typed, factors, self.precision);
            } else if ty == "CURVE_BOUNDED_SURFACE" {
                // Full TranslateCurveBoundedSurface is UNPORTED; try basis as
                // bounded surface when typed MakeSurface succeeds (`cxx:819-831`).
                if let Some(h) = typed.get(&eid) {
                    if let Some(cbs) = h.as_curve_bounded_surface() {
                        if let Some(input) = SurfaceInput::from_handle(&cbs.basis_surface) {
                            if let Some(surf) = make_surface(&input, factors) {
                                res = translate_bounded_surf(&b, surf, self.precision);
                            }
                        }
                    }
                }
            } else if is_surface_type(&ty) {
                // Surface arm (`cxx:814-860`): TranslateBoundedSurf for bounded.
                if let Ok(surf) = resolver.resolve_surface(eid) {
                    res = translate_bounded_surf(&b, surf, self.precision);
                } else if let Some(h) = typed.get(&eid) {
                    if let Some(input) = SurfaceInput::from_handle(h) {
                        if let Some(surf) = make_surface(&input, factors) {
                            res = translate_bounded_surf(&b, surf, self.precision);
                        }
                    }
                }
            } else if ty.contains("MANIFOLD")
                || ty.contains("SHELL")
                || ty.contains("FACETED")
                || ty.contains("BREP")
                || ty == "ADVANCED_FACE"
                || ty.contains("FACE_SURFACE")
            {
                // Nested GRI (`cxx:862-878`).
                if let Ok(s) = resolver.resolve_shape(eid) {
                    res = Some(s);
                }
            } else {
                self.warnings.push(format!(
                    "Entity is not a Curve, Point, Surface or GeometricRepresentationItem (#{eid})"
                ));
            }

            if let Some(r) = res {
                members.push(r);
            } else {
                self.warnings
                    .push(format!("Entity not mapped to TopoDS (#{eid})"));
            }
        }

        let compound = b.make_compound_of(&members);
        self.value = Some(compound.0);
        // OCCT: `myError = BuilderDone; done = true` even for empty compound (`cxx:894-896`).
        self.error = BuilderError::BuilderDone;
        self.done = true;
        let _ = nb_elem;
    }

    /// `Init(EdgeBasedWireframeModel)` (`cxx:490-571`).
    pub fn init_edge_based(
        &mut self,
        file_id: usize,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        self.value = None;
        self.done = false;
        self.warnings.clear();

        let Some(rec) = records.get(&file_id) else {
            self.error = BuilderError::BuilderOther;
            return;
        };
        let boundary = rec
            .args
            .get(1)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        if boundary.is_empty() {
            self.warnings
                .push("List of boundaries is empty".to_string());
            self.error = BuilderError::BuilderOther;
            return;
        }

        let mut resolver = Resolver::new(records);
        self.configure_resolver(&mut resolver, factors);
        let b = TopoBuilder::new();
        let mut result: Option<TopoShape> = None;
        let mut compound_members: Vec<TopoShape> = Vec::new();

        for &ces_id in &boundary {
            let Some(ces) = records.get(&ces_id) else {
                continue;
            };
            let edges = ces
                .args
                .get(1)
                .map(|s| parse_ref_list(s))
                .unwrap_or_default();
            if edges.is_empty() {
                self.warnings
                    .push("No edges in connected_edge_set".to_string());
                continue;
            }
            let mut wire_edges: Vec<Edge> = Vec::new();
            for &eid in &edges {
                let Some(erec) = records.get(&eid) else {
                    continue;
                };
                if let Ok(shape) = resolver.resolve_edge(erec) {
                    if let Some(e) = Edge::wrap(shape) {
                        wire_edges.push(e);
                    }
                }
            }
            if wire_edges.is_empty() {
                continue;
            }
            let wire = b.make_wire(&wire_edges);
            compound_members.push(wire.0.clone());
            if result.is_none() {
                result = Some(wire.0);
            } else {
                result = Some(b.make_compound_of(&compound_members).0);
            }
        }

        // OCCT: `myError = (myResult.IsNull() ? BuilderDone : BuilderOther)` (`cxx:566`)
        // — inverted relative to usual Done semantics; `done = !myResult.IsNull()`.
        match result {
            Some(s) => {
                self.value = Some(s);
                self.error = BuilderError::BuilderOther;
                self.done = true;
            }
            None => {
                self.value = None;
                self.error = BuilderError::BuilderDone;
                self.done = false;
            }
        }
    }

    /// `Init(FaceBasedSurfaceModel)` (`cxx:578-661`).
    pub fn init_face_based(
        &mut self,
        file_id: usize,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        self.value = None;
        self.done = false;
        self.warnings.clear();

        let Some(rec) = records.get(&file_id) else {
            self.error = BuilderError::BuilderOther;
            return;
        };
        let boundary = rec
            .args
            .get(1)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        if boundary.is_empty() {
            self.warnings.push("List of faces is empty".to_string());
            self.error = BuilderError::BuilderOther;
            return;
        }

        let mut resolver = Resolver::new(records);
        self.configure_resolver(&mut resolver, factors);
        let b = TopoBuilder::new();
        let mut result: Option<TopoShape> = None;
        let mut compound_members: Vec<TopoShape> = Vec::new();

        for &cfs_id in &boundary {
            let Some(cfs) = records.get(&cfs_id) else {
                continue;
            };
            let faces = cfs
                .args
                .get(1)
                .map(|s| parse_ref_list(s))
                .unwrap_or_default();
            if faces.is_empty() {
                self.warnings
                    .push("No faces in connected_face_set".to_string());
                continue;
            }
            let mut shell_faces: Vec<Face> = Vec::new();
            for &fid in &faces {
                let Some(frec) = records.get(&fid) else {
                    continue;
                };
                if let Ok(shape) = resolver.resolve_face(frec) {
                    if let Some(f) = Face::wrap(shape) {
                        shell_faces.push(f);
                    }
                }
            }
            if shell_faces.is_empty() {
                continue;
            }
            let shell = b.make_shell(&shell_faces);
            compound_members.push(shell.0.clone());
            if result.is_none() {
                result = Some(shell.0);
            } else {
                result = Some(b.make_compound_of(&compound_members).0);
            }
        }

        // Same inverted error convention as EdgeBased (`cxx:657-658`).
        match result {
            Some(s) => {
                self.value = Some(s);
                self.error = BuilderError::BuilderOther;
                self.done = true;
            }
            None => {
                self.value = None;
                self.error = BuilderError::BuilderDone;
                self.done = false;
            }
        }
    }

    /// `Init(TessellatedSolid|Shell|Face|SurfaceSet)` (`cxx:905-1054`).
    pub fn init_tessellated(
        &mut self,
        file_id: usize,
        type_name: &str,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        self.value = None;
        self.done = false;
        self.error = BuilderError::BuilderOther;
        self.warnings.clear();

        if !records.contains_key(&file_id) {
            return;
        }
        match super::translate_tessellated::init_tessellated_shape(
            file_id, type_name, records, factors,
        ) {
            Ok((shape, warns)) => {
                self.warnings.extend(warns);
                self.value = Some(shape);
                self.error = BuilderError::BuilderDone;
                self.done = true;
            }
            Err(_) => {
                let ty = type_name.to_ascii_uppercase();
                let msg = if ty.contains("TESSELLATED_SOLID") {
                    " TessellatedSolid not mapped to TopoDS"
                } else if ty.contains("TESSELLATED_SHELL") {
                    " TessellatedShell not mapped to TopoDS"
                } else if ty.contains("TESSELLATED_FACE") {
                    " TessellatedFace not mapped to TopoDS"
                } else if ty.contains("TESSELLATED_SURFACE_SET") {
                    " TessellatedSurfaceSet not mapped to TopoDS"
                } else {
                    " Tessellated entity not mapped to TopoDS"
                };
                self.warnings.push(msg.to_string());
                self.done = false;
                self.error = BuilderError::BuilderOther;
            }
        }
    }
}

fn is_curve_type(ty: &str) -> bool {
    matches!(
        ty,
        "LINE"
            | "CIRCLE"
            | "ELLIPSE"
            | "HYPERBOLA"
            | "PARABOLA"
            | "B_SPLINE_CURVE_WITH_KNOTS"
            | "BEZIER_CURVE"
            | "UNIFORM_CURVE"
            | "QUASI_UNIFORM_CURVE"
            | "POLYLINE"
            | "TRIMMED_CURVE"
            | "COMPOSITE_CURVE"
            | "SURFACE_CURVE"
            | "SEAM_CURVE"
            | "OFFSET_CURVE_3D"
            | "CURVE_REPLICA"
    ) || ty.contains("B_SPLINE_CURVE")
        || ty.contains("RATIONAL_B_SPLINE_CURVE")
}

fn is_surface_type(ty: &str) -> bool {
    matches!(
        ty,
        "PLANE"
            | "CYLINDRICAL_SURFACE"
            | "CONICAL_SURFACE"
            | "SPHERICAL_SURFACE"
            | "TOROIDAL_SURFACE"
            | "B_SPLINE_SURFACE_WITH_KNOTS"
            | "SURFACE_OF_LINEAR_EXTRUSION"
            | "SURFACE_OF_REVOLUTION"
            | "RECTANGULAR_TRIMMED_SURFACE"
            | "CURVE_BOUNDED_SURFACE"
            | "OFFSET_SURFACE"
            | "SURFACE_REPLICA"
            | "RECTANGULAR_COMPOSITE_SURFACE"
    ) || ty.contains("B_SPLINE_SURFACE")
}

fn edge_from_curve(b: &TopoBuilder, c: Arc<dyn Curve>) -> TopoShape {
    let first = c.first_parameter();
    let last = c.last_parameter();
    b.make_edge(c, first, last).0
}

/// `TranslateBoundedSurf` (`cxx:670-699`): only `Geom_BoundedSurface` kinds.
fn translate_bounded_surf(
    b: &TopoBuilder,
    surf: Arc<dyn Surface>,
    tol: f64,
) -> Option<TopoShape> {
    // Elementary surfaces are not `Geom_BoundedSurface` even when UV is closed
    // (sphere/torus). Accept BSpline / Bezier / rectangular-trimmed.
    let is_bounded = surf.bspline_surface_poles().is_some()
        || surf.rectangular_trimmed_basis().is_some();
    if !is_bounded {
        return None;
    }
    let face = b.make_face_with_tolerance(surf, &[], tol);
    Some(face.0)
}

/// Lite CompositeCurve arm for GeometricSet (`cxx:744-771`): edges from each
/// segment parent via typed `MakeCurve`. Full `TranslateCompositeCurve` wire
/// topology / infinite-segment compound is UNPORTED.
fn translate_composite_curve_lite(
    b: &TopoBuilder,
    eid: usize,
    typed: &HashMap<usize, Arc<crate::step::step_geom::StepGeomHandle>>,
    factors: &StepDataFactors,
    warnings: &mut Vec<String>,
) -> Option<TopoShape> {
    let h = typed.get(&eid)?;
    let cc = h.as_composite_curve()?;
    let mut edges: Vec<TopoShape> = Vec::new();
    for seg in &cc.segments {
        if let Some(input) = CurveInput::from_handle(&seg.parent_curve) {
            if let Some(c) = make_curve(&input, factors) {
                edges.push(edge_from_curve(b, c));
            }
        }
    }
    if edges.is_empty() {
        warnings.push(format!("CompositeCurve not mapped to TopoDS (#{eid})"));
        return None;
    }
    if edges.len() == 1 {
        return Some(edges.remove(0));
    }
    Some(b.make_compound_of(&edges).0)
}

/// RectangularCompositeSurface GeometricSet arm (`cxx:834-854`).
fn translate_rectangular_composite(
    b: &TopoBuilder,
    eid: usize,
    typed: &HashMap<usize, Arc<crate::step::step_geom::StepGeomHandle>>,
    factors: &StepDataFactors,
    tol: f64,
) -> Option<TopoShape> {
    let h = typed.get(&eid)?;
    let rcs = h.as_rectangular_composite_surface()?;
    let mut faces: Vec<TopoShape> = Vec::new();
    for row in &rcs.segments {
        for patch in row {
            if let Some(input) = SurfaceInput::from_handle(&patch.parent_surface) {
                if let Some(surf) = make_surface(&input, factors) {
                    if let Some(f) = translate_bounded_surf(b, surf, tol) {
                        faces.push(f);
                    }
                }
            }
        }
    }
    if faces.is_empty() {
        return None;
    }
    Some(b.make_compound_of(&faces).0)
}
