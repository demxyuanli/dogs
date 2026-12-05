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

use occt_core::message::ProgressRange;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::decode_step_geom_handles;
use crate::step::step_to_geom::{make_curve, make_surface, CurveInput, SurfaceInput};
use super::NmTool;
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
    /// Shared `NMTool` when ActorRead calls `Init(ShellBasedSurfaceModel, ...,
    /// myNMTool, ...)` (`Builder.cxx:386-388`, `ActorRead.cxx:1837-1843`).
    /// Absent for Init arms that construct a local `dummyNMTool`.
    nm_tool: Option<NmTool>,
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
            nm_tool: None,
        }
    }

    pub fn set_precision(&mut self, p: f64) {
        self.precision = p;
    }

    pub fn set_max_tol(&mut self, t: f64) {
        self.max_tol = t;
    }

    /// Seed shared `NMTool` for `Init(ShellBasedSurfaceModel, ..., NMTool, ...)`.
    pub fn set_nm_tool(&mut self, nm: NmTool) {
        self.nm_tool = Some(nm);
    }

    /// Recover `NMTool` after Init so ActorRead keeps RI / I-DEAS binds
    /// (`NMTool&` by-ref in `Builder.cxx:386`).
    pub fn take_nm_tool(&mut self) -> Option<NmTool> {
        self.nm_tool.take()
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
            resolver.file_precision = self.precision;
            // `ShapeFix_Shape::SetPrecision` (`ShapeFix_Shape.cxx` / Actor
            // `myPrecision` after PrepareUnits): FixLacking's `Precision()` is
            // this value, not the DE bag default `1.e-6`.
            resolver.shape_fix_parameters.tolerance_3d = self.precision;
        }
        // Actor `myMaxTol` after PrepareUnits (`ActorRead.cxx:2384`) reaches
        // ShapeFix max tolerance via the resolver's DE bag.
        if self.max_tol > 0.0 {
            resolver.shape_fix_parameters.max_tolerance_3d = self.max_tol;
        }
        // `Builder.cxx:424/438`: TranslateShell.Init(..., NMTool, ...) uses the
        // same NMTool reference ActorRead passed into Init(SBSM).
        if let Some(nm) = &self.nm_tool {
            *resolver.nm_tool.borrow_mut() = nm.clone();
        }
    }

    /// Write Resolver NM mutations back when Actor shared `myNMTool`.
    fn sync_nm_tool_from_resolver(&mut self, resolver: &Resolver<'_>) {
        if self.nm_tool.is_some() {
            self.nm_tool = Some(resolver.nm_tool.borrow().clone());
        }
    }

    /// `Init` for a geometric representation item identified by file entity id
    /// and type name (`ActorRead.cxx:1822-1913` kind switch).
    pub fn init_geometric_item(
        &mut self,
        file_id: usize,
        type_name: &str,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
        the_progress: &ProgressRange,
    ) {
        let ty = type_name.to_ascii_uppercase();
        if ty.contains("GEOMETRIC_SET") || ty.contains("GEOMETRIC_CURVE_SET") {
            self.init_geometric_set(file_id, records, factors, the_progress);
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
            self.init_tessellated(file_id, &ty, records, factors, the_progress);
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
        // `Builder.cxx:140` / `:208` / `:342`: `TranslateShell::Init(..., theProgress)`
        // and `TranslateSolid::Init(..., theProgress)` receive the same range.
        resolver.set_progress(the_progress.clone());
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
        // SBSM Init keeps ActorRead.myNMTool up to date (`Builder.cxx:386` NMTool&).
        self.sync_nm_tool_from_resolver(&resolver);
    }

    /// `Init(GeometricSet)` (`cxx:702-897`): compound of mapped elements.
    pub fn init_geometric_set(
        &mut self,
        file_id: usize,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
        the_progress: &ProgressRange,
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

        // `cxx:718`: `Message_ProgressScope aPS(theProgress, nullptr, nbElem)`.
        let a_ps = {
            let range = the_progress;
            occt_core::message::ProgressScope::new(range, None, nb_elem as f64, false)
        };
        // `cxx:719`: `i <= nbElem && aPS.More()`.
        for (i, &eid) in elems.iter().enumerate() {
            if !a_ps.more() {
                break;
            }
            // `cxx:721`: `Message_ProgressRange aRange = aPS.Next()`.
            let _a_range = a_ps.next_step();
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
            if ty == "COMPOSITE_CURVE" || ty == "BOUNDARY_CURVE" {
                res = super::translate_composite_curve::translate_composite_curve_for_geometric_set(
                    eid,
                    &typed,
                    factors,
                    &mut self.warnings,
                );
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
                // `TranslateCurveBoundedSurface` (`cxx:819-831`).
                res = super::translate_curve_bounded_surface::translate_curve_bounded_surface_for_geometric_set(
                    eid,
                    &typed,
                    records,
                    factors,
                    &mut self.warnings,
                );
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
                if let Ok(shape) = resolver.resolve_edge(eid, erec) {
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
        the_progress: &ProgressRange,
    ) {
        self.value = None;
        self.done = false;
        self.error = BuilderError::BuilderOther;
        self.warnings.clear();

        if !records.contains_key(&file_id) {
            return;
        }
        match super::translate_tessellated::init_tessellated_shape(
            file_id,
            type_name,
            records,
            factors,
            the_progress,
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
