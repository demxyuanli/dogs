//! `BRepCheck` — shape validity analyzer.
//!
//! Source: `ModelingAlgorithms/TKTopAlgo/BRepCheck`. [`Analyzer`] walks the
//! shape (`BRepCheck_Analyzer`) and records a [`Status`] per sub-shape. The
//! geometric controls reuse [`crate::shell_check`] and [`crate::shape_checks`]
//! rather than a parallel heuristic.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom::curve::Curve;
use occt_geom2d::curve::Curve2d;

use crate::abs::ShapeType;
use crate::bop_occt_util::{explore, iter_children, shape_key};
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Shell, Solid, TopoShape, Vertex, Wire};
use crate::shell_check::{shell_closure_status, ShellClosureStatus};
use crate::tgeometry::{EdgeGeom, GeometryRegistry};
use crate::topo_tools::{faces_of, ShapeMapKey};

mod edge_context;
mod edge_tolerance;
mod face;
mod polygon_on_triangulation;
mod prec;
mod wire_closed;
mod wire_context;
pub use edge_tolerance::edge_tolerance;
pub(crate) use face::face_check;
pub use prec::{prec_curve, prec_surface};
pub use wire_closed::wire_closed;
pub use wire_context::{self_intersect, wire_in_context, SelfIntersectResult};

/// `BRepCheck_Status` (`BRepCheck_Status.hxx:20-59`), declaration order kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    NoError,
    InvalidPointOnCurve,
    InvalidPointOnCurveOnSurface,
    InvalidPointOnSurface,
    No3DCurve,
    Multiple3DCurve,
    Invalid3DCurve,
    NoCurveOnSurface,
    InvalidCurveOnSurface,
    InvalidCurveOnClosedSurface,
    InvalidSameRangeFlag,
    InvalidSameParameterFlag,
    InvalidDegeneratedFlag,
    FreeEdge,
    InvalidMultiConnexity,
    InvalidRange,
    EmptyWire,
    RedundantEdge,
    SelfIntersectingWire,
    NoSurface,
    InvalidWire,
    RedundantWire,
    IntersectingWires,
    InvalidImbricationOfWires,
    EmptyShell,
    RedundantFace,
    InvalidImbricationOfShells,
    UnorientableShape,
    NotClosed,
    NotConnected,
    SubshapeNotInShape,
    BadOrientation,
    BadOrientationOfSubshape,
    InvalidPolygonOnTriangulation,
    InvalidToleranceValue,
    EnclosedRegion,
    CheckFail,
}

/// `BRepCheck_Result` for one sub-shape.
#[derive(Debug, Clone)]
pub struct CheckResult {
    pub shape: TopoShape,
    pub statuses: Vec<Status>,
    context_statuses: HashMap<ShapeMapKey, Vec<Status>>,
}

impl CheckResult {
    /// True when every minimum and contextual status is [`Status::NoError`].
    pub fn is_valid(&self) -> bool {
        self.statuses.iter().all(|s| *s == Status::NoError)
            && self
                .context_statuses
                .values()
                .flatten()
                .all(|s| *s == Status::NoError)
    }

    /// Statuses cached by `InContext` for `context`.
    pub fn status_on_shape(&self, context: &TopoShape) -> Option<&[Status]> {
        self.context_statuses
            .get(&shape_key(context))
            .map(Vec::as_slice)
    }

    /// Every cached contextual status list.
    pub fn context_results(&self) -> impl Iterator<Item = (&ShapeMapKey, &[Status])> {
        self.context_statuses
            .iter()
            .map(|(shape, statuses)| (shape, statuses.as_slice()))
    }
}

fn vertex_check(v: &Vertex) -> Vec<Status> {
    let _ = BRepTool::vertex_point(v);
    vec![Status::NoError]
}

/// The `BRep_CurveRepresentation` `BRepCheck_Edge::Minimum` keeps in `myCref`
/// (`BRepCheck_Edge.hxx:68`): the first representation whose curve is non-null.
enum Cref {
    Curve3D(Arc<dyn Curve>),
    CurveOnSurface(Arc<dyn Curve2d>),
}

/// `Geom_Curve::IsPeriodic/Period/FirstParameter/LastParameter` with the
/// `Geom_TrimmedCurve` unwrap of `BRepCheck_Edge::Minimum`
/// (`BRepCheck_Edge.cxx:175-189`): on a trimmed curve the *basis* supplies the
/// range and the period.
///
/// Deviation: OCCT unwraps one `Geom_TrimmedCurve` level (`BasisCurve()`, same
/// `cxx:179-188` as the `DynamicType` test above it), while `Curve::untrimmed_basis`
/// unwraps nested trims the way `GeomAdaptor_Curve::load` (`cxx:252-254`) does,
/// so a doubly-trimmed curve answers the periodicity query from its innermost
/// basis.
fn basis_window_3d(c: &dyn Curve) -> (bool, f64, f64, f64) {
    match c.untrimmed_basis() {
        Some((basis, _, _)) => (
            basis.is_periodic(),
            basis.period(),
            basis.first_parameter(),
            basis.last_parameter(),
        ),
        None => (
            c.is_periodic(),
            c.period(),
            c.first_parameter(),
            c.last_parameter(),
        ),
    }
}

/// 2D counterpart of [`basis_window_3d`] (`BRepCheck_Edge.cxx:219-232`):
/// `Geom2d_TrimmedCurve::BasisCurve()` supplies the range and the period.
fn basis_window_2d(c: &dyn Curve2d) -> (bool, f64, f64, f64) {
    match c.trimmed_basis() {
        Some(basis) => (
            basis.is_periodic(),
            basis.period(),
            basis.first_parameter(),
            basis.last_parameter(),
        ),
        None => (
            c.is_periodic(),
            c.period(),
            c.first_parameter(),
            c.last_parameter(),
        ),
    }
}

/// The first `BRep_CurveOnSurface` representation of an edge and its
/// `BRep_GCurve::First/Last` (`BRepCheck_Edge.cxx:132-141`): a seam edge's
/// forward pcurve, taken in `BRep_TEdge::myCurves` order.
fn first_curve_on_surface(g: &EdgeGeom) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    let (key, curves) = g.pcurves.iter().next()?;
    let pc = curves.first()?.clone();
    let (f, l) = g
        .pcurve_ranges
        .get(key)
        .copied()
        .unwrap_or((pc.first_parameter(), pc.last_parameter()));
    Some((pc, f, l))
}

/// `BRepCheck_Edge::Minimum` (`BRepCheck_Edge.cxx:74-258`).
///
/// `myCref` is `BRep_Curve3D` when the edge has a 3D curve, otherwise the first
/// `BRep_CurveOnSurface` (the pcurve-only state that
/// `BRep_Builder::Degenerated(E, true)` installs, `BRep_Builder.cxx:1081-1085`,
/// and that this port models as `EdgeGeomCore::curve3d_null`).
///
/// UNPORTED, part of `Minimum`:
/// * the per-representation `TopLoc_Location` (`cxx:163-171`): this port's edge
///   representations carry no location, so `TransformedParameter` is not
///   applied to the range before the basis comparison; and
/// * `myHCurve` (the `GeomAdaptor_Curve` / `Adaptor3d_CurveOnSurface` kept for
///   `InContext`): `InContext` itself is not ported here.
fn edge_check(e: &Edge) -> Vec<Status> {
    let reg = GeometryRegistry::global();
    let geom = reg.edge_geom(e);
    let mut lst: Vec<Status> = Vec::new();

    // `TE->Degenerated/SameParameter/SameRange` (`cxx:91-93`).
    let degenerated = reg.is_degenerated_edge(e);
    let same_parameter = reg.same_parameter(e);
    let same_range = reg.same_range(e);
    if !same_range && same_parameter {
        // `cxx:94-97`.
        lst.push(Status::InvalidSameParameterFlag);
    }

    // Existence and uniqueness of a 3D representation (`cxx:100-128`).
    // `EdgeGeomCore::curve` is the single `BRep_Curve3D` this model can hold, so
    // `exist` is "the representation is present" (a present-but-null curve
    // counts, as `UpdateCurves` keeps the representation, `BRep_Builder.cxx:85-92`)
    // and `unique` is always true: `Multiple3DCurve` (`cxx:126-128`) is
    // unreachable, not skipped.
    //
    // `edge_geom` returns `None` when the stored curve Arc is absent even if
    // `curve3d_null` marks a present null `BRep_Curve3D` (degenerated /
    // pcurve-only). Count the TShape edge core itself as the representation.
    let exists = e
        .0
        .tshape
        .read()
        .ok()
        .and_then(|ts| ts.edge_core().map(|_| ()))
        .is_some();
    if !exists {
        lst.push(Status::No3DCurve);
    }

    // `myCref` (`cxx:100-141`); `GeometryRegistry::edge_curve` answers what
    // `BRep_Tool::Curve` answers, i.e. null on a null-curve representation.
    let mut cref = reg.edge_curve(e).map(Cref::Curve3D);
    let mut range = reg.edge_parameters(e);
    if cref.is_none() && !degenerated {
        if let Some((pc, f, l)) = geom.as_ref().and_then(first_curve_on_surface) {
            cref = Some(Cref::CurveOnSurface(pc));
            range = (f, l);
        }
    } else if cref.is_some() && degenerated {
        // `cxx:144-147`.
        lst.push(Status::InvalidDegeneratedFlag);
    }

    if let Some(c) = cref {
        let (first, last) = range;
        if last <= first {
            // `cxx:157-160`.
            lst.push(Status::InvalidRange);
        } else {
            let (is_periodic, period, f, l) = match &c {
                Cref::Curve3D(c3d) => basis_window_3d(c3d.as_ref()),
                Cref::CurveOnSurface(pc) => basis_window_2d(pc.as_ref()),
            };
            if is_periodic && (last - first > period + PCONFUSION) {
                // `cxx:190-194` / `cxx:233-237`.
                lst.push(Status::InvalidRange);
            } else if !is_periodic && (first < f - PCONFUSION || last > l + PCONFUSION) {
                // `cxx:195-199` / `cxx:238-242`.
                lst.push(Status::InvalidRange);
            }
        }
    }

    if lst.is_empty() {
        lst.push(Status::NoError);
    }
    match polygon_on_triangulation::check_polygon_on_triangulation(e) {
        Ok(Status::NoError) => {}
        Ok(status) => {
            if !lst.contains(&status) {
                lst.push(status);
            }
        }
        Err(()) => lst.push(Status::CheckFail),
    }
    lst
}

fn wire_check(w: &Wire) -> Vec<Status> {
    let edges = crate::topo_tools::edges_of_wire(w);
    if edges.is_empty() {
        return vec![Status::EmptyWire];
    }
    vec![Status::NoError]
}
fn shell_check_one(sh: &Shell) -> Vec<Status> {
    let faces = faces_of(&sh.0);
    if faces.is_empty() {
        return vec![Status::EmptyShell];
    }
    // `BRepCheck_Shell::Closed` (`BRepCheck_Shell.cxx:404-438`) is the single
    // control flow for shell closure; `shape_checks` delegates here too.
    match shell_closure_status(sh) {
        ShellClosureStatus::Closed => vec![Status::NoError],
        ShellClosureStatus::NotClosed => vec![Status::NotClosed],
        ShellClosureStatus::InvalidMultiConnexity => vec![Status::InvalidMultiConnexity],
    }
}

fn solid_check(s: &Solid) -> Vec<Status> {
    let shells = explore(&s.0, ShapeType::Shell);
    if shells.is_empty() {
        return vec![Status::EmptyShell];
    }
    for sh in &shells {
        // `BRepCheck_Shell::InContext` (`BRepCheck_Shell.cxx:225-238`), the
        // only caller of `Closed()` from the analyzer (`BRepCheck_Analyzer.cxx:308-333`
        // runs it for every shell of a SOLID):
        //   `if ((fst == NotClosed && S.Closed()) || (fst != NoError)) add(fst);`
        // A solid that is not itself flagged closed therefore absorbs a shell
        // that is merely not closed; only InvalidMultiConnexity is unconditional.
        // The `else if (!IsUnorientable()) Orientation()` arm is not ported.
        match shell_closure_status(&Shell(sh.clone())) {
            ShellClosureStatus::Closed => {}
            ShellClosureStatus::NotClosed => {
                if s.0.is_closed() {
                    return vec![Status::NotClosed];
                }
            }
            ShellClosureStatus::InvalidMultiConnexity => {
                return vec![Status::InvalidMultiConnexity]
            }
        }
    }
    vec![Status::NoError]
}

/// `BRepCheck_Analyzer`.
#[derive(Debug, Clone)]
pub struct Analyzer {
    shape: TopoShape,
    results: HashMap<ShapeMapKey, CheckResult>,
}

impl Analyzer {
    /// `BRepCheck_Analyzer(S, GeomControls=true)`.
    pub fn new(shape: TopoShape) -> Self {
        let mut a = Self {
            shape: shape.clone(),
            results: HashMap::new(),
        };
        a.perform(&shape);
        a.perform_edge_contexts(&shape);
        a.perform_face_contexts(&shape);
        a
    }

    fn perform(&mut self, s: &TopoShape) {
        self.check_one(s);
        for c in iter_children(s) {
            self.perform(&c);
        }
    }

    fn check_one(&mut self, s: &TopoShape) {
        let k = shape_key(s);
        if self.results.contains_key(&k) {
            return;
        }
        let statuses = match s.shape_type() {
            ShapeType::Vertex => vertex_check(&Vertex(s.clone())),
            ShapeType::Edge => edge_check(&Edge(s.clone())),
            ShapeType::Wire => wire_check(&Wire(s.clone())),
            ShapeType::Face => face_check(&Face(s.clone())),
            ShapeType::Shell => {
                // `BRepCheck_Analyzer.cxx:305-307`: `case TopAbs_SHELL: break;`
                // - the analyzer's own pass adds nothing for a shell. Its
                // closure verdict exists only in a SOLID context
                // (`BRepCheck_Shell.cxx:225-238`, see `solid_check`), so a
                // free shell (a SHELL_BASED_SURFACE_MODEL / an open shell under
                // a COMPOUND) is valid however open it is. The closure status is
                // still reachable through `check_shell` (`BRepCheck_Shell::Closed`).
                if faces_of(s).is_empty() {
                    vec![Status::EmptyShell]
                } else {
                    vec![Status::NoError]
                }
            }
            ShapeType::Solid | ShapeType::CompSolid => solid_check(&Solid(s.clone())),
            _ => vec![Status::NoError],
        };
        self.results.insert(
            k,
            CheckResult {
                shape: s.clone(),
                statuses,
                context_statuses: HashMap::new(),
            },
        );
    }

    /// The edge-context phase of `BRepCheck_Analyzer::Perform`: every distinct
    /// edge of every face is checked once in that face and cached on the edge
    /// result under the face key.
    fn perform_edge_contexts(&mut self, shape: &TopoShape) {
        for face_shape in explore(shape, ShapeType::Face) {
            for edge_shape in explore(&face_shape, ShapeType::Edge) {
                let key = shape_key(&edge_shape);
                let Some(result) = self.results.get_mut(&key) else {
                    continue;
                };
                let statuses = edge_context::edge_in_context(&Edge(edge_shape), &face_shape);
                result
                    .context_statuses
                    .entry(shape_key(&face_shape))
                    .or_insert(statuses);
            }
        }
    }

    /// `BRepCheck_Analyzer::Perform`'s wire-in-face and face verdict phase
    /// (`BRepCheck_Analyzer.cxx:156-282`): `performwire` from the edge-in-face
    /// statuses, then `BRepCheck_Wire::InContext(face)` for every wire, then
    /// `OrientationOfWires` or, when either flag is down, `UnorientableShape`
    /// on the face.
    fn perform_face_contexts(&mut self, shape: &TopoShape) {
        for face_shape in explore(shape, ShapeType::Face) {
            // `cxx:157-195`: a face whose edge in this face has no usable 2D
            // representation skips the wire orientation half.
            let mut performwire = true;
            for edge_shape in explore(&face_shape, ShapeType::Edge) {
                let Some(result) = self.results.get(&shape_key(&edge_shape)) else {
                    continue;
                };
                let Some(statuses) = result.status_on_shape(&face_shape) else {
                    continue;
                };
                if statuses.iter().any(|s| {
                    matches!(
                        s,
                        Status::NoCurveOnSurface
                            | Status::InvalidCurveOnSurface
                            | Status::InvalidRange
                            | Status::InvalidCurveOnClosedSurface
                    )
                }) {
                    performwire = false;
                    break;
                }
            }

            // `cxx:212-257`.
            let mut orientofwires = performwire;
            for wire_shape in explore(&face_shape, ShapeType::Wire) {
                let statuses = wire_in_context(
                    &Wire(wire_shape.clone()),
                    &Face(face_shape.clone()),
                );
                if orientofwires && statuses.iter().any(|s| *s != Status::NoError) {
                    orientofwires = false;
                }
                if let Some(result) = self.results.get_mut(&shape_key(&wire_shape)) {
                    result
                        .context_statuses
                        .entry(shape_key(&face_shape))
                        .or_insert(statuses);
                }
            }

            // `cxx:262-282`: `OrientationOfWires` stays behind
            // `face::ORIENTATION_OF_WIRES`; its classifier already runs inside
            // `face_check`, so only the `SetUnorientable` arm is new here.
            if !(performwire && orientofwires) {
                if let Some(result) = self.results.get_mut(&shape_key(&face_shape)) {
                    result.statuses.push(Status::UnorientableShape);
                }
            }
        }
    }

    /// `IsValid()`.
    pub fn is_valid(&self) -> bool {
        self.results.values().all(CheckResult::is_valid)
    }

    /// Statuses recorded for `s`.
    pub fn result(&self, s: &TopoShape) -> Option<&CheckResult> {
        self.results.get(&shape_key(s))
    }

    /// All recorded results.
    pub fn results(&self) -> impl Iterator<Item = &CheckResult> {
        self.results.values()
    }

    /// The shape that was analyzed.
    pub fn shape(&self) -> &TopoShape {
        &self.shape
    }
}

/// `BRepCheck_Analyzer::IsValid` convenience.
pub fn is_valid(shape: &TopoShape) -> bool {
    Analyzer::new(shape.clone()).is_valid()
}

/// Face-only check (`BRepCheck_Face`).
pub fn check_face(f: &Face) -> CheckResult {
    CheckResult {
        shape: f.0.clone(),
        statuses: face_check(f),
        context_statuses: HashMap::new(),
    }
}

/// Shell-only check (`BRepCheck_Shell`).
pub fn check_shell(sh: &Shell) -> CheckResult {
    CheckResult {
        shape: sh.0.clone(),
        statuses: shell_check_one(sh),
        context_statuses: HashMap::new(),
    }
}

/// Solid-only check (`BRepCheck_Solid`).
pub fn check_solid(s: &Solid) -> CheckResult {
    CheckResult {
        shape: s.0.clone(),
        statuses: solid_check(s),
        context_statuses: HashMap::new(),
    }
}

/// Wire-only check (`BRepCheck_Wire`).
pub fn check_wire(w: &Wire) -> CheckResult {
    CheckResult {
        shape: w.0.clone(),
        statuses: wire_check(w),
        context_statuses: HashMap::new(),
    }
}

/// Edge-only check (`BRepCheck_Edge`).
pub fn check_edge(e: &Edge) -> CheckResult {
    CheckResult {
        shape: e.0.clone(),
        statuses: edge_check(e),
        context_statuses: HashMap::new(),
    }
}

/// `BRepCheck_Edge::InContext` for an explicit wire, face, or solid context.
pub fn check_edge_in_context(e: &Edge, context: &TopoShape) -> CheckResult {
    let mut context_statuses = HashMap::new();
    context_statuses.insert(
        shape_key(context),
        edge_context::edge_in_context(e, context),
    );
    CheckResult {
        shape: e.0.clone(),
        statuses: edge_check(e),
        context_statuses,
    }
}
