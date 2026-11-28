//! `ShapeFix_Edge` subset needed by `ShapeFix_ComposeShell::DispatchWires`:
//! `TempSameRange` (`ShapeFix_Edge.cxx:335-464`) and `FixAddCurve3d`
//! (`ShapeFix_Edge.cxx:618-638`).

use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::brep_lib_same_range::{rep_ranges, set_rep_ranges};
use crate::brep_tool::BRepTool;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::{geom_lib_same_range, ShapeBuildEdge};
use crate::shape::{Edge, Face, TopoShape};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK,
};
use crate::tgeometry::GeometryRegistry;

use super::{first_vertex, last_vertex};

/// `ShapeFix_Edge` (`ShapeFix_Edge.hxx`). `status` is `myStatus`
/// (`ShapeFix_Edge.hxx:52`), the `ShapeExtend` accumulator queried by callers
/// (e.g. `ShapeFix_Wire::FixAddCurve3d`, `ShapeFix_Wire.cxx:881-918`).
pub struct ShapeFixEdge {
    status: i32,
}

impl ShapeFixEdge {
    /// `ShapeFix_Edge()` (`ShapeFix_Edge.cxx:56-66`): `myStatus` starts unset.
    pub fn new() -> Self {
        Self { status: 0 }
    }

    /// `ShapeFix_Edge::Status(status)` (`ShapeFix_Edge.hxx:41-44`).
    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    /// `FixRemovePCurve(edge, face)` (`ShapeFix_Edge.cxx:78-83` -> `:87-99`).
    ///
    /// `myStatus` stays `OK` even when the pcurve is removed (`cxx:91-98`);
    /// callers that want the "changed" signal use the return value, not
    /// `Status(DONE)`.
    pub fn fix_remove_pcurve(&mut self, edge: &Edge, face: &Face) -> bool {
        self.status = SHAPEEXTEND_OK;
        let mut ea = ShapeAnalysisEdge::new();
        let result = ea.check_vertices_with_pcurve(edge, face, -1.0, 0);
        if result {
            ShapeBuildEdge.remove_pcurve(edge, face);
        }
        result
    }

    /// `FixRemoveCurve3d(edge)` (`ShapeFix_Edge.cxx:103-113`).
    ///
    /// Same status rule as [`Self::fix_remove_pcurve`]: `myStatus` stays `OK`.
    pub fn fix_remove_curve3d(&mut self, edge: &Edge) -> bool {
        self.status = SHAPEEXTEND_OK;
        let mut ea = ShapeAnalysisEdge::new();
        let result = ea.check_vertices_with_curve3d(edge, -1.0, 0);
        if result {
            ShapeBuildEdge.remove_curve3d(edge);
        }
        result
    }
}

impl Default for ShapeFixEdge {
    fn default() -> Self {
        Self::new()
    }
}

/// `ShapeAnalysis_Curve::IsPeriodic(Handle(Geom2d_Curve))`
/// (`ShapeAnalysis_Curve.cxx:1471-1490`): unwrap Offset/Trimmed bases, then
/// `IsPeriodic`.
fn is_periodic_curve2d(c: &dyn Curve2d) -> bool {
    let mut cur: Arc<dyn Curve2d> = Arc::from(c.clone_dyn());
    for _ in 0..32 {
        if let Some(basis) = cur.offset_basis() {
            cur = Arc::from(basis.clone_dyn());
            continue;
        }
        if let Some(basis) = cur.trimmed_basis() {
            cur = Arc::from(basis.clone_dyn());
            continue;
        }
        break;
    }
    cur.is_periodic()
}

/// Rebuild a concrete `Geom2d_BezierCurve` from trait accessors for
/// `IsKind(STANDARD_TYPE(Geom2d_BezierCurve))` + `Segment`.
fn clone_bezier2d(pc: &dyn Curve2d) -> Option<Geom2dBezierCurve> {
    if !pc.is_bezier2d() {
        return None;
    }
    let poles = pc.poles2d()?;
    match pc.bezier_weights2d() {
        Some(w) => Geom2dBezierCurve::rational(poles, w.to_vec()).ok(),
        None => Geom2dBezierCurve::new(poles).ok(),
    }
}

/// File-static helper `TempSameRange(AnEdge, Tolerance)` in `ShapeFix_Edge.cxx:335`
/// (not a `ShapeFix_Edge` member). Callers always pass `Precision::PConfusion()`
/// (`cxx:628`, `:809`, `:833`).
///
/// A copy of `BRepLib::SameRange` modified to be able to fix seam edges: the
/// reference range is the 3D curve range when the edge carries a 3D curve,
/// else the first representation's range, and the pcurves that disagree are
/// reparameterised onto it through `GeomLib::SameRange`.
pub(crate) fn temp_same_range(edge: &Edge) {
    let reg = GeometryRegistry::global();
    let reps = rep_ranges(&edge.0);
    // `cxx:349-353`. The port's `rep_ranges` puts the 3D curve representation
    // first when the edge carries one, matching `BRep_Tool::Curve` at
    // `cxx:349`.
    let Some(head) = reps.first() else {
        return;
    };
    let (current_first, current_last) = (head.first, head.last);
    if !current_first.is_finite() || !current_last.is_finite() {
        return;
    }
    for r in &reps[1..] {
        let Some(key) = r.key else {
            continue;
        };
        // `cxx:382-386`: `abs(first - current_first) > PConfusion || ...`.
        if (r.first - current_first).abs() <= PCONFUSION
            && (r.last - current_last).abs() <= PCONFUSION
        {
            continue;
        }
        // `cxx:387-455`: `GeomLib::SameRange` on the PCurve and, for a
        // closed-surface representation, on the PCurve2.
        let pcs = reg.edge_pcurves(&edge.0, key);
        if pcs.is_empty() {
            continue;
        }
        // `cxx:390-400`: range from the GCurve; periodic shift uses PCurve only
        // (`ShapeAnalysis_Curve::IsPeriodic` on Curve2dPtr), then both Cos share
        // the shifted `[oldFirst, oldLast]`.
        let mut old_first = r.first;
        let mut old_last = r.last;
        if let Some(pc0) = pcs.first() {
            if is_periodic_curve2d(pc0.as_ref()) {
                let tc = Geom2dTrimmedCurve::new(pc0.clone(), old_first, old_last);
                let shift = tc.first_parameter() - old_first;
                old_first += shift;
                old_last += shift;
            }
        }
        let new_pcs: Vec<Arc<dyn Curve2d>> = pcs
            .into_iter()
            .map(|pc| {
                let mut curve = pc;
                let mut first_on = old_first;
                let mut last_on = old_last;
                // `cxx:403-416` / `:432-445`: Bezier Segment onto [oldFirst, oldLast]
                // then SameRange from [0, 1].
                if let Some(mut bez) = clone_bezier2d(curve.as_ref()) {
                    let preci = PCONFUSION;
                    if old_first.abs() > preci || (old_last - 1.0).abs() > preci {
                        bez.segment(old_first, old_last);
                        curve = Arc::new(bez);
                    }
                    first_on = 0.0;
                    last_on = 1.0;
                }
                geom_lib_same_range(
                    PCONFUSION,
                    curve,
                    first_on,
                    last_on,
                    current_first,
                    current_last,
                )
            })
            .collect();
        if new_pcs.len() == 1 {
            reg.set_edge_pcurve(&edge.0, key, new_pcs.into_iter().next().unwrap());
        } else {
            reg.set_edge_pcurves(&edge.0, key, new_pcs);
        }
    }
    // `cxx:461-463`: `B.Range(edge, current_first, current_last)` +
    // `B.SameRange(edge, true)`.
    set_rep_ranges(&edge.0, current_first, current_last);
    reg.set_same_range(&edge.0, true);
}

impl ShapeFixEdge {
    /// `FixAddCurve3d(edge)` (`cxx:618-638`).
    ///
    /// Note that the OCCT method takes the edge alone: `ShapeBuild_Edge::
    /// BuildCurve3d(edge)` walks every `BRep_GCurve` representation of the edge
    /// (`BRepLib::BuildCurve3d`, `BRepLib.cxx:301-455`), so no face is needed.
    ///
    /// Accumulates `myStatus` like OCCT: `OK` at entry (`cxx:620`), `FAIL1` when
    /// `BuildCurve3d` fails (`cxx:634`), else `DONE1` (`cxx:637`). A degenerate
    /// edge or one that already has a 3D curve returns `false` leaving the status
    /// at `OK` (`cxx:622-625`), so `Status(ShapeExtend_FAIL)` is false and
    /// `ShapeFix_Wire::FixAddCurve3d` keeps the edge.
    pub fn fix_add_curve3d(&mut self, edge: &Edge) -> bool {
        // `cxx:620`: `myStatus = ShapeExtend::EncodeStatus(ShapeExtend_OK)`.
        self.status = SHAPEEXTEND_OK;
        let reg = GeometryRegistry::global();
        // `cxx:622`: `BRep_Tool::Degenerated(edge) || EA.HasCurve3d(edge)`.
        if BRepTool::is_degenerated(edge) || reg.edge_curve(&edge.0).is_some() {
            return false;
        }
        // `cxx:626-629`.
        if !reg.same_range(&edge.0) {
            temp_same_range(edge);
        }
        // `cxx:631-637`: `ShapeBuild_Edge().BuildCurve3d(edge)`.
        if !ShapeBuildEdge.build_curve3d(edge) {
            self.status |= SHAPEEXTEND_FAIL1; // cxx:634
            return false;
        }
        self.status |= SHAPEEXTEND_DONE1; // cxx:637
        true
    }

    /// `FixReversed2d(edge, face)` (`ShapeFix_Edge.cxx:735-786`).
    ///
    /// `CheckCurve3dWithPCurve` (`ShapeAnalysis_Edge.cxx:379-425`) returns
    /// without `ShapeExtend_DONE` on a plane, a missing curve, or when the
    /// 3D ends already match the pcurve ends (`CheckPoints`, `cxx:429-445`).
    /// `DONE1` is the crossed pairing, and only that bit reverses the stored
    /// pcurve and rewrites its range.
    pub fn fix_reversed_2d(&mut self, edge: &Edge, face: &TopoShape) -> bool {
        // `cxx:748`: `myStatus = EncodeStatus(OK)`.
        self.status = SHAPEEXTEND_OK;
        let reg = GeometryRegistry::global();
        let Some(surf) = reg.face_surface(face) else {
            return false;
        };
        if surf.gp_pln().is_some() {
            return false; // cxx:385-387
        }
        let key = GeometryRegistry::shape_key(face);
        let Some(c2d) = reg.edge_pcurves(&edge.0, key).into_iter().next() else {
            self.status |= SHAPEEXTEND_FAIL1; // cxx:392-395 / :752-754
            return false;
        };
        let Some(c3d) = reg.edge_curve(&edge.0) else {
            self.status |= SHAPEEXTEND_FAIL2; // cxx:400-403 / :756-758
            return false;
        };
        let (Some(v1), Some(v2)) = (first_vertex(edge), last_vertex(edge)) else {
            return false; // cxx:409-411
        };
        let (f3d, l3d) = reg.edge_parameters(&edge.0);
        let (f2d, l2d) = reg.pcurve_range(&edge.0, key).unwrap_or((f3d, l3d));
        let preci1 = BRepTool::vertex_tolerance(&v1);
        let preci2 = BRepTool::vertex_tolerance(&v2);
        let p2d1 = c2d.d0(f2d);
        let p2d2 = c2d.d0(l2d);
        let p1a = c3d.d0(f3d);
        let p1b = c3d.d0(l3d);
        // Face location is identity here: entity 124 is baked into the surface.
        let p2a = surf.d0(p2d1.x(), p2d1.y());
        let p2b = surf.d0(p2d2.x(), p2d2.y());
        if p1a.square_distance(&p2a) <= preci1 * preci1
            && p1b.square_distance(&p2b) <= preci2 * preci2
        {
            return false; // cxx:437-439
        }
        let crossed = p1a.distance(&p2b) + p1b.distance(&p2a);
        let direct = p1a.distance(&p2a) + p1b.distance(&p2b);
        if !(crossed < direct) {
            return false; // status stays OK, so Status(DONE) is false (cxx:760)
        }
        if std::env::var_os("DOGS_IGES_MERGE_TRACE").is_some() {
            eprintln!(
                "REV2D edge={:#x} f3d={f3d:.9} l3d={l3d:.9} f2d={f2d:.9} l2d={l2d:.9} preci1={preci1:e} preci2={preci2:e} \
                 p1a=({:.6},{:.6},{:.6}) p1b=({:.6},{:.6},{:.6}) p2a=({:.6},{:.6},{:.6}) p2b=({:.6},{:.6},{:.6}) \
                 direct={direct:e} crossed={crossed:e} p2d1=({:.9},{:.9}) p2d2=({:.9},{:.9})",
                std::sync::Arc::as_ptr(&edge.0.tshape) as usize,
                p1a.x(), p1a.y(), p1a.z(),
                p1b.x(), p1b.y(), p1b.z(),
                p2a.x(), p2a.y(), p2a.z(),
                p2b.x(), p2b.y(), p2b.z(),
                p2d1.x(), p2d1.y(), p2d2.x(), p2d2.y()
            );
        }
        let newf = c2d.reversed_parameter(l2d); // cxx:769
        let newl = c2d.reversed_parameter(f2d);
        let mut reversed = c2d.clone_dyn();
        reversed.reverse(); // cxx:770
        let stored: Arc<dyn Curve2d> = Arc::from(reversed);
        reg.set_edge_pcurve(&edge.0, key, stored);
        reg.set_pcurve_range(&edge.0, key, newf, newl); // cxx:773
        let (first, last) = reg.edge_parameters(&edge.0);
        if first != newf || last != newl {
            reg.set_same_range(&edge.0, false); // cxx:781
            reg.set_same_parameter(&edge.0, false); // cxx:782
        }
        self.status |= SHAPEEXTEND_DONE1; // cxx:784
        true
    }

    /// `FixAddPCurve(edge, face, isSeam = false, prec = 0)`
    /// (`ShapeFix_Edge.cxx:117-123` -> `:470-615`).
    ///
    /// `BRepFill_TrimShellCorner::MakeFacesNonSec` calls it on the new
    /// vertex-to-vertex edge of a non-planar face
    /// (`BRepFill_TrimShellCorner.cxx:614-618`).
    ///
    /// With `isSeam == false` the reference's own guards fix the control flow:
    /// `cxx:479-483` returns on an edge that already carries a pcurve, and
    /// `cxx:519-541` runs the projector only inside `if (!sae.HasPCurve(...))`,
    /// which is the same test — so the `else` arm (`sae.PCurve`,
    /// `cxx:542-546`) is unreachable here and the seam block
    /// (`cxx:550-585`) is skipped, leaving only
    /// `B.UpdateEdge(edge, c2d, surf, location, 0.)` (`cxx:587`).
    pub fn fix_add_pcurve(&mut self, edge: &Edge, face: &TopoShape) -> bool {
        // `cxx:477`: `myStatus = ShapeExtend::EncodeStatus(ShapeExtend_OK)`.
        self.status = SHAPEEXTEND_OK;
        let reg = GeometryRegistry::global();
        let key = GeometryRegistry::shape_key(face);
        // `cxx:479-483`: `sae.HasPCurve(edge, surf, location)`.
        if reg.edge_pcurve(&edge.0, key).is_some() {
            return false;
        }
        // `cxx:486-489`: "PCurve on Plane not computed".
        let Some(surf) = reg.face_surface(face) else {
            return false;
        };
        if surf.gp_pln().is_some() {
            return false;
        }
        // `cxx:499-508`: `c3d = BRep_Tool::Curve(edge, First, Last)`; a null 3D
        // curve is `FAIL1` and returns `false`.
        if reg.edge_curve(&edge.0).is_none() {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        }
        // `cxx:519-541`: `myProjector->Init(sas, preci)` +
        // `Perform(c3d, First, Last, c2d, TolFirst, TolLast)`. A null `c2d`
        // would be dereferenced by `cxx:587`; the port answers `false` with
        // `FAIL2`, the status the reference's `catch` arm sets
        // (`cxx:601-611`).
        let Ok(c2d) = crate::pcurve_full::make_pcurve_full(edge, &Face(face.clone())) else {
            self.status |= SHAPEEXTEND_FAIL2;
            return false;
        };
        // `cxx:587`: `B.UpdateEdge(edge, c2d, surf, location, 0.)`.
        reg.set_edge_pcurve(&edge.0, key, c2d);
        self.status |= SHAPEEXTEND_DONE1; // cxx:613
        true
    }
}
