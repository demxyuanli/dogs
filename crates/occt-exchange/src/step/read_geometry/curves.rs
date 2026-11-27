//! Edge construction from a resolved 3D curve.

use occt_topo::brep_lib_make_edge::{
    add_endpoint_vertices, try_init_3d_vertices, EdgeBuild, MakeEdgeError,
};
use occt_topo::shhealing::adjust_curve;

use crate::step::step_to_topo_ds::{decode_make_edge_error, DecodeMakeEdgeAction};

use super::super::prelude::*;
use super::*;

/// `StepToTopoDS_TranslateEdge::MakeFromCurve3D` (`cxx:442-449`):
/// `ShapeAnalysis_Curve::Project` + `UpdateParam3d`. Returns the (possibly
/// reversed) curve together with the projected `[U1, U2]` range.
pub(in crate::step) fn edge_from_curve3d(
    curve: Arc<dyn Curve>,
    p1: &GpPnt,
    p2: &GpPnt,
) -> (Arc<dyn Curve>, f64, f64) {
    const PRECI: f64 = 1e-3;
    let (first, last) = edge_params_for_curve(curve.as_ref(), p1, p2);
    let mut w1 = first;
    let mut w2 = last;
    let curve = update_param3d(curve, &mut w1, &mut w2, PRECI);
    let curve = shift_displaced_line(curve, p1, p2, w1, w2, PRECI);
    (curve, w1, w2)
}

/// Result of the `BRepLib_MakeEdge` arms of `MakeFromCurve3D`
/// (`TranslateEdge.cxx:481-550`).
pub(in crate::step) enum MakeFromCurve3dEdge {
    /// Built edge (success, closed-edge correction, decode fallback, or null-arc).
    Edge(Edge),
    /// `NULL EDGE, SKIPPED` (`cxx:537-539`).
    NullSkipped,
}

/// `MakeEdge(C3D, V1, V2, U1, U2)` (`TranslateEdge.cxx:157-171`): build without
/// the `BRepLib_MakeEdge` validation table.
pub(in crate::step) fn make_edge_unchecked(
    b: &TopoBuilder,
    curve: Arc<dyn Curve>,
    v1: &Vertex,
    v2: &Vertex,
    u1: f64,
    u2: f64,
) -> Edge {
    let mut e = b.make_edge(curve, u1, u2);
    b.add_edge_vertices(&mut e, v1, v2);
    let _ = occt_topo::brep_builder_update_vertex::update_vertex_on_edge(
        &v1.0, u1, &e.0, 0.0,
    );
    let _ = occt_topo::brep_builder_update_vertex::update_vertex_on_edge(
        &v2.0, u2, &e.0, 0.0,
    );
    e
}

fn build_from_edge_build(b: &TopoBuilder, curve: Arc<dyn Curve>, build: &EdgeBuild) -> Edge {
    let mut e = b.make_edge(curve, build.first, build.last);
    add_endpoint_vertices(b, &mut e, build);
    if build.degenerated {
        GeometryRegistry::global().set_degenerated(&e.0, true);
    }
    e
}

/// Emit `DecodeMakeEdgeError` (`cxx:68-117`) through `fail` / `warn`, and apply
/// `AdjustCurve` for `DifferentsPointAndParameter`.
fn decode_and_adjust(
    error: MakeEdgeError,
    curve: &mut Arc<dyn Curve>,
    v1: &Vertex,
    v2: &Vertex,
    fail: &mut dyn FnMut(String),
    warn: &mut dyn FnMut(String),
) {
    let mut adjusted = false;
    if error == MakeEdgeError::DifferentsPointAndParameter {
        let p1 = BRepTool::vertex_point(v1);
        let p2 = BRepTool::vertex_point(v2);
        if let Some(adj) = adjust_curve(curve, &p1, &p2, true, true) {
            *curve = adj;
            adjusted = true;
        }
    }
    match decode_make_edge_error(error, adjusted) {
        DecodeMakeEdgeAction::None => {}
        DecodeMakeEdgeAction::Fail(msg) => fail(msg.to_string()),
        DecodeMakeEdgeAction::Warn(msg) => warn(msg.to_string()),
    }
}

/// `BRepLib_MakeEdge` success / failure arms of `MakeFromCurve3D`
/// (`TranslateEdge.cxx:481-550`).
///
/// `vend_ref` is the STEP `Vend` entity id for the closed-edge `aTool.Bind`
/// (`cxx:495`). `bind_vend` records that bind.
pub(in crate::step) fn make_from_curve3d_make_edge(
    b: &TopoBuilder,
    mut curve: Arc<dyn Curve>,
    v1: &Vertex,
    v2: &mut Vertex,
    u1: f64,
    u2: f64,
    vend_ref: usize,
    bind_vend: &mut dyn FnMut(usize, &TopoShape),
    fail: &mut dyn FnMut(String),
    warn: &mut dyn FnMut(String),
) -> MakeFromCurve3dEdge {
    match try_init_3d_vertices(&curve, Some(v1), Some(v2), u1, u2) {
        Ok(build) => {
            // `cxx:482-485`: `E = ME.Edge(); B.Range(E, U1, U2)`.
            let e = build_from_edge_build(b, curve, &build);
            GeometryRegistry::global().set_edge_range(&e.0, u1, u2);
            MakeFromCurve3dEdge::Edge(e)
        }
        Err(MakeEdgeError::DifferentPointsOnClosedCurve) => {
            // `cxx:489-541`
            if curve.is_closed() {
                // `cxx:495-511`: bind Vend -> V1, retry with V2 = V1.Reversed().
                bind_vend(vend_ref, &v1.0);
                *v2 = Vertex(v1.0.oriented(Orientation::Reversed));
                match try_init_3d_vertices(&curve, Some(v1), Some(v2), u1, u2) {
                    Ok(build) => {
                        warn(
                            "Wrong topology corrected : Closed Edge with TWO different Vertices"
                                .into(),
                        );
                        MakeFromCurve3dEdge::Edge(build_from_edge_build(b, curve, &build))
                    }
                    Err(err) => {
                        decode_and_adjust(err, &mut curve, v1, v2, fail, warn);
                        MakeFromCurve3dEdge::Edge(make_edge_unchecked(
                            b, curve, v1, v2, u1, u2,
                        ))
                    }
                }
            } else if !occt_topo::topo_tools::is_same(&v1.0, &v2.0) {
                // `cxx:522-533`: null-arc length -> substitute a line segment.
                warn("This edge has null arc length".into());
                let p1 = BRepTool::vertex_point(v1);
                let p2 = BRepTool::vertex_point(v2);
                let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(&p1, &p2)) else {
                    warn("NULL EDGE, SKIPPED".into());
                    return MakeFromCurve3dEdge::NullSkipped;
                };
                let c1: Arc<dyn Curve> =
                    Arc::new(GeomLine::new(GpLin::from_pnt_dir(p1, dir)));
                let u2n = p1.distance(&p2);
                MakeFromCurve3dEdge::Edge(make_edge_unchecked(b, c1, v1, v2, 0.0, u2n))
            } else {
                // `cxx:536-539`
                warn("NULL EDGE, SKIPPED".into());
                MakeFromCurve3dEdge::NullSkipped
            }
        }
        Err(err) => {
            // `cxx:543-548`
            decode_and_adjust(err, &mut curve, v1, v2, fail, warn);
            MakeFromCurve3dEdge::Edge(make_edge_unchecked(b, curve, v1, v2, u1, u2))
        }
    }
}

/// `MakeFromCurve3D` (`TranslateEdge.cxx:451-472`): a line that keeps a
/// constant offset from both vertices and whose parameter span equals the
/// vertex distance is translated onto the vertices.
fn shift_displaced_line(
    curve: Arc<dyn Curve>,
    p1: &GpPnt,
    p2: &GpPnt,
    w1: f64,
    w2: f64,
    preci: f64,
) -> Arc<dyn Curve> {
    if !curve.is_line() {
        return curve;
    }
    let temp1 = curve.d0(w1).distance(p1);
    let temp2 = curve.d0(w2).distance(p2);
    if temp1 <= preci && temp2 <= preci {
        return curve;
    }
    if (temp1 - temp2).abs() >= preci {
        return curve;
    }
    if ((w2 - w1).abs() - p1.distance(p2)).abs() >= occt_core::precision::CONFUSION {
        return curve;
    }
    let d1 = curve.d1(0.0).1;
    let Ok(dir) = GpDir::from_vec(&d1) else {
        return curve;
    };
    let origin = p1.translated_vec(&GpVec::from_xyz(&dir.xyz().multiplied(-w1)));
    Arc::new(GeomLine::from_pnt_dir(origin, dir))
}

/// `StepToTopoDS_TranslateEdge::MakeFromCurve3D` (`cxx:442-444`): the edge range
/// is `ShapeAnalysis_Curve::Project` of both endpoint points with
/// `AdjustToEnds = false` — for **every** curve type, with no analytic-type
/// dispatch for the range itself and no endpoint-distance shortcut. `Project`
/// keeps its own endpoint early-exit for `Geom_BoundedCurve` (`cxx:161-182`) and
/// has no failure channel (`ShapeAnalysis_Curve.cxx:147-201` always produces a
/// parameter); `UpdateParam3d` (cxx:446) and the displaced-Line shift
/// (cxx:451-472) are applied by [`edge_from_curve3d`].
pub(in crate::step) fn edge_params_for_curve(curve: &dyn Curve, p1: &GpPnt, p2: &GpPnt) -> (f64, f64) {
    const PRECI: f64 = 1e-3;
    // `ShapeAnalysis_Curve::Project(..., AdjustToEnds=false)` via the shared
    // TKShHealing port (`project_range`) — same control flow as
    // `MakeFromCurve3D` (`TranslateEdge.cxx:442-444`).
    let cf = curve.first_parameter();
    let cl = curve.last_parameter();
    let u1 = occt_topo::shhealing::shape_analysis_curve::project_range(
        curve, p1, PRECI, cf, cl, false,
    )
    .param;
    let u2 = occt_topo::shhealing::shape_analysis_curve::project_range(
        curve, p2, PRECI, cf, cl, false,
    )
    .param;
    (u1, u2)
}

/// `Geom_BoundedCurve` kind test used by `UpdateParam3d` (`cxx:238`).
fn is_geom_bounded_curve(curve: &dyn Curve) -> bool {
    curve.bspline_poles().is_some()
        || curve.bezier_poles().is_some()
        || curve.geom_trimmed_immediate().is_some()
}

/// `StepToTopoDS_GeometricTool::UpdateParam3d` (`GeometricTool.cxx:227-409`).
///
/// The first arm clamps projected params onto a non-closed
/// `Geom_BoundedCurve` using `Geom_Curve::IsClosed()` (`cxx:238`), not a
/// `preci`-distance check. Using `preci` here wrongly treats short open
/// BSplines (chord < preci) as closed and skips the clamp - that left
/// TDB face#843 edge range outside the 3D domain and poisoned whole-shape
/// IncrementalMesh.
fn update_param3d(
    curve: Arc<dyn Curve>,
    w1: &mut f64,
    w2: &mut f64,
    preci: f64,
) -> Arc<dyn Curve> {
    let cf = curve.first_parameter();
    let cl = curve.last_parameter();
    let start = curve.d0(cf);
    let end = curve.d0(cl);

    // `cxx:238-268`: `IsKind(Geom_BoundedCurve) && !IsClosed()`.
    if is_geom_bounded_curve(curve.as_ref()) && !curve.is_closed() {
        if *w1 < cf {
            *w1 = cf;
        } else if *w1 > cl {
            *w1 = cl;
        }
        if *w2 < cf {
            *w2 = cf;
        } else if *w2 > cl {
            *w2 = cl;
        }
    }

    if *w1 < *w2 {
        return curve;
    }

    if curve.is_periodic() {
        // `cxx:275-279`.
        occt_topo::geom_bnd_lib_elclib2d::adjust_periodic(
            cf,
            cl,
            occt_core::precision::PCONFUSION,
            w1,
            w2,
        );
        return curve;
    }

    if curve.is_closed() {
        // `cxx:281-327`.
        if (*w2 - cf).abs() < occt_core::precision::PCONFUSION {
            *w2 = cl;
        } else if (*w1 - cl).abs() < occt_core::precision::PCONFUSION {
            *w1 = cf;
        } else {
            if curve.d0(*w1).distance(&start) < preci {
                *w1 = cf;
            }
            if curve.d0(*w2).distance(&end) < preci {
                *w2 = cl;
            }
            if (*w2 - *w1).abs() < occt_core::precision::PCONFUSION {
                *w1 = cf;
                *w2 = cl;
            } else if *w1 > *w2 {
                std::mem::swap(w1, w2);
            }
        }
        return curve;
    }

    if curve.bspline_poles().is_some() {
        // `cxx:329-379`: BSpline whose ends coincide within `preci`, or
        // reversed range on a non-coincident BSpline.
        if start.distance(&end) <= preci {
            if (*w2 - cf).abs() < occt_core::precision::PCONFUSION {
                *w2 = cl;
            } else if (*w1 - cl).abs() < occt_core::precision::PCONFUSION {
                *w1 = cf;
            } else if *w1 > *w2 {
                std::mem::swap(w1, w2);
            }
            if (*w1 - *w2).abs() < occt_core::precision::PCONFUSION
                || (*w1 - *w2).abs() == 0.0
            {
                *w1 = cf;
                *w2 = cl;
            }
            return curve;
        } else if *w1 > *w2 {
            // `cxx:364-372`: Reverse a per-edge copy (STEP curve cache is shared).
            let rp = |w: f64| curve.reversed_parameter(w);
            *w1 = rp(*w1);
            *w2 = rp(*w2);
            let rev: Arc<dyn Curve> = Arc::from(curve.reversed());
            if (*w1 - *w2).abs() < occt_core::precision::PCONFUSION || *w1 == *w2 {
                *w1 = rev.first_parameter();
                *w2 = rev.last_parameter();
            }
            return rev;
        }
        if *w1 == *w2 {
            *w1 = cf;
            *w2 = cl;
        }
        return curve;
    }

    // `cxx:381-405`: UpdateParam3d failed arm.
    if *w1 > *w2 {
        let rp = |w: f64| curve.reversed_parameter(w);
        *w1 = rp(*w1);
        *w2 = rp(*w2);
        let rev: Arc<dyn Curve> = Arc::from(curve.reversed());
        if *w1 == *w2 {
            *w1 -= occt_core::precision::PCONFUSION;
            *w2 += occt_core::precision::PCONFUSION;
        }
        return rev;
    }
    if *w1 == *w2 {
        *w1 -= occt_core::precision::PCONFUSION;
        *w2 += occt_core::precision::PCONFUSION;
    }
    curve
}
