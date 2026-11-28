use super::degenerated::{wire_data_insert, wire_data_set};
use super::*;

/// `ShapeAnalysis_Wire::CheckLacking(num, Tolerance, p2d1, p2d2)`
/// (`ShapeAnalysis_Wire.cxx:1711-1793`).
///
/// `None` covers both `FAIL` (missing vertex / pcurve, `cxx:1732-1750`) and the
/// "no gap" exit `myMax2d < tol2d * tol2d` (`cxx:1776-1780`) - the two states
/// `FixLacking` treats the same way (`cxx:3629-3635`).
pub(in crate::shhealing) struct LackingCheck {
    pub(in crate::shhealing) p2d1: GpPnt2d,
    pub(in crate::shhealing) p2d2: GpPnt2d,
    /// `MaxDistance2d()` (`cxx:1782`).
    pub(in crate::shhealing) max2d: f64,
    /// `MaxDistance3d()` (`cxx:1783`).
    pub(in crate::shhealing) max3d: f64,
    /// `LastCheckStatus(ShapeExtend_DONE2)` (`cxx:1786-1791`).
    pub(in crate::shhealing) done2: bool,
}

pub(in crate::shhealing) fn check_lacking(wire: &Wire, face: &Face, num: usize, tolerance: f64) -> Option<LackingCheck> {
    // `ShapeAnalysis_Wire` indexes `WireData()`, i.e. [`stored_manifold_edges`],
    // not `TopoDS_Iterator` child order (`ShapeAnalysis_Wire.cxx:1723-1728`).
    let edges = stored_manifold_edges(wire);
    let nb = edges.len();
    if nb < 1 {
        return None;
    }
    // `cxx:1723-1726`.
    let n2 = if num > 0 { num } else { nb };
    let n1 = if n2 > 1 { n2 - 1 } else { nb };
    if n1 > nb || n2 > nb {
        return None;
    }
    let e1 = edges[n1 - 1].clone();
    let e2 = edges[n2 - 1].clone();
    let surf = BRepTool::face_surface(face)?;
    // `cxx:1729-1741`: `LastVertex(E1)` / `FirstVertex(E2)` through
    // `BRepTools::Compare`.
    let (v1, v2) = (last_vertex(&e1)?, first_vertex(&e2)?);
    if !vertices_coincide(&v1, &v2) {
        if std::env::var("DOGS_LACKING_TRACE").is_ok() {
            eprintln!("LACKING none reason=vertices num={num} nb={nb} n1={n1} n2={n2}");
        }
        return None;
    }
    // `cxx:1746-1767`: `sae.PCurve(..., orient=true)` orders the range as
    // FirstVertex -> LastVertex, so `b` is the junction parameter of E1 and `a`
    // the junction parameter of E2 (`ShapeAnalysis_Edge.cxx:218-227`).
    let Some((c2d1, _a1, b1)) = curve_on_surface_oriented(&e1, face, true) else {
        if std::env::var("DOGS_LACKING_TRACE").is_ok() {
            eprintln!("LACKING none reason=pcurve1 num={num} nb={nb} n1={n1} n2={n2}");
        }
        return None;
    };
    let (p2d1, mut v1t) = c2d1.d1(b1);
    if e1.0.orientation().is_reversed() {
        v1t.reverse();
    }
    let (c2d2, a2, _b2) = curve_on_surface_oriented(&e2, face, true)?;
    let (p2d2, mut v2t) = c2d2.d1(a2);
    if e2.0.orientation().is_reversed() {
        v2t.reverse();
    }
    // `cxx:1768-1780`.
    let v12 = GpVec2d::new(p2d2.x() - p2d1.x(), p2d2.y() - p2d1.y());
    let mut max2d = v12.square_magnitude();
    let mut tol = BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2));
    if tolerance > occt_core::precision::REAL_SMALL && tolerance < tol {
        tol = tolerance; // `cxx:1773`
    }
    let tol2d = 2.0
        * occt_geom::approx_same_parameter::u_resolution(surf.as_ref(), tol)
            .max(occt_geom::approx_same_parameter::v_resolution(surf.as_ref(), tol));
    if std::env::var("DOGS_LACKING_TRACE").is_ok() {
        eprintln!(
            "LACKING check num={num} nb={nb} n1={n1} n2={n2} max2d={:.6e} tol2d={:.6e} tol={:.6e} tol2d2={:.6e}",
            max2d.sqrt(),
            tol2d,
            tol,
            tol2d * tol2d
        );
    }
    if max2d < tol2d * tol2d {
        return None;
    }
    max2d = max2d.sqrt();
    let max3d = tol * max2d / tol2d.max(occt_core::precision::REAL_SMALL);
    // `cxx:1786-1791`: `myMax2d < PConfusion`, or the 2d gap points against the
    // wire direction at either end ("back-going" zigzag).
    let done2 = max2d < PCONFUSION
        || (v1t.square_magnitude() > occt_core::precision::REAL_SMALL
            && v12.angle(&v1t).abs() > 0.9 * std::f64::consts::PI)
        || (v2t.square_magnitude() > occt_core::precision::REAL_SMALL
            && v12.angle(&v2t).abs() > 0.9 * std::f64::consts::PI);
    Some(LackingCheck {
        p2d1,
        p2d2,
        max2d,
        max3d,
        done2,
    })
}

/// `TryNewPCurve` (`ShapeFix_Wire.cxx:2215-2246`): deviation of `c2d` against
/// the edge's own 3D curve, measured by `ShapeFix_Edge::FixSameParameter`
/// (`cxx:2241`) on a temporary edge.
pub(in crate::shhealing) fn try_new_pcurve(
    edge: &Edge,
    face: &Face,
    c2d: Arc<dyn Curve2d>,
    first: f64,
    last: f64,
) -> Option<(Arc<dyn Curve2d>, f64, f64, f64)> {
    let curve = BRepTool::edge_curve(edge)?; // `cxx:2223-2227`
    let (f, l) = BRepTool::edge_parameters(edge);
    // `cxx:2230-2236`: `BRepBuilderAPI_MakeEdge(crv, f, l)` + `SetRange3d`.
    let builder = TopoBuilder::new();
    let tmp = builder.make_edge(curve, f, l);
    let reg = GeometryRegistry::global();
    let face_key = GeometryRegistry::shape_key(&face.0);
    // `cxx:2238-2243`: `BRepBuilderAPI_MakeEdge` leaves the edge tolerance at
    // `BRep_TEdge`'s constructor value `RealEpsilon()`
    // (`BRep_TEdge.cxx:32-38`), and `B.UpdateEdge(edge, c2d, face, 0.)`
    // (`cxx:2239`) is `TE->UpdateTolerance(0.)`, a max, so it stays there.
    // `B.Range(edge, face, first, last)` (`cxx:2240`), `B.SameRange(edge,
    // false)` (`cxx:2242`) and no `SameParameter` flag (`cxx:2243`).
    reg.set_edge_pcurve(&tmp.0, face_key, c2d);
    reg.set_pcurve_range(&tmp.0, face_key, first, last);
    reg.set_edge_tolerance(&tmp.0, occt_core::precision::COMPUTATIONAL);
    reg.set_same_range(&tmp.0, false);
    // `cxx:2244`: `sfe->FixSameParameter(edge, face)`.
    fix_same_parameter(&tmp, face);
    // `cxx:2245-2246`.
    let (new_c2d, nf, nl) = curve_on_surface_oriented(&tmp, face, false)?;
    Some((new_c2d, nf, nl, BRepTool::edge_tolerance(&tmp)))
}

/// The four in-place outputs of `TryBendingPCurve`
/// (`ShapeFix_Wire.cxx:3534-3538`): `c2d`, `first`, `last`, `tol`. The C++
/// function assigns only the ones its control flow reaches, so a failure after
/// `c2d = bs` (`cxx:3593`) leaves `c2d` assigned at the new candidate while
/// `first`/`last` keep the range `sae.PCurve` wrote (`cxx:3542`) and `tol` keeps
/// its previous value. `None` models a null handle.
pub(in crate::shhealing) struct BendParam {
    curve: Option<Arc<dyn Curve2d>>,
    first: f64,
    last: f64,
    tol: f64,
}

impl BendParam {
    /// `double bendtol1 = 0., bendtol2 = 0.; ... bendf1 = 0., bendl1 = 0. ...`
    /// (`cxx:3664-3666`).
    fn new() -> Self {
        BendParam {
            curve: None,
            first: 0.0,
            last: 0.0,
            tol: 0.0,
        }
    }
}

/// `TryBendingPCurve(E, face, p2d, end, c2d, first, last, tol)`
/// (`ShapeFix_Wire.cxx:3532-3613`). `out` is mutated in place, exactly as the
/// C++ reference parameters are.
pub(in crate::shhealing) fn try_bending_pcurve(
    edge: &Edge,
    face: &Face,
    p2d: GpPnt2d,
    end: bool,
    out: &mut BendParam,
) -> bool {
    // `cxx:3542-3545`: `sae.PCurve(E, face, c2d, first, last, false)`.
    let Some((c2d, first, last)) = curve_on_surface_oriented(edge, face, false) else {
        return false;
    };
    out.curve = Some(c2d.clone());
    out.first = first;
    out.last = last;
    // `cxx:3550-3564`: exact `Geom2d_BSplineCurve` is copied; every other kind
    // (including `Geom2d_TrimmedCurve`) goes through
    // `Geom2dTrimmedCurve` + `Geom2dConvert::CurveToBSplineCurve`.
    // `Curve2d::bspline2d` is `None` for trimmed wrappers (not `IsKind`).
    let exact_bs = c2d.bspline2d().is_some();
    let mut bs = if exact_bs {
        match c2d.bspline_copy2d() {
            Some(b) => b,
            None => return false,
        }
    } else {
        // `cxx:3556-3559` / catch at `:3605-3612`: one Convert call; failure
        // is "no bend".
        let trim = Geom2dTrimmedCurve::new(c2d.clone(), first, last);
        match occt_geom2d::curve_to_bspline_curve_bspl(
            &trim,
            occt_geom2d::DEFAULT_PARAMETERISATION,
        ) {
            Some(b) => b,
            None => {
                if std::env::var("DOGS_LACKING_TRACE").is_ok() {
                    eprintln!(
                        "LACKING bend-fail convert exact_bs=0 first={first:.6e} last={last:.6e}"
                    );
                }
                return false;
            }
        }
    };
    // `cxx:3567-3594`: bend the end pole; `Segment` when multiplicity is
    // insufficient at the current ends.
    // OCCT calls `Segment(first, last)` with the raw (possibly reversed) range
    // (`cxx:3579`); Geom2d_BSplineCurve::Segment requires U1 <= U2, so order
    // them the same way OCCT's Segment does after its DomainError check.
    let par = if end { last } else { first };
    let deg = bs.degree();
    let bend_end = |bs: &mut Geom2dBSplineCurve, par: f64, p2d: GpPnt2d| -> bool {
        let (_, umults) = bs.distinct_knots_and_mults();
        let m1 = umults.first().copied().unwrap_or(0) as usize;
        let mn = umults.last().copied().unwrap_or(0) as usize;
        if (bs.first_parameter() - par).abs() < PCONFUSION && m1 > deg {
            bs.set_pole(1, &p2d);
            true
        } else if (bs.last_parameter() - par).abs() < PCONFUSION && mn > deg {
            bs.set_pole(bs.nb_poles(), &p2d);
            true
        } else {
            false
        }
    };
    if !bend_end(&mut bs, par, p2d) {
        // `cxx:3579-3593`: `Segment(first, last)` then retry SetPole.
        let (u1, u2) = if first <= last {
            (first, last)
        } else {
            (last, first)
        };
        if bs.segment(u1, u2, PCONFUSION).is_err() {
            if std::env::var("DOGS_LACKING_TRACE").is_ok() {
                eprintln!(
                    "LACKING bend-fail segment exact_bs={} deg={deg} f={first:.6e} l={last:.6e} par={par:.6e} bf={:.6e} bl={:.6e}",
                    exact_bs as u8,
                    bs.first_parameter(),
                    bs.last_parameter(),
                );
            }
            return false;
        }
        if !bend_end(&mut bs, par, p2d) {
            if std::env::var("DOGS_LACKING_TRACE").is_ok() {
                let (_, umults) = bs.distinct_knots_and_mults();
                eprintln!(
                    "LACKING bend-fail setpole exact_bs={} deg={deg} m1={:?} mn={:?} par={par:.6e} bf={:.6e} bl={:.6e}",
                    exact_bs as u8,
                    umults.first(),
                    umults.last(),
                    bs.first_parameter(),
                    bs.last_parameter(),
                );
            }
            return false;
        }
    }
    let candidate: Arc<dyn Curve2d> = Arc::new(bs);
    // `cxx:3593`: `c2d = bs` happens before the tolerance check.
    out.curve = Some(candidate.clone());
    // `cxx:3596-3601`.
    match try_new_pcurve(edge, face, candidate, first, last) {
        Some((c, f, l, tol)) => {
            out.curve = Some(c);
            out.first = f;
            out.last = l;
            out.tol = tol;
            true
        }
        None => {
            if std::env::var("DOGS_LACKING_TRACE").is_ok() {
                eprintln!("LACKING bend-fail try_new_pcurve exact_bs={}", exact_bs as u8);
            }
            false
        }
    }
}

/// `ShapeFix_Wire::FixLacking(const int num, const bool force)`
/// (`ShapeFix_Wire.cxx:3617-3975`).
///
/// NOT PORTED: the `Context()->Replace` calls at `cxx:3881-3899` only update
/// the `ShapeBuild_ReShape` map (this pass runs without a context), and the two
/// `BRep_Tool::Degenerated` arms at `cxx:3819-3825` have empty bodies in OCCT
/// itself.
pub(in crate::shhealing) fn fix_lacking_one(
    wire: &mut Wire,
    face: &Face,
    num: usize,
    force: bool,
    preci: f64,
    max_tol: f64,
    topo_mode: bool,
) -> bool {
    // `ShapeAnalysis_Wire::IsReady()`: `!myWire.IsNull() && NbEdges() > 0`
    // (`ShapeAnalysis_Wire.hxx`), checked at `cxx:3620-3623`. `NbEdges` is
    // WireData manifold count (`ShapeExtend_WireData.cxx:576-579`).
    let edges = stored_manifold_edges(wire);
    let nb = edges.len();
    if nb == 0 {
        return false;
    }
    // `cxx:3627-3635`: `CheckLacking(num, force ? Precision() : 0.)`, then bail
    // unless it reported `DONE`.
    let tolerance = if force { preci } else { 0.0 };
    let Some(check) = check_lacking(wire, face, num, tolerance) else {
        return false;
    };
    // `cxx:3640-3647`.
    let n2 = if num > 0 { num } else { nb };
    let n1 = if n2 > 1 { n2 - 1 } else { nb };
    if n1 > nb || n2 > nb {
        return false;
    }
    let e1 = edges[n1 - 1].clone();
    let e2 = edges[n2 - 1].clone();
    let (Some(v1), Some(v2)) = (last_vertex(&e1), first_vertex(&e2)) else {
        return false;
    };
    // `cxx:3652`.
    let tol = BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2));
    let dist2d = check.max2d;
    let mut inctol = check.max3d;
    let p2d1 = check.p2d1;
    let p2d2 = check.p2d2;
    let Some(surf) = BRepTool::face_surface(face) else {
        return false;
    };
    let reg = GeometryRegistry::global();
    let face_key = GeometryRegistry::shape_key(&face.0);
    // `BRep_Tool::IsClosed(E, face)` (`BRep_Tool.cxx:795-841`): a plane is
    // never closed; otherwise the edge carries two pcurves on this face.
    let is_closed = |e: &Edge| crate::brep_tool::BRepTool::is_closed_edge_face(e, face);
    let tol_e1 = BRepTool::edge_tolerance(&e1);
    let tol_e2 = BRepTool::edge_tolerance(&e2);
    let mut tol1 = CONFUSION; // `cxx:3659-3660`
    let mut tol2 = CONFUSION;
    let mut p3d1: Option<GpPnt> = None;
    let mut p3d2: Option<GpPnt> = None;

    // `cxx:3662-3713`: bend speculation. `myGeomMode` is true
    // (`ShapeFix_Wire.cxx:169`).
    let mut bp1 = BendParam::new();
    let mut bp2 = BendParam::new();
    let mut ok1 = false;
    let mut ok2 = false;
    if !is_closed(&e1) && !is_closed(&e2) {
        let mid = GpPnt2d::new(0.5 * (p2d1.x() + p2d2.x()), 0.5 * (p2d1.y() + p2d2.y()));
        let end1 = e1.0.orientation() == Orientation::Forward;
        let end2 = e2.0.orientation() == Orientation::Reversed;
        ok1 = try_bending_pcurve(&e1, face, mid, end1, &mut bp1);
        ok2 = try_bending_pcurve(&e2, face, mid, end2, &mut bp2);
        if ok1 && !ok2 {
            // `cxx:3686-3697`.
            bp2.tol = tol_e2;
            ok1 = try_bending_pcurve(&e1, face, p2d2, end1, &mut bp1);
        } else if !ok1 && ok2 {
            // `cxx:3698-3709`. OCCT passes `E2.Orientation() == TopAbs_FORWARD`
            // for this retry while the first call at `cxx:3681` tested
            // REVERSED; reproduced as written.
            bp1.tol = tol_e1;
            let end2_retry = e2.0.orientation() == Orientation::Forward;
            ok2 = try_bending_pcurve(&e2, face, p2d1, end2_retry, &mut bp2);
        }
        if !ok1 && !ok2 {
            bp1.curve = None; // `cxx:3710-3712`: `bendc1.Nullify()`
        }
    }

    // `cxx:3716-3817`: selector of solutions.
    let mut do_increase = false;
    let mut do_add_long = false;
    let mut do_add_closed = false;
    let mut do_add_degen = false;
    let mut do_bend = false;
    let bendtol1 = bp1.tol;
    let bendtol2 = bp2.tol;
    let bend_ready = bp1.curve.is_some() && bp2.curve.is_some();
    if bend_ready
        && ((bendtol1 < tol_e1 && bendtol2 < tol_e2)
            || (inctol < preci && bendtol1 < inctol && bendtol2 < inctol))
    {
        do_bend = true; // `cxx:3727-3732`
    } else if inctol < preci {
        do_increase = true; // `cxx:3735-3738`
    } else if !reg.is_degenerated_edge(&e2.0) && !reg.is_degenerated_edge(&e1.0) {
        // `cxx:3745` / `cxx:3806`: `myTopoMode`. Face-path callers set it true
        // (`ShapeFix_Shape.cxx:199-200`, `WireFixModes::iges_face` /
        // `step_face`, `iges_process_shape::perform_face`); ClearModes leaves
        // it false for free wires.
        if topo_mode {
            // `cxx:3748-3762`: `sae.Curve3d(E1, c3d, a, b, true)` gives `b` at
            // LastVertex and `a` at FirstVertex.
            let Some(c1) = BRepTool::edge_curve(&e1) else {
                return false; // `cxx:3749-3753` FAIL1
            };
            let (mut a1, mut b1p) = BRepTool::edge_parameters(&e1);
            if e1.0.orientation().is_reversed() {
                std::mem::swap(&mut a1, &mut b1p);
            }
            let q1 = c1.d0(b1p);
            let dist2d3d1 = q1.distance(&surf.d0(p2d1.x(), p2d1.y()));
            let Some(c2) = BRepTool::edge_curve(&e2) else {
                return false; // `cxx:3756-3760` FAIL1
            };
            let (mut a2, mut b2p) = BRepTool::edge_parameters(&e2);
            if e2.0.orientation().is_reversed() {
                std::mem::swap(&mut a2, &mut b2p);
            }
            let q2 = c2.d0(a2);
            let dist2d3d2 = q2.distance(&surf.d0(p2d2.x(), p2d2.y()));
            // `cxx:3764-3769`.
            tol1 = tol_e1.max(dist2d3d1);
            tol2 = tol_e2.max(dist2d3d2);
            let tol0 = tol1 + tol2;
            let dist3d2 = q1.square_distance(&q2);
            p3d1 = Some(q1);
            p3d2 = Some(q2);
            if !check.done2
                && dist3d2 > 1.25 * tol0 * tol0
                && (force || dist3d2 > preci * preci || inctol > max_tol)
            {
                do_add_long = true; // `cxx:3771-3777`
            }
        }
        // `cxx:3781-3791`.
        if !do_add_long
            && inctol < max_tol
            && !is_degenerated_2d(surf.as_ref(), p2d1, p2d2, 2.0 * tol, 10.0)
        {
            if bend_ready && bendtol1 < inctol && bendtol2 < inctol {
                do_bend = true;
            } else {
                do_increase = true;
            }
        } else if !do_add_long {
            // `cxx:3799-3815`.
            let p1 = BRepTool::vertex_point(&v1);
            let p2 = BRepTool::vertex_point(&v2);
            let pv = GpPnt::new(
                0.5 * (p1.x() + p2.x()),
                0.5 * (p1.y() + p2.y()),
                0.5 * (p1.z() + p2.z()),
            );
            let pm = surf.d0(0.5 * (p2d1.x() + p2d2.x()), 0.5 * (p2d1.y() + p2d2.y()));
            let dist = pv.distance(&pm);
            if dist <= tol {
                do_add_degen = true;
            } else if topo_mode {
                do_add_closed = true; // `cxx:3806-3808`
            } else if dist <= max_tol {
                // `cxx:3810-3814`: `!myTopoMode` fallback.
                do_add_degen = true;
                do_increase = true;
                inctol = dist;
            }
        }
    }

    if std::env::var("DOGS_LACKING_TRACE").is_ok() {
        let deg2d = is_degenerated_2d(surf.as_ref(), p2d1, p2d2, 2.0 * tol, 10.0);
        let pa = surf.d0(p2d1.x(), p2d1.y());
        let pb = surf.d0(p2d2.x(), p2d2.y());
        let pm = surf.d0(0.5 * (p2d1.x() + p2d2.x()), 0.5 * (p2d1.y() + p2d2.y()));
        let chord = pa
            .distance(&pb)
            .max(pm.distance(&pa))
            .max(pm.distance(&pb));
        let ru = occt_geom::approx_same_parameter::u_resolution(surf.as_ref(), 1.0);
        let rv = occt_geom::approx_same_parameter::v_resolution(surf.as_ref(), 1.0);
        let (d3, t0) = match (p3d1.as_ref(), p3d2.as_ref()) {
            (Some(a), Some(b)) => (a.distance(b), tol1 + tol2),
            _ => (f64::NAN, f64::NAN),
        };
        // `ShapeFix_Edge::FixVertexTolerance(edge, face)` as `ShapeFix_Wire`
        // would compute it at this instant; shows whether round 1 already had
        // the tolerance that gates `CheckLacking`.
        let gv1 = grown_vertex_tolerances_on_face(&e1, face);
        let gv2 = grown_vertex_tolerances_on_face(&e2, face);
        let (g1, g2) = match (gv1, gv2) {
            (Some(a), Some(b)) => (a.toler1.max(a.toler2), b.toler1.max(b.toler2)),
            _ => (f64::NAN, f64::NAN),
        };
        eprintln!(
            "LACKING select face={face_key:#x} num={num} nb={nb} dist2d={dist2d:.6e} inctol={inctol:.6e} preci={preci:.6e} max_tol={max_tol:.6e} tol={tol:.6e} deg2d={} done2={} chord={chord:.6e} d3={d3:.6e} t0={t0:.6e} ru={ru:.6e} rv={rv:.6e} bend_ready={} bt1={bendtol1:.6e} bt2={bendtol2:.6e} te1={tol_e1:.6e} te2={tol_e2:.6e} gv1={g1:.6e} gv2={g2:.6e} pv1={pv1:p} pv2={pv2:p} topo={} bend={} inc={} addL={} addD={} addC={} p2d1=({:.6},{:.6}) p2d2=({:.6},{:.6}) pa=({:.9},{:.9},{:.9}) pb=({:.9},{:.9},{:.9}) pe1={pe1:p} pe2={pe2:p}",
            deg2d as u8,
            check.done2 as u8,
            bend_ready as u8,
            topo_mode as u8,
            do_bend as u8,
            do_increase as u8,
            do_add_long as u8,
            do_add_degen as u8,
            do_add_closed as u8,
            p2d1.x(),
            p2d1.y(),
            p2d2.x(),
            p2d2.y(),
            pa.x(),
            pa.y(),
            pa.z(),
            pb.x(),
            pb.y(),
            pb.z(),
            pv1 = std::sync::Arc::as_ptr(&v1.0.tshape) as *const (),
            pv2 = std::sync::Arc::as_ptr(&v2.0.tshape) as *const (),
            pe1 = std::sync::Arc::as_ptr(&e1.0.tshape) as *const (),
            pe2 = std::sync::Arc::as_ptr(&e2.0.tshape) as *const (),
        );
    }

    // `cxx:3830-3921`: add the new edge. `DONE2` is set at `cxx:3920` on all
    // three arms (`DONE3` at `cxx:3910` for the degenerated edge, `DONE4` at
    // `cxx:3916` for the closed one), so every arm reports a fix.
    let mut done = false;
    if do_add_long || do_add_degen || do_add_closed {
        let builder = TopoBuilder::new();
        // `cxx:3835-3849`.
        let (new_v1, new_v2) = if do_add_long {
            let v1n = builder.make_vertex(p3d1.expect("doAddLong sets p3d1"), 0.0);
            let v2n = builder.make_vertex(p3d2.expect("doAddLong sets p3d2"), 0.0);
            v1n.set_tolerance(1.001 * tol1); // `cxx:3846`
            v2n.set_tolerance(1.001 * tol2); // `cxx:3847`
            (v1n, v2n)
        } else {
            (v1.clone(), v2.clone())
        };
        // `cxx:3852-3862`: `B.MakeEdge`, `B.Degenerated(edge, true)` before the
        // curve, `B.UpdateEdge(edge, theLine2d, face, Precision::Confusion())`,
        // `B.Range(edge, face, 0, dist2d)`.
        let v12 = GpVec2d::new(p2d2.x() - p2d1.x(), p2d2.y() - p2d1.y());
        let Ok(dir2d) = GpDir2d::from_vec2d(&v12) else {
            return false;
        };
        let line2d: Arc<dyn Curve2d> = Arc::new(Geom2dLine::from_pnt_dir(p2d1, dir2d));
        // `ShapeBuild_Edge::BuildCurve3d` (`cxx:3866`) approximates the 3D image
        // of the pcurve on the face. This port's `EdgeGeom` always needs a 3D
        // curve, and the pcurve image is the curve `BRepAdaptor_Curve` resolves
        // once the same edge exists - the adapter `fix_degenerated` uses for its
        // own curve-less edge (`ShapeFix_Wire.cxx:2165-2168`).
        let curve3d: Arc<dyn Curve> = Arc::new(crate::meshing::edge_discret::CurveOnSurface::new(
            line2d.clone(),
            surf.clone(),
            0.0,
            dist2d,
        ));
        let mut new_edge = builder.make_edge(curve3d, 0.0, dist2d);
        reg.set_edge_pcurve(&new_edge.0, face_key, line2d);
        reg.set_pcurve_range(&new_edge.0, face_key, 0.0, dist2d);
        reg.set_edge_tolerance(&new_edge.0, CONFUSION);
        if do_add_degen {
            reg.set_degenerated(&new_edge.0, true);
        }
        builder.add_edge_vertices(&mut new_edge, &new_v1, &new_v2);
        // `cxx:3873-3901`: `doAddLong` re-points the two adjacent edges at the
        // new vertices.
        if do_add_long {
            let first_arg = if n1 == n2 { Some(&new_v2) } else { None };
            let ne1 = copy_replace_vertices_with(&e1, first_arg, Some(&new_v1));
            // WireData numbering, not child slot (`ShapeExtend_WireData::Set`).
            wire_data_set(wire, n1, &ne1);
            if n1 != n2 {
                let ne2 = copy_replace_vertices_with(&e2, Some(&new_v2), None);
                wire_data_set(wire, n2, &ne2);
            }
        }
        // `cxx:3905-3920`: `DONE2` is encoded on every arm of this branch.
        done = true;
        // `ShapeExtend_WireData::Add(edge, n2)` (`cxx:3919`) inserts before
        // `n2` in WireData order (`ShapeExtend_WireData.cxx:259-281`).
        if std::env::var("DOGS_LACKING_TRACE").is_ok() {
            let mid = GpPnt2d::new(
                0.5 * (p2d1.x() + p2d2.x()),
                0.5 * (p2d1.y() + p2d2.y()),
            );
            let deg_tol = 2.0 * tol;
            let a3 = surf.d0(p2d1.x(), p2d1.y());
            let b3 = surf.d0(p2d2.x(), p2d2.y());
            let m3 = surf.d0(mid.x(), mid.y());
            let max3d = a3
                .distance(&b3)
                .max(m3.distance(&a3))
                .max(m3.distance(&b3));
            let ru = occt_geom::approx_same_parameter::u_resolution(surf.as_ref(), 1.0);
            let rv = occt_geom::approx_same_parameter::v_resolution(surf.as_ref(), 1.0);
            let du = if ru >= PCONFUSION {
                (p2d1.x() - p2d2.x()).abs() / ru
            } else {
                0.0
            };
            let dv = if rv >= PCONFUSION {
                (p2d1.y() - p2d2.y()).abs() / rv
            } else {
                0.0
            };
            let is_deg = is_degenerated_2d(surf.as_ref(), p2d1, p2d2, deg_tol, 10.0);
            let mut stype = "other";
            let mut nu = 0i32;
            let mut nv = 0i32;
            let mut du_ = 0i32;
            let mut dv_ = 0i32;
            let mut up = 0u8;
            let mut vp = 0u8;
            let mut ur = 0u8;
            let mut vr = 0u8;
            let trimmed = surf.rectangular_trimmed_basis();
            let basis: &dyn occt_geom::Surface = match trimmed.as_ref() {
                Some(b) => b.as_ref(),
                None => surf.as_ref(),
            };
            if basis.is_bspline_surface() {
                stype = "bspl";
                nu = basis.nb_u_poles();
                nv = basis.nb_v_poles();
                du_ = basis.u_degree();
                dv_ = basis.v_degree();
                up = basis.is_u_periodic() as u8;
                vp = basis.is_v_periodic() as u8;
                if let Some((a, b)) = basis.bspline_rational_flags() {
                    ur = a as u8;
                    vr = b as u8;
                }
            } else if surf.gp_pln().is_some() {
                stype = "plane";
            } else if surf.revolution_basis_curve().is_some() {
                stype = "rev";
            }
            eprintln!(
                "LACKING insert n1={n1} n2={n2} nb={nb} degen={} surf={stype} nu={nu} nv={nv} deg={du_}/{dv_} per={up}/{vp} rat={ur}/{vr} p2d1=({:.6},{:.6}) p2d2=({:.6},{:.6}) mid=({:.6},{:.6}) inctol={inctol:.6e} dist2d={dist2d:.6e} tol={tol:.6e} preci={preci:.6e} maxtol={max_tol:.6e} ok1={} ok2={} bt1={:.6e} bt2={:.6e} te1={tol_e1:.6e} te2={tol_e2:.6e} isdeg={} max3d={max3d:.6e} degtol={deg_tol:.6e} ru={ru:.6e} rv={rv:.6e} du={du:.6e} dv={dv:.6e} lim={:.6e} bend={} inc={}",
                do_add_degen as u8,
                p2d1.x(),
                p2d1.y(),
                p2d2.x(),
                p2d2.y(),
                mid.x(),
                mid.y(),
                ok1 as u8,
                ok2 as u8,
                bendtol1,
                bendtol2,
                is_deg as u8,
                max3d * 10.0,
                do_bend as u8,
                do_increase as u8,
            );
        }
        wire_data_insert(wire, n2, &new_edge);
    } else if inctol > tol && inctol < max_tol {
        // `cxx:3924-3933`.
        if bend_ready && bendtol1 < inctol && bendtol2 < inctol {
            do_bend = true;
        } else {
            do_increase = true;
        }
    }

    // `cxx:3937-3956`: bend the pcurves. `B.UpdateEdge(E, bendc, face, bendtol)`
    // writes the pcurve, the COS range and the edge tolerance (`TE->
    // UpdateTolerance(Tol)` is a max, `BRep_Builder.cxx:655-671` /
    // `BRep_TEdge.hxx`).
    if do_bend {
        if let Some(bc1) = bp1.curve.as_ref() {
            reg.set_edge_pcurve(&e1.0, face_key, bc1.clone());
            reg.set_pcurve_range(&e1.0, face_key, bp1.first, bp1.last);
            reg.set_edge_tolerance(&e1.0, tol_e1.max(bendtol1));
        }
        if let Some(bc2) = bp2.curve.as_ref() {
            reg.set_edge_pcurve(&e2.0, face_key, bc2.clone());
            reg.set_pcurve_range(&e2.0, face_key, bp2.first, bp2.last);
            reg.set_edge_tolerance(&e2.0, tol_e2.max(bendtol2));
        }
        // `cxx:3943-3946`: `B.UpdateVertex` on all four vertices.
        for (v, t) in [
            (first_vertex(&e1), bendtol1),
            (last_vertex(&e1), bendtol1),
            (first_vertex(&e2), bendtol2),
            (last_vertex(&e2), bendtol2),
        ] {
            if let Some(v) = v {
                v.set_tolerance(BRepTool::vertex_tolerance(&v).max(t));
            }
        }
        // `cxx:3948-3951`: re-check the bent edges for self-intersections.
        // `myTopoMode` is false here, see the `cxx:3745` / `cxx:3806` note above.
        let _ = fix_self_intersecting_edge(wire, face, n1, preci);
        let _ = fix_self_intersecting_edge(wire, face, n2, preci);
        let _ = fix_intersecting_edges(wire, face, n2, preci, false);
        done = true;
    }

    // `cxx:3959-3963`.
    if do_increase {
        let old1 = BRepTool::vertex_tolerance(&v1);
        let old2 = BRepTool::vertex_tolerance(&v2);
        v1.set_tolerance(1.001 * inctol);
        v2.set_tolerance(1.001 * inctol);
        super::common::trace_vtol("INC", &v1, old1, 1.001 * inctol);
        super::common::trace_vtol("INC", &v2, old2, 1.001 * inctol);
        done = true;
    }

    done
}

/// `ShapeFix_Wire::FixLacking()` (`ShapeFix_Wire.cxx:1284-1295`) - `Perform`
/// calls it at `cxx:448` under `NeedFix(myFixLackingMode, ReorderOK)` with
/// `FromSTEP.FixShape.FixLackingMode = -1` (`STEPControl_Controller.cxx:237`),
/// so the gate is `ReorderOK`. Wired in `check_pcurves_and_shift` below.
///
/// The pass is translated branch for branch, including the `doBend` tail's
/// `FixSelfIntersectingEdge` / `FixIntersectingEdges` calls
/// (`ShapeFix_Wire.cxx:3948-3951`).
/// Previously it could not be wired: the in-memory cylinder used by
/// `step::tests::cylinder_roundtrip` had a lateral wire whose two rings ran the
/// same way (sum(du) = +4pi), so the closure junction showed
/// `p2d1 = (2*pi, 0)` / `p2d2 = (-2*pi, 0)` - both mapping to the same 3D
/// vertex `(2, 0, 0)`. `ShapeAnalysis_Wire::CheckLacking`
/// (`ShapeAnalysis_Wire.cxx:1767-1790`) has no period normalization, so it
/// reported DONE1 with `myMax2d = 4*pi` / `myMax3d = 2*pi` and `FixLacking`
/// selected the degenerated-edge branch (`cxx:3782-3806`). That malformed input
/// wire is fixed in `primitives/brep_prim_cylinder.rs` (`BRepPrimCylinder::make_cylinder` now
/// traverses the two rings oppositely, as OCCT's swept lateral face does), so
/// every junction of the cylinder's lateral loop is gap-free and this pass is a
/// no-op there.

pub(in crate::shhealing) fn fix_lacking_all(
    wire: &mut Wire,
    face: &Face,
    force: bool,
    preci: f64,
    max_tol: f64,
    topo_mode: bool,
) -> bool {
    let mut done = false;
    // `cxx:1291-1295`: `myClosedMode` is true (`ShapeFix_Wire.cxx:171`), so
    // `start = 1`; `NbEdges()` is re-read every iteration, so an inserted edge
    // extends the loop.
    let mut i = 1usize;
    while i <= wire_edges_nb(wire) {
        done |= fix_lacking_one(wire, face, i, force, preci, max_tol, topo_mode);
        i += 1;
    }
    done
}



