/// The plane/plane arm of `IntTools_FaceFace::Perform`
/// (`IntTools_FaceFace.cxx:396-438`): the only surface pair that never reaches
/// `IntPatch_Intersection`.
///
/// `IntPatch_ImpImpIntersection::IntPP` (`IntPatch_ImpImpIntersection.cxx:3106`
/// -3150) hands out the *unbounded* `gp_Lin` of the two planes with no vertices
/// (`IntPatch_GLine(linsol, false, trans1, trans2)`), so the 2D trimming of that
/// line has to happen here — `GeomInt_LineConstructor::Perform` refuses to trim
/// a vertex-free GLine (`GeomInt_LineConstructor.cxx:376-383`, "Keep a priori")
/// and would emit the `-Inf/+Inf` parameter pair.
///
/// Returns `(tangent_faces, curves)`. `tangent_faces` is
/// `IntAna_Same` (`cxx:2452-2456`); the empty/parallel and `!IsDone` arms
/// (`cxx:2446-2462`) return `(false, [])`.
///
/// `cxx:2533-2536`: the `theApprox2` else calls `SetFirstCurve2d`, so a
/// skipped second pcurve also clears the first one.
pub(crate) fn perform_planes(
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol_f1: f64,
    tol_f2: f64,
    tol_ang: f64,
    tol_tang: f64,
    approx1: bool,
    approx2: bool,
) -> (bool, Vec<FaceFaceCurve>) {
    use occt_geom::intana::{quadric_quadric, Quadric, QuadricIntersection};
    use occt_geom::projlib::{Plane as ProjLibPlane, Projector};

    let (Some(pln1), Some(pln2)) = (s1.gp_pln(), s2.gp_pln()) else {
        return (false, Vec::new());
    };
    let inter = quadric_quadric(
        &Quadric::Plane(pln1.clone()),
        &Quadric::Plane(pln2.clone()),
        tol_ang,
        tol_tang,
    );
    let QuadricIntersection::Line(lin) = inter else {
        // `IntAna_Same` (coincident planes), `IntAna_Empty` (parallel), and the
        // `!IsDone` arm all leave `theSeqOfCurve` untouched.
        return (matches!(inter, QuadricIntersection::Same), Vec::new());
    };

    let Some(lin2d1) = ProjLibPlane::with_line(&pln1, &lin).line().copied() else {
        return (false, Vec::new());
    };
    let Some(lin2d2) = ProjLibPlane::with_line(&pln2, &lin).line().copied() else {
        return (false, Vec::new());
    };

    let (u1, u2) = s1.u_range();
    let (v1, v2) = s1.v_range();
    let Some((p11, p12)) = classify_lin2d(u1, u2, v1, v2, &lin2d1, tol_tang) else {
        return (false, Vec::new());
    };
    let (u3, u4) = s2.u_range();
    let (v3, v4) = s2.v_range();
    let Some((p21, p22)) = classify_lin2d(u3, u4, v3, v4, &lin2d2, tol_tang) else {
        return (false, Vec::new());
    };

    // `cxx:2492-2508`: the parametric intervals must overlap.
    if p21 >= p12 || p22 <= p11 {
        return (false, Vec::new());
    }
    let pmin = p11.max(p21);
    let pmax = p12.min(p22);
    if pmax - pmin <= tol_tang {
        return (false, Vec::new());
    }

    let glin: Arc<dyn Curve> = Arc::new(GeomLine::new(lin));
    // `IntTools_Curve` keeps the `Geom_TrimmedCurve` (in *basis* parameters)
    // plus `FirstParameter`/`LastParameter`, so every `FaceFaceCurve` of this
    // int-tools layer is evaluated on basis parameters -- `GeomTrimmedCurve`
    // here would reparameterize to `[0, 1]` and shift every evaluation.
    let ct3d: Arc<dyn Curve> = Arc::new(GeomTrimmedCurveBasis::new(glin, pmin, pmax));

    let trim_lin2d = |l2d: &GpLin2d| -> Option<Arc<dyn Curve2d>> {
        let c2d: Arc<dyn Curve2d> =
            Arc::new(Geom2dLine::from_pnt_dir(l2d.location(), *l2d.direction()));
        Some(Arc::new(Geom2dTrimmedCurve::new(c2d, pmin, pmax)) as Arc<dyn Curve2d>)
    };
    let mut pcurve1 = if approx1 { trim_lin2d(&lin2d1) } else { None };
    // `cxx:2533-2536`: the `theApprox2` else calls `SetFirstCurve2d`, so a
    // skipped second pcurve also clears the first one.
    let pcurve2 = if approx2 {
        trim_lin2d(&lin2d2)
    } else {
        pcurve1 = None;
        None
    };

    // `cxx:2541-2555`: tolerance of a planar face/face curve is the wider face
    // tolerance, and the tangential one comes from `ComputeIntRange` over the
    // angle between the two planes.
    let angle = pln1.axis().direction().angle(pln2.axis().direction());
    let tangential =
        crate::int_tools_curve_box::curve_tangential_tolerance(true, true, tol_f1, tol_f2, Some(angle));
    let curve = FaceFaceCurve {
        kind: CurveKind::Line,
        curve: ct3d,
        range: IntRange::new_unchecked(pmin, pmax),
        face1_idx: 0,
        face2_idx: 1,
        pcurve1,
        pcurve2,
        tolerance: tol_f1.max(tol_f2),
        tangential_tolerance: tangential,
    };
    (false, vec![curve])
}

/// `|cylinder.Radius - torus.MinorRadius| < Confusion`
/// (`ApproxParameters` / `Tolerances`, `cxx:2766-2776` and `:2809-2819`).
fn cylinder_torus_radii_close(s1: &dyn Surface, s2: &dyn Surface) -> bool {
    let (cyl, tor) = if let (Some(c), Some(t)) = (s1.gp_cylinder(), s2.gp_torus()) {
        (c, t)
    } else if let (Some(c), Some(t)) = (s2.gp_cylinder(), s1.gp_torus()) {
        (c, t)
    } else {
        return false;
    };
    (cyl.radius - tor.minor_radius).abs() < CONFUSION
}

/// `ApproxParameters` (`IntTools_FaceFace.cxx:2736`).
pub fn approx_parameters(s1: &dyn Surface, s2: &dyn Surface) -> (i32, i32, i32) {
    let mut i_nb_iter = 0;
    let i_deg_min = 4;
    let mut i_deg_max = 8;
    if cylinder_torus_radii_close(s1, s2) {
        i_deg_max = 6;
    }
    if s1.gp_cylinder().is_some() && s2.gp_cylinder().is_some() {
        i_nb_iter = 1;
    }
    (i_deg_min, i_deg_max, i_nb_iter)
}

/// `Tolerances` (`IntTools_FaceFace.cxx:2787`).
pub fn tolerances(s1: &dyn Surface, s2: &dyn Surface, tol_tang: &mut f64) {
    if cylinder_torus_radii_close(s1, s2) {
        *tol_tang *= 0.1;
    }
}

/// Golden-section max of curve-to-surface distance on `[first, last]`
/// (`IntTools_FaceFace.cxx:2937-2987`). The last sample is the midpoint of
/// the bracket `aA`/`aB`; `x1 + x2` equals that midpoint.
fn find_max_distance_interval(
    c: &dyn Curve,
    first: f64,
    last: f64,
    ctx: &crate::int_tools_full::IntToolsContext,
    face: &Face,
    eps: f64,
) -> f64 {
    let cf = 0.61803398874989484820458683436564_f64;
    let mut a = first;
    let mut b = last;
    let mut x1 = b - cf * (b - a);
    let mut f1 = max_distance(c, x1, ctx, face);
    let mut x2 = a + cf * (b - a);
    let mut f2 = max_distance(c, x2, ctx, face);
    while (x1 - x2).abs() > eps {
        if f1 > f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - cf * (b - a);
            f1 = max_distance(c, x1, ctx, face);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + cf * (b - a);
            f2 = max_distance(c, x2, ctx, face);
        }
    }
    let mut f = max_distance(c, 0.5 * (a + b), ctx, face);
    if f1 > f {
        f = f1;
    }
    if f2 > f {
        f = f2;
    }
    f
}

/// `MaxDistance` (`IntTools_FaceFace.cxx:2992-3003`).
///
/// `myContext->ProjPS(aF).Perform` (`cxx:2996-3001`): no hit yields 0; a hit
/// yields `LowerDistance`.
fn max_distance(
    c: &dyn Curve,
    t: f64,
    ctx: &crate::int_tools_full::IntToolsContext,
    face: &Face,
) -> f64 {
    let p_val = c.d0(t);
    // `cxx:2996-3001`: `ProjPS.Perform` — no hit => 0; else `LowerDistance`.
    match ctx.proj_ps_perform(face, &p_val) {
        Some((_, _, dist)) => dist,
        None => 0.0,
    }
}

/// `FindMaxDistance` over a face (`IntTools_FaceFace.cxx:2899`).
pub fn find_max_distance_face(
    curve: &dyn Curve,
    first: f64,
    last: f64,
    face: &Face,
    ctx: &crate::int_tools_full::IntToolsContext,
) -> f64 {
    // The section curve is in the same frame as `face_surface_world`.
    // `ProjPS` restricts the search to the face UV box (`cxx:253-259`).
    // Non-finite ends (unbounded GLine kept a priori) make `aDt` non-finite
    // and the golden-section loop in `cxx:2915-2930` never exits; refuse.
    if !first.is_finite() || !last.is_finite() || last <= first {
        return 0.0;
    }
    let nb_s = 11.0;
    let dt = (last - first) / nb_s;
    let mut d_max = 0.0;
    let an_eps = 1.0e-4 * dt;
    let mut t2 = first;
    loop {
        let t1 = t2;
        t2 += dt;
        if t2 > last {
            break;
        }
        let d = find_max_distance_interval(curve, t1, t2, ctx, face, an_eps);
        if d > d_max {
            d_max = d;
        }
    }
    d_max
}

/// `CheckPCurve` (`IntTools_FaceFace.cxx:3010`).
///
/// `theCtx->UVBounds(aFace)` (`cxx:3018`) — face UV window from
/// `IntTools_Context::SurfaceAdaptor`, not a standalone `face_uv_bounds`.
pub fn face_pcurve_check(pc: &dyn Curve2d, face: &Face, ctx: &IntToolsContext) -> bool {
    const N_POINTS: i32 = 23;
    let (mut umin, mut umax, mut vmin, mut vmax) = ctx.uv_bounds(face);
    let tol_u = ((umax - umin) * 0.01).max(CONFUSION);
    let tol_v = ((vmax - vmin) * 0.01).max(CONFUSION);
    let fp = pc.first_parameter();
    let lp = pc.last_parameter();
    if let Some(surf) = BRepTool::face_surface(face) {
        // `cxx:3027-3030`: one rectangular trim is replaced by its basis
        // before `IsUPeriodic` / `IsVPeriodic`.
        let basis = match surf.rectangular_trimmed_basis() {
            Some(b) => b,
            None => surf,
        };
        let pnt = pc.d0(0.5 * (fp + lp));
        let (u, v) = (pnt.x(), pnt.y());
        if basis.is_u_periodic() {
            let per = crate::int_tools_wline::u_period(basis.as_ref()).unwrap_or(0.0);
            if per > 0.0 {
                let mut nshift = ((u - umin) / per) as i32;
                if u < umin + per * nshift as f64 {
                    nshift -= 1;
                }
                umin += per * nshift as f64;
                umax += per * nshift as f64;
            }
        }
        if basis.is_v_periodic() {
            let per = crate::int_tools_wline::v_period(basis.as_ref()).unwrap_or(0.0);
            if per > 0.0 {
                let mut nshift = ((v - vmin) / per) as i32;
                if v < vmin + per * nshift as f64 {
                    nshift -= 1;
                }
                vmin += per * nshift as f64;
                vmax += per * nshift as f64;
            }
        }
    }
    // `IntTools_FaceFace::CheckPCurve` (`cxx:3074-3097`): sample per
    // `GeomAbs_CN` span, not a single uniform parameter step.
    const CN: u8 = 6;
    let mut ti = pc.parameter_intervals(CN);
    if ti.len() < 2 {
        ti = vec![fp, lp];
    }
    let mut a_t = fp;
    for j in 0..ti.len() - 1 {
        let d_t = (ti[j + 1] - ti[j]) / N_POINTS as f64;
        for _i in 1..N_POINTS {
            a_t += d_t;
            let p2d = pc.d0(a_t);
            let (u, v) = (p2d.x(), p2d.y());
            if umin - u > tol_u || u - umax > tol_u || vmin - v > tol_v || v - vmax > tol_v {
                return false;
            }
        }
    }
    true
}

/// Outcome of one walking-line `MakeCurve` attempt (`reapprox` branch in
/// `IntTools_FaceFace.cxx:1735-1740`).
pub(crate) enum WalkingMakeCurveResult {
    Done(Vec<FaceFaceCurve>),
    NeedReapprox,
}

/// `cxx:1595-1624`: walking spline when the plane-side pcurves leave the face.
fn plane_raw_if_inside(
    ff: &FaceFace,
    wl: &WLine,
    ifprm: i32,
    ilprm: i32,
    fa: &Face,
    fb: &Face,
    approx1: bool,
    approx2: bool,
    tol_c: f64,
) -> Option<FaceFaceCurve> {
    let mut raw = wline_to_curve(ff, wl, ifprm, ilprm, fa, fb)?;
    // `cxx:1618`: `IntTools_Curve aIC(aBSp, H1, H2, aTolC)`.
    raw.tolerance = tol_c;
    let mut ok = true;
    let owned_ctx;
    let ctx = match ff.context.as_ref() {
        Some(c) => c,
        None => {
            owned_ctx = IntToolsContext::new();
            &owned_ctx
        }
    };
    if approx1 {
        ok = raw
            .pcurve1
            .as_ref()
            .is_some_and(|p| face_pcurve_check(p.as_ref(), fa, ctx));
    }
    if approx2 {
        ok = ok
            && raw
                .pcurve2
                .as_ref()
                .is_some_and(|p| face_pcurve_check(p.as_ref(), fb, ctx));
    }
    if ok {
        Some(raw)
    } else {
        None
    }
}

fn wline_to_curve(
    ff: &FaceFace,
    wl: &WLine,
    ifprm: i32,
    ilprm: i32,
    _fa: &Face,
    _fb: &Face,
) -> Option<FaceFaceCurve> {
    let curve = make_bspline(wl, ifprm, ilprm)?;
    let pcurve1 = if ff.approx1 {
        make_bspline2d(wl, ifprm, ilprm, true)
    } else {
        None
    };
    let pcurve2 = if ff.approx2 {
        make_bspline2d(wl, ifprm, ilprm, false)
    } else {
        None
    };
    let range = curve_range(curve.as_ref());
    Some(FaceFaceCurve {
        kind: CurveKind::BSpline,
        curve,
        range,
        face1_idx: 0,
        face2_idx: 1,
        pcurve1,
        pcurve2,
        tolerance: 0.0,
        tangential_tolerance: 0.0,
    })
}

fn line_constructor_parts(lc: &LineConstructor) -> Vec<(i32, i32)> {
    let mut out = Vec::new();
    for i in 1..=lc.nb_parts() {
        if let Some((fprm, lprm)) = lc.part(i) {
            out.push((fprm as i32, lprm as i32));
        }
    }
    out
}

const TOL_CHECK: f64 = 1.0e-7;
const TOL_ANG_CHECK: f64 = 1.0e-6;

fn fix_tangent_3d(mut bs: GeomBSplineCurve) -> GeomBSplineCurve {
    // `IntTools_FaceFace.cxx:1650-1651`: GeomLib_CheckBSplineCurve.FixTangent(true, true).
    let mut chk = CheckBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    bs
}

fn fix_tangent_2d(mut bs: Geom2dBSplineCurve) -> Geom2dBSplineCurve {
    // `IntTools_FaceFace.cxx:1669-1670`.
    let mut chk = Check2dBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    bs
}

fn bspline3d_from_mbspc_poles(mbspc: &crate::geom_int::MultiBSpCurve) -> Option<GeomBSplineCurve> {
    if mbspc.poles3d.len() < 2 {
        return None;
    }
    let degree = mbspc.degree.max(1) as usize;
    if !mbspc.knots.is_empty() && !mbspc.mults.is_empty() {
        GeomBSplineCurve::from_poles_knots_mults(
            mbspc.poles3d.clone(),
            mbspc.knots.clone(),
            mbspc.mults.clone(),
            degree,
        )
        .ok()
    } else if let Some(c) = mbspc.curve3d.as_ref().and_then(|c| c.as_bspline_curve()) {
        Some(c.clone())
    } else {
        None
    }
}

fn bspline2d_from_mbspc_poles(
    pts: &[GpPnt2d],
    mbspc: &crate::geom_int::MultiBSpCurve,
) -> Option<Geom2dBSplineCurve> {
    if pts.len() < 2 {
        return None;
    }
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let degree = mbspc.degree.max(1) as usize;
    if !mbspc.knots.is_empty() && !mbspc.mults.is_empty() {
        let flat = occt_core::bspl::banded_interp::knot_sequence(
            &mbspc.knots,
            &mbspc.mults,
            degree as i32,
        );
        Geom2dBSplineCurve::new(xs, ys, flat, degree).ok()
    } else {
        None
    }
}

/// Build approx curves with `FixTangent` (`IntTools_FaceFace.cxx:1642-1724`).
fn curve_from_approx(mbspc: &crate::geom_int::MultiBSpCurve) -> Option<FaceFaceCurve> {
    let curve: Arc<dyn Curve> = if let Some(bs) = bspline3d_from_mbspc_poles(mbspc) {
        Arc::new(fix_tangent_3d(bs))
    } else {
        mbspc.curve3d.clone()?
    };
    let pcurve1 = if !mbspc.poles2d_s1.is_empty() {
        bspline2d_from_mbspc_poles(&mbspc.poles2d_s1, mbspc)
            .map(|c| Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>)
    } else {
        mbspc.curve2d_s1.clone()
    };
    let pcurve2 = if !mbspc.poles2d_s2.is_empty() {
        bspline2d_from_mbspc_poles(&mbspc.poles2d_s2, mbspc)
            .map(|c| Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>)
    } else {
        mbspc.curve2d_s2.clone()
    };
    let range = curve_range(curve.as_ref());
    Some(FaceFaceCurve {
        kind: CurveKind::BSpline,
        curve,
        range,
        face1_idx: 0,
        face2_idx: 1,
        pcurve1,
        pcurve2,
        tolerance: 0.0,
        tangential_tolerance: 0.0,
    })
}

/// `Parameters` (`IntTools_FaceFace.cxx:1850-1906`) accepts only plane,
/// cylinder, cone, sphere and torus. Any other type throws
/// `Standard_ConstructionError` before a projected UV is classified.
fn face_face_quadric(s: &dyn Surface) -> bool {
    s.gp_pln().is_some()
        || s.gp_cylinder().is_some()
        || s.gp_cone().is_some()
        || s.gp_sphere().is_some()
        || s.gp_torus().is_some()
}
