use super::prelude::*;
use super::*;

/// Newton on F = 0 from a seed, clamped to the parameter box. Returns the
/// converged stationary point, or `None` if the iterate diverged.
pub(super) fn solve_point_surface(
    s: &dyn Surface,
    p: &GpPnt,
    u0: f64,
    v0: f64,
    ua: f64,
    ub: f64,
    va: f64,
    vb: f64,
) -> Option<(f64, f64)> {
    let cl = |x: f64, a: f64, b: f64| x.clamp(a.min(b), a.max(b));
    let (mut u, mut v) = (cl(u0, ua, ub), cl(v0, va, vb));
    let hu = ((ub - ua).abs() * 1e-6).max(1e-9);
    let hv = ((vb - va).abs() * 1e-6).max(1e-9);
    let base = ps_f(s, p, u, v).iter().map(|x| x.abs()).sum::<f64>();
    let mut converged = false;
    for _ in 0..40 {
        let f = ps_f(s, p, u, v);
        let j = ps_jac(s, p, u, v, hu, hv);
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.abs() < 1e-300 {
            break;
        }
        let du = (-f[0] * j[1][1] + f[1] * j[0][1]) / det;
        let dv = (-j[0][0] * f[1] + j[1][0] * f[0]) / det;
        let (un, vn) = (cl(u + du, ua, ub), cl(v + dv, va, vb));
        if (un - u).abs() < 1e-10 * (1.0 + u.abs())
            && (vn - v).abs() < 1e-10 * (1.0 + v.abs())
        {
            u = un;
            v = vn;
            converged = true;
            break;
        }
        if (un - u).abs() + (vn - v).abs() > 1e6 * (1.0 + u.abs() + v.abs()) {
            return None; // diverged
        }
        u = un;
        v = vn;
    }
    // A converged step locates a stationary point of the (finite-difference)
    // system even when the residual cannot reach machine zero at a boundary
    // (one-sided derivatives); accept it. Otherwise require a genuine root.
    if converged {
        return Some((u, v));
    }
    let resid = ps_f(s, p, u, v).iter().map(|x| x.abs()).sum::<f64>();
    if resid < base * 1e-2 + 1e-6 {
        Some((u, v))
    } else {
        None
    }
}

/// All local extrema of |S(u,v)-P| via grid seeding + Newton, deduplicated and
/// sorted by distance.
///
/// **UNPORTED substitute (audit A15)** - the old grid+Newton substitute for the
/// general `Extrema_ExtPS` path. Nothing in the library reaches it any more
/// (T-67): the `Extrema_ExtPS` dispatch runs the faithful
/// `Extrema_GenExtPS` ([`super::gen_ext_ps::ExtremaGenExtPs`]), and
/// `point_surface_extrema_box` now reports "no solution" on an empty window
/// instead of falling back here (OCCT lets its caller `ValueOfUV` take the
/// `UVFromIso` branch, `ShapeAnalysis_Surface.cxx:1449-1459`). Kept only because
/// the `newton_path_bspline_paraboloid_min` regression test calls it; delete
/// together with that test.
#[allow(dead_code)]
pub(crate) fn point_surface_newton_all(s: &dyn Surface, p: &GpPnt) -> Vec<ExtremaPair> {
    let (u0, u1) = surf_bound_u(s);
    let (v0, v1) = surf_bound_v(s);
    point_surface_newton_all_box(s, p, u0, u1, v0, v1)
}

/// [`point_surface_newton_all`] over an explicit parameter window. This is the
/// `Extrema_ExtPS` search of `ShapeAnalysis_Surface::ValueOfUV`
/// (`ShapeAnalysis_Surface.cxx:1350-1352`), which initialises the extrema over
/// the face bounds EXPANDED by the resolution, so the closest point is allowed
/// to leave `[uf, ul] x [vf, vl]`.
pub(crate) fn point_surface_newton_all_box(
    s: &dyn Surface,
    p: &GpPnt,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
) -> Vec<ExtremaPair> {
    let (nu, nv) = (24, 24);
    let mut d2 = vec![vec![0.0; nv + 1]; nu + 1];
    for i in 0..=nu {
        for j in 0..=nv {
            let u = u0 + (u1 - u0) * i as f64 / nu as f64;
            let v = v0 + (v1 - v0) * j as f64 / nv as f64;
            let d = s.d0(u, v).square_distance(p);
            d2[i][j] = if d.is_finite() { d } else { f64::INFINITY };
        }
    }
    let mut seeds: Vec<(f64, f64)> = Vec::new();
    // Local extrema of the sampled squared distance (both minima and maxima of
    // the distance are stationary points of F = 0).
    for i in 1..nu {
        for j in 1..nv {
            let d = d2[i][j];
            let (du_m, du_p, dv_m, dv_p) = (d2[i - 1][j], d2[i + 1][j], d2[i][j - 1], d2[i][j + 1]);
            if d <= du_m && d <= du_p && d <= dv_m && d <= dv_p {
                seeds.push((u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64));
            } else if d >= du_m && d >= du_p && d >= dv_m && d >= dv_p {
                seeds.push((u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64));
            }
        }
    }
    // Global grid min/max + corners (boundary extrema for trimmed surfaces).
    let (mut gmin, mut gmax) = ((0usize, 0usize), (0usize, 0usize));
    for i in 0..=nu {
        for j in 0..=nv {
            if d2[i][j] < d2[gmin.0][gmin.1] {
                gmin = (i, j);
            }
            if d2[i][j] > d2[gmax.0][gmax.1] {
                gmax = (i, j);
            }
        }
    }
    seeds.push((u0 + (u1 - u0) * gmin.0 as f64 / nu as f64, v0 + (v1 - v0) * gmin.1 as f64 / nv as f64));
    seeds.push((u0 + (u1 - u0) * gmax.0 as f64 / nu as f64, v0 + (v1 - v0) * gmax.1 as f64 / nv as f64));
    seeds.push((u0, v0));
    seeds.push((u0, v1));
    seeds.push((u1, v0));
    seeds.push((u1, v1));

    let mut out: Vec<ExtremaPair> = Vec::new();
    for (u, v) in seeds {
        if let Some((uu, vv)) = solve_point_surface(s, p, u, v, u0, u1, v0, v1) {
            let q = s.d0(uu, vv);
            if !q.x().is_finite() {
                continue;
            }
            if !out.iter().any(|e: &ExtremaPair| e.p2.distance(&q) < 1e-6) {
                out.push(ps_pair(p, uu, vv, q));
            }
        }
    }
    out.sort_by(|a, b| a.distance.partial_cmp(&b.distance).unwrap_or(Ordering::Equal));
    out
}

// ---------------------------------------------------------------------------
// General Newton path (curve-surface, port of `Extrema_GenExtCS` +
// `Extrema_FuncExtCS`, numeric 3×3 Jacobian).
// ---------------------------------------------------------------------------

/// F(t, u, v) = ((C-S)·C′, (C-S)·Su, (C-S)·Sv).
pub(super) fn cs_f(c: &dyn Curve, s: &dyn Surface, t: f64, u: f64, v: f64) -> Option<[f64; 3]> {
    let (pc, dc) = c.d1(t);
    let (ps, su, sv) = s.d1(u, v);
    if !(pc.x().is_finite() && ps.x().is_finite()) {
        return None;
    }
    let w = GpVec::from_pnts(&ps, &pc);
    Some([w.dot(&dc), w.dot(&su), w.dot(&sv)])
}

/// Newton on F = 0 (3×3) from a seed, clamped to the parameter box.
pub(super) fn solve_curve_surface(
    c: &dyn Curve,
    s: &dyn Surface,
    t0: f64,
    u0: f64,
    v0: f64,
    ta: f64,
    tb: f64,
    ua: f64,
    ub: f64,
    va: f64,
    vb: f64,
) -> Option<(f64, f64, f64)> {
    let cl = |x: f64, a: f64, b: f64| x.clamp(a.min(b), a.max(b));
    let mut x = [cl(t0, ta, tb), cl(u0, ua, ub), cl(v0, va, vb)];
    let hs = [
        ((tb - ta).abs() * 1e-6).max(1e-9),
        ((ub - ua).abs() * 1e-6).max(1e-9),
        ((vb - va).abs() * 1e-6).max(1e-9),
    ];
    let base = cs_f(c, s, x[0], x[1], x[2])?.iter().map(|x| x.abs()).sum::<f64>();
    let mut converged = false;
    for _ in 0..40 {
        let f = cs_f(c, s, x[0], x[1], x[2])?;
        let mut j = [[0.0; 3]; 3];
        for k in 0..3 {
            let h = hs[k];
            let mut xp = x;
            xp[k] += h;
            let mut xm = x;
            xm[k] -= h;
            let fp = cs_f(c, s, xp[0], xp[1], xp[2])?;
            let fm = cs_f(c, s, xm[0], xm[1], xm[2])?;
            for r in 0..3 {
                j[r][k] = (fp[r] - fm[r]) / (2.0 * h);
            }
        }
        let d = match solve3(&j, &f) {
            Some(d) => d,
            None => break,
        };
        let xn = [
            cl(x[0] - d[0], ta, tb),
            cl(x[1] - d[1], ua, ub),
            cl(x[2] - d[2], va, vb),
        ];
        if (xn[0] - x[0]).abs() < 1e-10 * (1.0 + x[0].abs())
            && (xn[1] - x[1]).abs() < 1e-10 * (1.0 + x[1].abs())
            && (xn[2] - x[2]).abs() < 1e-10 * (1.0 + x[2].abs())
        {
            x = xn;
            converged = true;
            break;
        }
        if (xn[0] - x[0]).abs() + (xn[1] - x[1]).abs() + (xn[2] - x[2]).abs()
            > 1e6 * (1.0 + x[0].abs() + x[1].abs() + x[2].abs())
        {
            return None;
        }
        x = xn;
    }
    if converged {
        return Some((x[0], x[1], x[2]));
    }
    let resid = cs_f(c, s, x[0], x[1], x[2])?.iter().map(|x| x.abs()).sum::<f64>();
    if resid < base * 1e-2 + 1e-6 {
        Some((x[0], x[1], x[2]))
    } else {
        None
    }
}

/// All local extrema of the curve-surface distance via grid seeding + Newton.
pub(crate) fn curve_surface_newton_all(c: &dyn Curve, s: &dyn Surface) -> Vec<ExtremaPair> {
    let (t0, t1) = curve_bound(c);
    let (u0, u1) = surf_bound_u(s);
    let (v0, v1) = surf_bound_v(s);
    let (nt, nu, nv) = (15, 11, 11);
    let mut d2 = vec![vec![vec![0.0; nv + 1]; nu + 1]; nt + 1];
    for i in 0..=nt {
        for j in 0..=nu {
            for k in 0..=nv {
                let t = t0 + (t1 - t0) * i as f64 / nt as f64;
                let u = u0 + (u1 - u0) * j as f64 / nu as f64;
                let v = v0 + (v1 - v0) * k as f64 / nv as f64;
                let d = c.d0(t).square_distance(&s.d0(u, v));
                d2[i][j][k] = if d.is_finite() { d } else { f64::INFINITY };
            }
        }
    }
    let at = |i: usize, j: usize, k: usize| (t0 + (t1 - t0) * i as f64 / nt as f64, u0 + (u1 - u0) * j as f64 / nu as f64, v0 + (v1 - v0) * k as f64 / nv as f64);
    let mut seeds: Vec<(f64, f64, f64)> = Vec::new();
    for i in 1..nt {
        for j in 1..nu {
            for k in 1..nv {
                let d = d2[i][j][k];
                let lo = d2[i - 1][j][k] >= d
                    && d2[i + 1][j][k] >= d
                    && d2[i][j - 1][k] >= d
                    && d2[i][j + 1][k] >= d
                    && d2[i][j][k - 1] >= d
                    && d2[i][j][k + 1] >= d;
                let hi = d2[i - 1][j][k] <= d
                    && d2[i + 1][j][k] <= d
                    && d2[i][j - 1][k] <= d
                    && d2[i][j + 1][k] <= d
                    && d2[i][j][k - 1] <= d
                    && d2[i][j][k + 1] <= d;
                if lo || hi {
                    seeds.push(at(i, j, k));
                }
            }
        }
    }
    let (mut gmin, mut gmax) = ((0usize, 0usize, 0usize), (0usize, 0usize, 0usize));
    for i in 0..=nt {
        for j in 0..=nu {
            for k in 0..=nv {
                if d2[i][j][k] < d2[gmin.0][gmin.1][gmin.2] {
                    gmin = (i, j, k);
                }
                if d2[i][j][k] > d2[gmax.0][gmax.1][gmax.2] {
                    gmax = (i, j, k);
                }
            }
        }
    }
    seeds.push(at(gmin.0, gmin.1, gmin.2));
    seeds.push(at(gmax.0, gmax.1, gmax.2));

    let mut out: Vec<ExtremaPair> = Vec::new();
    for (t, u, v) in seeds {
        if let Some((tt, uu, vv)) =
            solve_curve_surface(c, s, t, u, v, t0, t1, u0, u1, v0, v1)
        {
            let pc = c.d0(tt);
            let ps = s.d0(uu, vv);
            if !pc.x().is_finite() || !ps.x().is_finite() {
                continue;
            }
            if !out
                .iter()
                .any(|e: &ExtremaPair| e.p1.distance(&pc) < 1e-6 && e.p2.distance(&ps) < 1e-6)
            {
                out.push(cs_pair(pc, tt, ps, uu, vv, pc.distance(&ps)));
            }
        }
    }
    out.sort_by(|a, b| a.distance.partial_cmp(&b.distance).unwrap_or(Ordering::Equal));
    out
}

// ---------------------------------------------------------------------------
// Public dispatch.
// ---------------------------------------------------------------------------

/// All extrema of the point-surface distance, sorted by distance.
///
/// This is `Extrema_ExtPS` over the surface's natural parameter range
/// (`Extrema_ExtPS(P, S, TolU, TolV)`, `Extrema_ExtPS.cxx:158-177`): the type
/// dispatch, the periodic normalization and the window test all live in
/// [`ExtPs`] (`point_surface_extrema.rs`). `TolU`/`TolV` are the `Precision::PConfusion()` that
/// `ShapeAnalysis_Surface::ValueOfUV` passes (`ShapeAnalysis_Surface.cxx:1349`).
/// Sorting is a port convenience — `Extrema_ExtPS::Point` keeps engine order.
pub fn point_surface_extrema_all(s: &dyn Surface, p: &GpPnt) -> Vec<ExtremaPair> {
    let (u0, u1) = s.u_range();
    let (v0, v1) = s.v_range();
    let ex = ExtPs::with_window(p, s, u0, u1, v0, v1, PCONFUSION, PCONFUSION);
    let mut out = ext_ps_solutions(&ex, p);
    out.sort_by(|a, b| a.distance.partial_cmp(&b.distance).unwrap_or(Ordering::Equal));
    out
}

/// The solutions of an [`ExtPs`] run as `ExtremaPair`s, in engine order.
pub(super) fn ext_ps_solutions(ex: &ExtPs<'_>, p: &GpPnt) -> Vec<ExtremaPair> {
    (1..=ex.nb_ext())
        .map(|i| {
            let (u, v, q) = ex.point(i);
            ps_pair(p, u, v, q)
        })
        .collect()
}

/// Minimum distance from `p` to `s` (with the closest point and parameters).
///
/// `None` is `Extrema_ExtPS::IsDone() == false` (`Extrema_ExtPS.cxx:307-371`:
/// the sub-extrema did not converge) **and** `NbExt() == 0`. OCCT callers test
/// exactly that (`IntTools_BeanFaceIntersector.cxx:956`), so the failure is
/// propagated instead of being filled in with a fabricated pair.
pub fn point_surface_extrema(s: &dyn Surface, p: &GpPnt) -> Option<ExtremaPair> {
    point_surface_extrema_all(s, p).into_iter().next()
}

/// Minimum distance from `p` to `s` (with the closest point and parameters)
/// searched over an explicit parameter window: `Extrema_ExtPS` after
/// `Initialize(SurfAdapt, uf - du, ul + du, vf - dv, vl + dv, Tol, Tol)`
/// (`ShapeAnalysis_Surface.cxx:1352`). Non-finite or inverted windows fall back
/// to the natural-bounds entry point.
///
/// The window search itself is [`ExtPs`] (`point_surface_extrema.rs`): elementary surfaces are
/// solved analytically and then filtered by the window (`TreatSolution`), the
/// rest go through the general arm. When the window yields no solution the
/// faithful answer is **no solution**: OCCT's `ValueOfUV` then runs`UVFromIso`
/// over the face boundary (`ShapeAnalysis_Surface.cxx:1449-1459`), which the
/// caller [`crate::pcurve_full`] implements. The returned pair then carries
/// `v2 == None` (and a non-finite `u2`), which is what the caller filters on.
/// The former Newton-substitute / natural-bounds fallbacks here were port
/// additions with no OCCT counterpart and were removed (audit A15 / T-67).
pub fn point_surface_extrema_box(
    s: &dyn Surface,
    p: &GpPnt,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
) -> ExtremaPair {
    let mut engine = None;
    point_surface_extrema_box_reuse(s, p, u0, u1, v0, v1, &mut engine, &mut None)
}

/// [`point_surface_extrema_box`] with the `Extrema_ExtPS` instance carried by
/// the caller, the way `ShapeAnalysis_Surface` carries `myExtPS`: the caller
/// holds one instance for a whole surface and only re-initializes when the
/// window changes, so `Extrema_GenExtPS::BuildGrid`'s `myInit` grid
/// (`Extrema_GenExtPS.cxx:531-536`) is built once instead of per projected
/// sample. The grid is a pure function of the surface, the window and the
/// sample counts, so a reuse returns bit-identical results; a different
/// window re-initializes and rebuilds.
pub fn point_surface_extrema_box_reuse<'a>(
    s: &'a dyn Surface,
    p: &GpPnt,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    engine: &mut Option<ExtPs<'a>>,
    grid: &mut Option<ExtPsGridSnapshot>,
) -> ExtremaPair {
    let ok = |a: f64, b: f64| a.is_finite() && b.is_finite() && b > a;
    if !ok(u0, u1) || !ok(v0, v1) {
        return point_surface_extrema(s, p).unwrap_or_else(|| no_solution_pair(p));
    }
    let mut ex = engine.take().unwrap_or_else(ExtPs::new);
    // `myExtPS.SetFlag(Extrema_ExtFlag_MIN)` then
    // `myExtPS.Initialize(SurfAdapt, ...)` under `if (!myExtOK)`
    // (`ShapeAnalysis_Surface.cxx:1350-1358`).
    ex.set_flag(ExtremaExtFlag::Min);
    if !ex.matches_initialization(s, u0, u1, v0, v1, PCONFUSION, PCONFUSION) {
        ex.initialize(s, u0, u1, v0, v1, PCONFUSION, PCONFUSION);
    }
    // `myInit` survives the `Initialize` above only when the window did not
    // change; when the caller carried the grid of an earlier `Perform` on this
    // surface (`ShapeAnalysis_Surface::myExtPS`, `cxx:1327-1358`) it is
    // reinstalled instead of rebuilt. Both are the same pure function of the
    // surface, the window and the sample counts.
    if !ex.grid_initialized() {
        if let Some(snap) = grid.as_mut() {
            ex.install_grid_snapshot(snap);
        }
    }
    ex.perform(p);
    // `ShapeAnalysis_Surface.cxx:1359-1371`: the winner is the first entry of
    // `myExtPS` whose **squared** distance is strictly smaller than the running
    // minimum (`dist2Min = SquareDistance(1)` then `if (dist2Min > dist2)`), so
    // a tie keeps the earlier solution in engine order. Comparing the square
    // root instead (the `ExtremaPair::distance` the callers use) would merge
    // two distinct squared distances that round to the same root and silently
    // change the tie-break, so the comparison stays on `SquareDistance`.
    let nb = ex.nb_ext();
    let mut best: Option<ExtremaPair> = None;
    let mut best_d2 = f64::INFINITY;
    let dbg = std::env::var("ZZ_VOU").is_ok();
    for n in 1..=nb {
        let d2 = ex.square_distance(n);
        if dbg {
            let (u, v, q) = ex.point(n);
            eprintln!(
                "ZZ_EXTPS n={n}/{nb} uv=({u:.17e},{v:.17e}) d2={d2:.17e} q=({:.17},{:.17},{:.17})",
                q.x(),
                q.y(),
                q.z()
            );
        }
        if best.is_none() || best_d2 > d2 {
            best_d2 = d2;
            let (u, v, q) = ex.point(n);
            best = Some(ps_pair(p, u, v, q));
        }
    }
    if let Some(e) = best {
        *engine = Some(ex);
        return e;
    }
    // OCCT (A15 / T-67 remainder): `Extrema_ExtPS::Perform` over the expanded
    // window can return no solution, and `ShapeAnalysis_Surface::ValueOfUV`
    // then takes its own `UVFromIso` branch (`ShapeAnalysis_Surface.cxx:1449-1459,
    // implemented by the caller `pcurve_full::surface_projector::value_of_uv`).
    // The port used to run its own Newton substitute
    // (`point_surface_newton_all_box`) plus a natural-bounds fallback here; both
    // are port additions with no OCCT counterpart, so the faithful answer is
    // "no solution" (`v2 == None`, which is what the caller filters on).
    *engine = Some(ex);
    no_solution_pair(p)
}

/// The "no solution" marker pair: `Extrema_ExtPS`/`Extrema_ExtCS` reported no
/// extremum (`!IsDone()` or `NbExt() == 0`). It carries a non-finite distance
/// and `v2 == None`, which is what the windowed caller
/// (`pcurve_full::surface_projector::value_of_uv`) filters on.
pub(super) fn no_solution_pair(p: &GpPnt) -> ExtremaPair {
    ExtremaPair {
        p1: *p,
        p2: *p,
        distance: f64::INFINITY,
        u1: f64::NAN,
        v1: None,
        u2: f64::NAN,
        v2: None,
    }
}

/// All local extrema of the curve-surface distance, deduplicated and sorted.
/// Lines against planes/spheres are solved analytically by the matching
/// `Extrema_ExtPElS`-style arm (`Extrema_ExtElCS`'s elementary switch, taken
/// from the `GetType()`-equivalent trait queries); all other pairs go through
/// the general path.
pub fn curve_surface_extrema_all(c: &dyn Curve, s: &dyn Surface) -> Vec<ExtremaPair> {
    if let Some(l) = reconstruct_line(c) {
        if let Some(sp) = s.gp_sphere() {
            return line_sphere_extrema(&l, &sp);
        }
        if let Some(pl) = s.gp_pln() {
            return line_plane_extrema(&l, &pl);
        }
    }
    curve_surface_newton_all(c, s)
}

/// Minimum distance between curve `c` and surface `s`.
///
/// `None` is `Extrema_ExtCS::IsDone() == false` or `NbExt() == 0`
/// (`Extrema_ExtCS.cxx:122,532`). OCCT callers test exactly that
/// (`IntTools_BeanFaceIntersector.cxx:956`), so the failure is propagated
/// instead of being filled in with a fabricated pair.
pub fn curve_surface_extrema(c: &dyn Curve, s: &dyn Surface) -> Option<ExtremaPair> {
    curve_surface_extrema_all(c, s).into_iter().next()
}
