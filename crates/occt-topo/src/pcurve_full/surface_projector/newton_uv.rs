//! `ShapeAnalysis_Surface::ValueOfUV` (`ShapeAnalysis_Surface.cxx:1245-1515`) with the `SurfaceNewton` polish (`cxx:1065-1156`) and `NextValueOfUV`.

use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

// Diagnostic only (`DOGS_NEWTON_TIME`): how `NextValueOfUV` answers each sample,
// so the sampled-approximation cost can be attributed to the Newton arm, the C0
// knot arm or the global extrema arm instead of guessed. Inert when unset.
mod nv_time {
    use super::{AtomicU64, Ordering};

    pub(super) static N: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_NEWTON: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_NEWTON_ISO: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_KNOT: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_GENERAL: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_GATE_FALSE: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_NEWTON_FAIL: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_NEWTON: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_KNOT: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_GENERAL: AtomicU64 = AtomicU64::new(0);

    /// `SurfaceNewton` `break` reasons (`ShapeAnalysis_Surface.cxx:1091-1143`),
    /// in the order the loop checks them. Only the reason of the iteration that
    /// actually left the loop is counted.
    pub(super) static F_NRM: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_DESC: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_OUT_U: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_OUT_V: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_DIVERGE: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_TANGENT: AtomicU64 = AtomicU64::new(0);
    pub(super) static F_MAXIT: AtomicU64 = AtomicU64::new(0);
    /// Iteration index at which the failing call left the loop (bucket `it`).
    pub(super) static F_IT: [AtomicU64; 25] = [
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0),
        AtomicU64::new(0),
    ];
    /// How far the incoming seed `p2dPrev` sat from the window it is allowed
    /// to leave (`[uf - du, ul + du] x [vf - dv, vl + dv]`): the seed is already
    /// outside when the first step can only leave it. Counted on every entry.
    pub(super) static SEED_OUT_U: AtomicU64 = AtomicU64::new(0);
    pub(super) static SEED_OUT_V: AtomicU64 = AtomicU64::new(0);
    /// `SurfaceNewton` entries split by whether the surface has a spline behind
    /// it, so the failure reasons above can be attributed to a surface family.
    pub(super) static E_SPLINE: AtomicU64 = AtomicU64::new(0);
    pub(super) static E_NONSPLINE: AtomicU64 = AtomicU64::new(0);
    /// The failing seeds themselves, binned by where the incoming `p2dPrev`
    /// sat relative to the surface window. Only the `next_value_of_uv_reuse`
    /// call site contributes (the `value_of_uv` polish arm is not a sample
    /// walk), so the totals match `newton_fail`.
    pub(super) static FAILS: std::sync::Mutex<Vec<(u8, u8, f64, f64, f64, f64)>> =
        std::sync::Mutex::new(Vec::new());

    pub(super) fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("DOGS_NEWTON_TIME").is_some())
    }

    pub(super) fn add(c: &AtomicU64, t: std::time::Instant) {
        c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }

    pub(super) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "STEP_NEWTON_TIME calls={} newton={} newton_iso={} knot={} general={} gate_false={} newton_fail={} t_newton={:.3}s t_knot={:.3}s t_general={:.3}s",
            N.load(Ordering::Relaxed),
            N_NEWTON.load(Ordering::Relaxed),
            N_NEWTON_ISO.load(Ordering::Relaxed),
            N_KNOT.load(Ordering::Relaxed),
            N_GENERAL.load(Ordering::Relaxed),
            N_GATE_FALSE.load(Ordering::Relaxed),
            N_NEWTON_FAIL.load(Ordering::Relaxed),
            s(&T_NEWTON),
            s(&T_KNOT),
            s(&T_GENERAL)
        );
        let g = |c: &AtomicU64| c.load(Ordering::Relaxed);
        let it: Vec<String> = F_IT
            .iter()
            .enumerate()
            .filter(|(_, c)| c.load(Ordering::Relaxed) > 0)
            .map(|(i, c)| format!("{i}:{}", c.load(Ordering::Relaxed)))
            .collect();
        eprintln!(
            "STEP_NEWTON_FAIL nrm={} desc={} out_u={} out_v={} diverge={} tangent={} maxit={} seed_out_u={} seed_out_v={} entry_spline={} entry_nonspline={} by_it=[{}]",
            g(&F_NRM),
            g(&F_DESC),
            g(&F_OUT_U),
            g(&F_OUT_V),
            g(&F_DIVERGE),
            g(&F_TANGENT),
            g(&F_MAXIT),
            g(&SEED_OUT_U),
            g(&SEED_OUT_V),
            g(&E_SPLINE),
            g(&E_NONSPLINE),
            it.join(" ")
        );
        // Position of the failing seeds inside the surface window: 10 bins per
        // axis over the normalized `(u - uf)/(ul - uf)` / `(v - vf)/(vl - vf)`.
        if let Ok(v) = FAILS.lock() {
            if !v.is_empty() {
                let mut hist = [[0u64; 10]; 10];
                let mut below = 0u64;
                let mut above = 0u64;
                let mut spline = 0u64;
                for &(k, _, un, vn, _, _) in v.iter() {
                    spline += k as u64;
                    let bin = |x: f64| -> Option<usize> {
                        if !x.is_finite() || x < 0.0 || x > 1.0 {
                            return None;
                        }
                        Some(((x * 10.0) as usize).min(9))
                    };
                    if un < 0.0 || vn < 0.0 {
                        below += 1;
                    } else if un > 1.0 || vn > 1.0 {
                        above += 1;
                    }
                    if let (Some(iu), Some(iv)) = (bin(un), bin(vn)) {
                        hist[iv][iu] += 1;
                    }
                }
                eprintln!(
                    "STEP_NEWTON_FAIL_SEEDS n={} spline={} outside_u_or_v={} below0={} above1={}",
                    v.len(),
                    spline,
                    below + above,
                    below,
                    above
                );
                for (iv, row) in hist.iter().enumerate() {
                    eprintln!("STEP_NEWTON_FAIL_HIST v{iv:<2} {}", row.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(" "));
                }
            }
        }
    }
}

/// Print the `DOGS_NEWTON_TIME` totals (`STEP_NEWTON_TIME`).
pub fn dump_newton_time() {
    nv_time::dump();
    occt_geom::extrema_surf::dump_gen_ps_time();
}

/// State reused across every sample of one projected curve: the
/// `ShapeAnalysis_Surface::myExtPS` extrema grid (`cxx:1350-1358`) and the
/// bound-iso cache `myIsoUF` ... (`cxx:608-640`, `:1897-1922`). Both depend
/// only on the surface, so sharing them across samples is bit-identical and
/// avoids rebuilding them per sample.
pub(crate) struct ProjectorReuse<'a> {
    pub grid: Option<occt_geom::extrema_surf::ExtPs<'a>>,
    pub iso: IsoCache,
    /// Grid of an earlier projection on this surface, installed into `grid` on
    /// its first `Extrema_ExtPS::Perform` instead of rebuilding `myInit`
    /// (`ShapeAnalysis_Surface.cxx:1327-1358`).
    pub grid_snap: Option<occt_geom::extrema_surf::ExtPsGridSnapshot>,
}

impl Default for ProjectorReuse<'_> {
    fn default() -> Self {
        Self {
            grid: None,
            iso: IsoCache::default(),
            grid_snap: None,
        }
    }
}

/// `ShapeAnalysis_Surface::ValueOfUV` (`ShapeAnalysis_Surface.cxx:1245-1515`):
/// the closest `(u, v)` of a 3D point on a surface.
///
/// `cxx:1262-1293` is a type switch on `Adaptor3d_Surface::GetType()`: for the
/// five analytic surfaces the answer is `ElSLib::Parameters` directly, with
/// `ShapeAnalysis::AdjustByPeriod` applied to each periodic parameter so the
/// value lands next to the middle of the surface range (`cxx:1271` cylinder,
/// `cxx:1276` cone, `cxx:1281` sphere, `cxx:1287-1290` torus U and V). The
/// switch is on the *type*, so a `Geom_BSplineSurface` that is only
/// geometrically a cylinder must not take these arms.
///
/// `cxx:1294-1476` is the general arm: `Extrema_ExtPS` seeded over the bounds
/// (`cxx:1346-1352`, extended by one resolution) and then polished with
/// `SurfaceNewton` (`cxx:1390-1401`).
/// [`occt_geom::extrema_surf`] ports both (`Extrema_GenExtPS` grid seeds +
/// Newton on `F = ((S-P)·Su, (S-P)·Sv)`), replacing the removed coarse
/// grid + axis-descent projector, whose
/// coordinate descent stalls ~1e-3 short along a curved valley.
///
/// This is the `mpt[i] == 3`-independent numeric inversion the whole
/// `approxPCurve` population loop (`cxx:1310-1464`) and `getLine`
/// (`cxx:902-1102`) run on. `ShapeAnalysis_Surface::NextValueOfUV`
/// (`cxx:1164-1243`) is the same solve seeded from the previous `(u, v)`; the
/// extrema path is used here because it is global (no seed continuity needed
/// for the sampled point sequence the caller builds).
///
/// PORTED (this function): the window extension
/// `du = min(myUDelt, UResolution(preci))` /
/// `dv = min(myVDelt, VResolution(preci))` (`cxx:1340-1348`, both zero for
/// offset surfaces, `myUDelt = myVDelt = 0.01` at `cxx:106-107`), fed to
/// `Extrema_ExtPS` over `[uf - du, ul + du] x [vf - dv, vl + dv]`
/// (`cxx:1352`), and `RestrictBounds` (`cxx:1323`, `cxx:64-91`) before it.
/// The closest point is therefore allowed to leave the face's parameter range,
/// which is what OCCT does when the minimum sits on the domain border.
///
/// PORTED (this function): the residue branch after the extrema minimum
/// (`cxx:1381-1437`) - the extrema distance is recomputed from the actual
/// surface value (`cxx:1374-1378`, the OCC486 workaround), the local-minimum
/// normal test `possLockal` (`cxx:1402-1419`), and [`uv_from_iso`]
/// (`cxx:1423` / `cxx:1459`, both in place of a general closest-point search),
/// which wins the result when it lands closer (`cxx:1428-1437`).
///
/// NOT PORTED (reported):
/// - `myExtOK` caching (`cxx:1327`): OCCT builds the `Extrema_ExtPS` object
///   once per surface; [`occt_geom::extrema_surf::point_surface_extrema_box`]
///   re-seeds its grid on every call. The result is the same, only the cost
///   differs. `value_of_uv` is a free function, so no cache state exists here.
/// - `ComputeBoxes` (`cxx:1898-1922`) and the `anIsoBox->Distance(aPBox) >
///   theMin` early-outs (`cxx:1607-1610`, `cxx:1676-1678`): they skip a
///   candidate whose bounding box is already farther than the best distance, so
///   they cannot change the result - only the cost.
///
/// PORTED (this function): `ShapeAnalysis_Surface::SurfaceNewton`
/// (`ShapeAnalysis_Surface.cxx:1065-1156`) at both of its `ValueOfUV` call
/// sites - the conic-extrusion attempt (`cxx:1309`) and the residue polish
/// (`cxx:1390-1401`).
pub(crate) fn value_of_uv(s: &dyn Surface, p: &GpPnt, preci: f64) -> GpPnt2d {
    let mut state = ProjectorReuse::default();
    value_of_uv_reuse(s, p, preci, &mut state)
}

/// [`value_of_uv`] with the caller's `Extrema_ExtPS` instance: `ShapeAnalysis_Surface`
/// keeps one `myExtPS` member and initializes it once behind `myExtOK`
/// (`ShapeAnalysis_Surface.cxx:1350-1358`), so every `ValueOfUV` after the
/// first reuses the `Extrema_GenExtPS` grid (`Extrema_GenExtPS.cxx:531-536`)
/// instead of rebuilding it. The grid depends only on the surface, the window
/// and the sample counts, so reuse is bit-identical; see
/// [`occt_geom::extrema_surf::point_surface_extrema_box_reuse`].
pub(crate) fn value_of_uv_reuse<'a>(
    s: &'a dyn Surface,
    p: &GpPnt,
    preci: f64,
    state: &mut ProjectorReuse<'a>,
) -> GpPnt2d {
    // `cxx:1254` `Bounds(uf, ul, vf, vl)` (`ShapeAnalysis_Surface.lxx:54-64`,
    // the surface's own parameter bounds buffered at construction).
    let (uf, ul) = s.u_range();
    let (vf, vl) = s.v_range();
    let two_pi = 2.0 * PI;
    // `cxx:1262-1293` reads `SurfAdapt.Cylinder()` / `Cone()` / `Sphere()` /
    // `Torus()`, and `GeomAdaptor_Surface::load` (`GeomAdaptor_Surface.cxx:423-430`)
    // answers those from the basis of a `Geom_RectangularTrimmedSurface`. The
    // period-adjustment target below stays the trimmed surface's own window
    // (`ShapeAnalysis_Surface.lxx:54-63`).
    let trimmed_basis = analytic_basis(s);
    let analytic: &dyn Surface = trimmed_basis.as_deref().unwrap_or(s);
    match classify_surface_kind(s) {
        // `cxx:1265-1268`: no periodic parameter, so no adjustment.
        SurfaceKind::Plane => {
            if let Some(pl) = analytic.gp_pln() {
                let (u, v) = occt_core::elib::slib::plane_parameters(&pl.pos, p);
                return GpPnt2d::new(u, v);
            }
        }
        // `cxx:1269-1275`.
        SurfaceKind::Cylinder => {
            if let Some(cy) = analytic.gp_cylinder() {
                let (mut u, v) = occt_core::elib::slib::cylinder_parameters(&cy.pos, p);
                u += crate::shhealing::adjust_by_period(u, 0.5 * (uf + ul), two_pi);
                return GpPnt2d::new(u, v);
            }
        }
        // `cxx:1276-1280`.
        SurfaceKind::Cone => {
            if let Some(co) = analytic.gp_cone() {
                let (mut u, v) =
                    occt_core::elib::slib::cone_parameters(&co.pos, co.radius, co.semi_angle, p);
                u += crate::shhealing::adjust_by_period(u, 0.5 * (uf + ul), two_pi);
                return GpPnt2d::new(u, v);
            }
        }
        // `cxx:1281-1285`.
        SurfaceKind::Sphere => {
            if let Some(sp) = analytic.gp_sphere() {
                let (mut u, v) = occt_core::elib::slib::sphere_parameters(&sp.pos, p);
                u += crate::shhealing::adjust_by_period(u, 0.5 * (uf + ul), two_pi);
                return GpPnt2d::new(u, v);
            }
        }
        // `cxx:1286-1293`, the only arm that adjusts V as well.
        SurfaceKind::Torus => {
            if let Some(to) = analytic.gp_torus() {
                let (mut u, mut v) = occt_core::elib::slib::torus_parameters(
                    &to.pos,
                    to.major_radius,
                    to.minor_radius,
                    p,
                );
                u += crate::shhealing::adjust_by_period(u, 0.5 * (uf + ul), two_pi);
                v += crate::shhealing::adjust_by_period(v, 0.5 * (vf + vl), two_pi);
                return GpPnt2d::new(u, v);
            }
        }
        SurfaceKind::Other => {}
    }
    // `cxx:1300-1301` `S = (uf + ul) / 2; T = (vf + vl) / 2;`: the general arm
    // starts from the middle of the window, which is also the answer it returns
    // when the extrema fail (`cxx:1454-1471`).
    let mut uf = uf;
    let mut ul = ul;
    let mut vf = vf;
    let mut vl = vl;
    let mut s_par = 0.5 * (uf + ul);
    let mut t_par = 0.5 * (vf + vl);
    // `cxx:1306-1321`: a `Geom_SurfaceOfExtrusion` with an infinite U range (a
    // conic extrusion - the basis curve is a line) is first solved by
    // `SurfaceNewton` from the middle of the window; on failure `uf, ul` become
    // `-500, 500` before `RestrictBounds`, which would otherwise take the
    // width-2000 window from the finite end.
    if s.is_surface_of_linear_extrusion()
        && occt_core::precision::Precision::is_infinite(uf)
        && occt_core::precision::Precision::is_infinite(ul)
    {
        // `cxx:1309-1313`: the Newton solution is returned outright.
        if let Some((solution, _)) =
            surface_newton(s, &GpPnt2d::new(s_par, t_par), p, preci)
        {
            return solution;
        }
        uf = -500.0;
        ul = 500.0;
    }
    // `cxx:1324` `RestrictBounds(uf, ul, vf, vl)`: an infinite range becomes
    // `[-1000, 1000]`, or a width-2000 window from the finite end.
    restrict_bounds(&mut uf, &mut ul);
    restrict_bounds(&mut vf, &mut vl);
    // `cxx:1332-1348`: the search window is the (restricted) bounds expanded by
    // `du = min(myUDelt, UResolution(preci))` / `dv = min(myVDelt, VResolution(preci))`;
    // the expansion is zero for an offset surface because evaluating one
    // outside its range can be undefined (id23943).
    //
    // `myUDelt` / `myVDelt` are NOT the constructor values
    // (`ShapeAnalysis_Surface.cxx:106-107`, `0.01`): the first general-arm
    // `ValueOfUV` forces `IsUClosed()` / `IsVClosed()` (`cxx:1332-1338`) which
    // overwrite them with `|ul - uf| / 20` (`cxx:672`), reduced by half the
    // resolution at the minimum boundary gap (`cxx:764`, `:786`, `:818`,
    // `:849`; `:959`, `:981`, `:1013`, `:1044`, `0` when the surface's own
    // `IsUClosed` already says closed).
    let mut du = 0.0;
    let mut dv = 0.0;
    if !s.is_offset_surface() {
        // `GeomAdaptor_Surface::UResolution` / `VResolution`
        // (`GeomAdaptor_Surface.cxx:1818`, `:1900`).
        du = sa_u_delt(s).min(occt_geom::approx_same_parameter::u_resolution(s, preci));
        dv = sa_v_delt(s).min(occt_geom::approx_same_parameter::v_resolution(s, preci));
    }
    let e = occt_geom::extrema_surf::point_surface_extrema_box_reuse(
        s,
        p,
        uf - du,
        ul + du,
        vf - dv,
        vl + dv,
        &mut state.grid,
        &mut state.grid_snap,
    );
    let dbg_vou = crate::debug_flags::zz_vou_hit(p.x(), p.y(), p.z());
    if dbg_vou {
        eprintln!(
            "ZZ_VOU preci={preci:.3e} du={du:.9e} dv={dv:.9e} uclos={} delt=({:.9e},{:.9e}) res=({:.9e},{:.9e}) p=({:.17},{:.17},{:.17}) win=[{:.17},{:.17}]x[{:.17},{:.17}] ext=({:?},{:?}) d={:.9}",
            super::closed_state::geom_u_closed(s) as u8,
            sa_u_delt(s), sa_v_delt(s),
            occt_geom::approx_same_parameter::u_resolution(s, preci),
            occt_geom::approx_same_parameter::v_resolution(s, preci),
            p.x(), p.y(), p.z(), uf, ul, vf, vl, e.u2, e.v2, e.distance,
        );
    }
    let Some(v_min) = e.v2.filter(|v| e.u2.is_finite() && v.is_finite()) else {
        // `cxx:1448-1472`: no extrema solution, so `myGap = UVFromIso(P3D,
        // preci, UU, VV)` from the middle-of-window seed wins outright.
        let (_, iu, iv) = uv_from_iso(s, p, preci, s_par, t_par, &mut state.iso);
        return GpPnt2d::new(iu, iv);
    };
    s_par = e.u2;
    t_par = v_min;
    // `cxx:1376-1378`: the distance is recomputed from the actual surface value
    // (the OCC486 workaround - a surface of revolution can return a stale
    // distance from its extrema solution).
    let mut dis_surf = p.distance(&s.d0(s_par, t_par));
    if dis_surf > preci {
        // `cxx:1390-1401` PRO7226 #412920: the extrema foot is polished by
        // `SurfaceNewton` and the closer of the two keeps the answer.
        if let Some((pp, _)) = surface_newton(s, &GpPnt2d::new(s_par, t_par), p, preci) {
            let dist = p.distance(&s.value(pp.x(), pp.y()));
            if dist < dis_surf {
                dis_surf = dist;
                s_par = pp.x();
                t_par = pp.y();
            }
        }
        // `cxx:1402-1419`: a residue below `10 * preci` whose foot already lies
        // on the normal through `P3D` (`possLockal`) is a genuine local minimum,
        // and the iso search below is skipped for it.
        let mut poss_lockal = false;
        if dis_surf < 10.0 * preci && s.continuity() != 0 {
            // `GeomAbs_C0 == 0` (`GeomAbs_Shape`).
            let (pnt, d1u, d1v) = s.d1(s_par, t_par);
            let b = d1u.crossed(&d1v);
            let a = GpVec::from_pnts(&pnt, p);
            let ab = a.dot(&b);
            let nrm2 = b.square_magnitude();
            if nrm2 > 1e-10 {
                poss_lockal = a.square_magnitude() - (ab * ab) / nrm2
                    < occt_core::precision::CONFUSION * occt_core::precision::CONFUSION;
            }
        }
        if !poss_lockal {
            // `cxx:1423` (and `cxx:1459` on the failure path above).
            let (iso_dist, iu, iv) = uv_from_iso(s, p, preci, s_par, t_par, &mut state.iso);
            if dbg_vou {
                eprintln!(
                    "ZZ_VOU iso dist={iso_dist:.9e} uv=({iu:.17},{iv:.17}) dis_surf={dis_surf:.9e} poss={poss_lockal}"
                );
            }
            // `cxx:1428-1437`: the iso solution replaces the extrema one only
            // when it is closer.
            if dis_surf > iso_dist {
                s_par = iu;
                t_par = iv;
            }
        }
    }
    let out = GpPnt2d::new(s_par, t_par);
    if dbg_vou {
        eprintln!("ZZ_VOU out=({:.17},{:.17})", out.x(), out.y());
    }
    out
}

/// [`value_of_uv`] plus the `myGap` that `ShapeAnalysis_Surface::ValueOfUV`
/// leaves in `Gap()`, which `ShapeConstruct_ProjectCurveOnSurface::getLine`
/// reads back at `cxx:973` / `:987` to grow the running `aTol2`.
///
/// `ValueOfUV` opens with `myGap = -1.` (`ShapeAnalysis_Surface.cxx:1249`) and
/// closes with `if (myGap <= 0) myGap = P3D.Distance(SurfAdapt.Value(S, T));`
/// (`cxx:1502-1513`). The five analytic arms (`cxx:1262-1293`) never assign it,
/// so the tail fills it with the distance between the sample and the surface
/// point of the returned parameters; the general arm stores the same quantity
/// as `min(disSurf, DistMinOnIso)` (`cxx:1432-1437`) or the `UVFromIso`
/// minimum (`cxx:1459`). The one path that returns with `myGap = -1.` is the
/// infinite-`U` `GeomAbs_SurfaceOfExtrusion` Newton arm (`cxx:1306-1313`),
/// which leaves before the tail - see [`conic_extrusion_newton_arm`].
pub(crate) fn value_of_uv_with_gap(s: &dyn Surface, p: &GpPnt, preci: f64) -> (GpPnt2d, f64) {
    let mut state = ProjectorReuse::default();
    value_of_uv_with_gap_reuse(s, p, preci, &mut state)
}

/// [`value_of_uv_with_gap`] with the caller's reused [`ProjectorReuse`] state
/// (see [`value_of_uv_reuse`]).
pub(crate) fn value_of_uv_with_gap_reuse<'a>(
    s: &'a dyn Surface,
    p: &GpPnt,
    preci: f64,
    state: &mut ProjectorReuse<'a>,
) -> (GpPnt2d, f64) {
    let q = value_of_uv_reuse(s, p, preci, state);
    let gap = if conic_extrusion_newton_arm(s, p, preci) {
        -1.0
    } else {
        s.d0(q.x(), q.y()).distance(p)
    };
    (q, gap)
}

/// `ShapeAnalysis_Surface::ValueOfUV` (`cxx:1306-1313`): a
/// `Geom_SurfaceOfExtrusion` with an infinite `U` range (the basis curve is a
/// line - the conic case) is solved by `SurfaceNewton` from the middle of the
/// window and `return solution;` leaves the function before the `myGap` tail
/// (`cxx:1502-1513`), so `Gap()` keeps the `-1.` of `cxx:1249`.
/// On Newton failure the arm continues into the general path and the tail runs.
pub(crate) fn conic_extrusion_newton_arm(s: &dyn Surface, p: &GpPnt, preci: f64) -> bool {
    if !s.is_surface_of_linear_extrusion() {
        return false;
    }
    let (uf, ul) = s.u_range();
    if !(occt_core::precision::Precision::is_infinite(uf)
        && occt_core::precision::Precision::is_infinite(ul))
    {
        return false;
    }
    let (vf, vl) = s.v_range();
    surface_newton(
        s,
        &GpPnt2d::new(0.5 * (uf + ul), 0.5 * (vf + vl)),
        p,
        preci,
    )
    .is_some()
}

/// `ShapeAnalysis_Surface::SurfaceNewton` (`ShapeAnalysis_Surface.cxx:1065-1156`).
///
/// The Newton step of the stationary-point system
/// `F = ((S(u, v) - P3D) . Su, (S(u, v) - P3D) . Sv)` solved from the second
/// derivatives `SurfAdapt.D2` (`cxx:1088`). PORTED here: the `D2` normal test
/// (`cxx:1091-1095`), the discriminant and step (`cxx:1101-1115`), the window
/// rejection `[uf - du, ul + du] x [vf - dv, vl + dv]` (`cxx:1117-1120`, the
/// window is the one `Bounds` + `UResolution`/`VResolution` give, `cxx:1073-1077`),
/// the convergence test `|du| + |dv| <= max(1e-12, (U + V) * 10e-16)`
/// (`cxx:1126-1130`) and the two solution rejections (`cxx:1134-1137`
/// `rs2 > rsfirst`, `cxx:1140-1143` `rs2 - rsn^2 / nrm2 > Tol^2`).
///
/// Returns `(sol, res)`; `res == 2` is OCCT's "strange attractor" guard
/// (`cxx:1151` `nrm2 < 0.01 * ru2 * rv2`) which `NextValueOfUV` treats as
/// "never trust this solution without the iso fallback" (`cxx:1220`). `None` is
/// the C++ `false` return (0).
pub(crate) fn surface_newton(
    s: &dyn Surface,
    p2d_prev: &GpPnt2d,
    p3d: &GpPnt,
    preci: f64,
) -> Option<(GpPnt2d, i32)> {
    // `cxx:1072-1077`: `Bounds` widened by `SurfAdapt.UResolution(preci)` /
    // `VResolution(preci)` (`GeomAdaptor_Surface::UResolution`, the port in
    // `occt_geom::approx_same_parameter`). NOTE: the surface's own
    // `uv_resolution` is `None` for the analytic family (plane, cylinder, cone,
    // sphere, torus), which is why the resolution port is called directly here
    // instead of falling back to `Precision::Parametric(preci)`.
    let (uf, ul) = s.u_range();
    let (vf, vl) = s.v_range();
    let du_res = occt_geom::approx_same_parameter::u_resolution(s, preci);
    let dv_res = occt_geom::approx_same_parameter::v_resolution(s, preci);
    let u_f = uf - du_res;
    let u_l = ul + du_res;
    let v_f = vf - dv_res;
    let v_l = vl + dv_res;
    // `cxx:1079-1080`
    let tol = occt_core::precision::CONFUSION;
    let tol2 = tol * tol;
    let mut u = p2d_prev.x();
    let mut v = p2d_prev.y();
    // `cxx:1088` `SurfAdapt.D2(...)` and `cxx:1098` `SurfAdapt.Value(...)`: every
    // evaluation in this Newton goes through the adaptor, i.e. `LocalD2` on a
    // bound and `BSplSLib_Cache` otherwise. The raw `Geom_Surface::D2` the port
    // used here agreed only to the last ulps, which is exactly the magnitude that
    // decides a collapsed pole row.
    let adapt = occt_geom::geom_adaptor_surface::GeomAdaptorSurface::new(s);
    // `cxx:1082` `rsfirst = P3D.XYZ() - Value(U, V).XYZ()`
    let rs_first = GpVec::from_pnts(&adapt.value(u, v), p3d);
    let nvdbg = crate::debug_flags::zz_vou_hit(p3d.x(), p3d.y(), p3d.z());
    if nvdbg {
        eprintln!(
            "ZZ_NEWT start prev=({:.17},{:.17}) win=[{:.17},{:.17}]x[{:.17},{:.17}] rsfirst2={:.9e}",
            u, v, u_f, u_l, v_f, v_l, rs_first.square_magnitude()
        );
    }
    // Diagnostic only (`DOGS_NEWTON_TIME`): whether the seed is already outside
    // the widened window and whether this is a spline surface. Inert when unset.
    let nv_on = nv_time::on();
    if nv_on {
        if u < u_f || u > u_l {
            nv_time::SEED_OUT_U.fetch_add(1, Ordering::Relaxed);
        }
        if v < v_f || v > v_l {
            nv_time::SEED_OUT_V.fetch_add(1, Ordering::Relaxed);
        }
        if bspline_behind(s).is_some() {
            nv_time::E_SPLINE.fetch_add(1, Ordering::Relaxed);
        } else {
            nv_time::E_NONSPLINE.fetch_add(1, Ordering::Relaxed);
        }
    }
    // Counted per `break` below; `F_MAXIT` takes the `for` falling through.
    let mut fail_it = 24usize;
    let mut broke = false;
    for it in 0..25 {
        fail_it = it;
        // `cxx:1088` `SurfAdapt.D2(U, V, pnt, ru, rv, ruu, rvv, ruv)`.
        let (_, ru, rv, ruu, rvv, ruv) = adapt.d2(u, v);
        // `cxx:1090-1096`.
        let ru2 = ru.dot(&ru);
        let rv2 = rv.dot(&rv);
        let n = ru.crossed(&rv);
        let nrm2 = n.square_magnitude();
        if nrm2 < 1e-10 || occt_core::precision::Precision::is_positive_infinite(nrm2) {
            if nvdbg {
                eprintln!("ZZ_NEWT it={it} break nrm2={nrm2:.9e}");
            }
            if nv_on {
                nv_time::F_NRM.fetch_add(1, Ordering::Relaxed);
                nv_time::F_IT[it].fetch_add(1, Ordering::Relaxed);
            }
            broke = true;
            break;
        }
        // `cxx:1098` `gp_Vec rs = P3D.XYZ() - Value(U, V).XYZ();`: OCCT calls the
        // adaptor's `Value` (`D0`) again instead of reusing the point `D2` just
        // returned. For a B-spline the `D2` point comes from the Bohm pass, so
        // the two differ in the last bits; reusing it here shifts every Newton
        // step and drifts the p-curve samples near a singular pole.
        let rs = GpVec::from_pnts(&adapt.value(u, v), p3d);
        let r_suu = rs.dot(&ruu);
        let r_svv = rs.dot(&rvv);
        let r_suv = rs.dot(&ruv);
        let d = -nrm2 + rv2 * r_suu + ru2 * r_svv - 2.0 * r_suv * ru.dot(&rv)
            + r_suv * r_suv
            - r_suu * r_svv;
        if d.abs() < 1e-10 {
            if nvdbg {
                eprintln!("ZZ_NEWT it={it} break d={d:.9e} nrm2={nrm2:.9e}");
            }
            if nv_on {
                nv_time::F_DESC.fetch_add(1, Ordering::Relaxed);
                nv_time::F_IT[it].fetch_add(1, Ordering::Relaxed);
            }
            broke = true;
            break;
        }
        // `cxx:1110-1115`.
        let fract = 1.0 / d;
        let step_u = rs.dot(
            &n.crossed(&rv)
                .added(&ru.multiplied_scalar(r_svv))
                .subtracted(&rv.multiplied_scalar(r_suv)),
        ) * fract;
        let step_v = rs.dot(
            &ru.crossed(&n)
                .added(&rv.multiplied_scalar(r_suu))
                .subtracted(&ru.multiplied_scalar(r_suv)),
        ) * fract;
        u += step_u;
        v += step_v;
        // `cxx:1117-1120`.
        if u < u_f || u > u_l || v < v_f || v > v_l {
            if nvdbg {
                eprintln!("ZZ_NEWT it={it} break outside uv=({u:.17},{v:.17})");
            }
            if nv_on {
                if u < u_f || u > u_l {
                    nv_time::F_OUT_U.fetch_add(1, Ordering::Relaxed);
                }
                if v < v_f || v > v_l {
                    nv_time::F_OUT_V.fetch_add(1, Ordering::Relaxed);
                }
                nv_time::F_IT[it].fetch_add(1, Ordering::Relaxed);
            }
            broke = true;
            break;
        }
        // `cxx:1126-1130`.
        let resolution = 1e-12f64.max((u + v) * 10e-16);
        if step_u.abs() + step_v.abs() > resolution {
            if nvdbg {
                eprintln!(
                    "ZZ_NEWT it={it} cont uv=({u:.17},{v:.17}) step=({step_u:.9e},{step_v:.9e}) res={resolution:.9e}"
                );
            }
            continue;
        }
        // `cxx:1133-1137` PRO10109 4517.
        let rs2 = rs.square_magnitude();
        if rs2 > rs_first.square_magnitude() {
            if nvdbg {
                eprintln!("ZZ_NEWT it={it} break rs2={rs2:.9e} > rsfirst2");
            }
            if nv_on {
                nv_time::F_DIVERGE.fetch_add(1, Ordering::Relaxed);
                nv_time::F_IT[it].fetch_add(1, Ordering::Relaxed);
            }
            broke = true;
            break;
        }
        // `cxx:1140-1143`.
        let r_sn = rs.dot(&n);
        if rs2 - r_sn * r_sn / nrm2 > tol2 {
            if nvdbg {
                eprintln!(
                    "ZZ_NEWT it={it} break tangential={:.9e} tol2={tol2:.9e}",
                    rs2 - r_sn * r_sn / nrm2
                );
            }
            if nv_on {
                nv_time::F_TANGENT.fetch_add(1, Ordering::Relaxed);
                nv_time::F_IT[it].fetch_add(1, Ordering::Relaxed);
            }
            broke = true;
            break;
        }
        // `cxx:1147-1153`.
        let res = if nrm2 < 0.01 * ru2 * rv2 { 2 } else { 1 };
        return Some((GpPnt2d::new(u, v), res));
    }
    if nv_on && !broke {
        // The `for` ran all 25 iterations without converging or breaking: the
        // `continue` arm of `cxx:1126-1130` never got below the resolution.
        nv_time::F_MAXIT.fetch_add(1, Ordering::Relaxed);
        nv_time::F_IT[fail_it].fetch_add(1, Ordering::Relaxed);
    }
    None
}

/// `GeomAdaptor_Surface::UContinuity` / `VContinuity` for a B-spline
/// (`GeomAdaptor_Surface.cxx:539-587` / `:591-639`) through
/// `LocalContinuity` (`cxx:110-165`): the direction is `GeomAbs_C0` when the
/// largest multiplicity of the unique knots strictly inside the window reaches
/// the degree (`cxx:139-153` wraps the end knots out of the range with the
/// `EpsKnot` nudges at `cxx:124-132`).
pub(crate) fn bspline_c0(direction_knots: &[f64], degree: usize, first: f64, last: f64) -> bool {
    let (knots, mults) = occt_geom::bspline_surface::GeomBSplineSurface::unique_knots_mults(
        direction_knots,
    );
    if knots.len() < 3 {
        return false;
    }
    let mut mult_max = 0i32;
    for (k, m) in knots.iter().zip(mults.iter()).skip(1).take(knots.len() - 2) {
        if *k > first && *k < last && *m > mult_max {
            mult_max = *m;
        }
    }
    (degree as i32) - mult_max <= 0
}

/// The `Geom_BSplineSurface` behind `s`, peeling `Geom_RectangularTrimmedSurface`
/// wrappers (`GeomAdaptor_Surface::load` dispatches a trimmed surface to its
/// basis type, so `SurfAdapt.BSpline()` is the basis, `Surface.cxx:423-430`).
///
/// Only the flat knot vectors and degrees of the spline are ever read here, so
/// the borrowed [`Surface::bspline_knots_degrees`] answers instead of the owned
/// [`Surface::osculating_bspline`] clone of the control net (this runs on every
/// Newton-eligible sample). A `Geom_BezierSurface` answers `None`: it is a
/// single span, and the C0-knot test it would feed (`bspline_c0`) requires at
/// least three distinct knots.
pub(crate) fn bspline_behind(
    s: &dyn Surface,
) -> Option<(&[f64], &[f64], usize, usize)> {
    s.bspline_knots_degrees()
}

/// `ShapeAnalysis_Surface::NextValueOfUV` (`ShapeAnalysis_Surface.cxx:1164-1243`):
/// `SurfaceNewton` seeded from the previous `(u, v)` (the hint), used both by
/// `ShapeConstruct_ProjectCurveOnSurface::projectPoint` (`cxx:953`, `cxx:1410`)
/// and by the sample walk (`cxx:1358`, `cxx:1432`).
///
/// PORTED (this function): the type gate (`cxx:1174-1180`: `SurfaceNewton` is
/// only reachable for Bezier / B-spline / extrusion / revolution / offset
/// surfaces, every other type jumps straight to `ValueOfUV`, `cxx:1240`), the
/// C0-knot bail-out for a B-spline whose hint sits on a C0 knot
/// (`cxx:1182-1213`), and the `maxpreci` guard of the accepted solution
/// (`cxx:1216-1235`): `res == 2`, or a gap more than `Confusion` above
/// `maxpreci`, sends the result through `UVFromIso` and keeps it only when it is
/// at least as close as the iso minimum.
///
/// Returns `(uv, gap)` with the `myGap` OCCT leaves behind (`cxx:1226` / `:1232`
/// / through `ValueOfUV` at `cxx:1240`). The `ValueOfUV` fall-through returns
/// the distance recomputed at the returned `(u, v)`; see the note on
/// [`value_of_uv_with_gap`].
pub(crate) fn next_value_of_uv(
    s: &dyn Surface,
    p2d_prev: &GpPnt2d,
    p3d: &GpPnt,
    preci: f64,
    maxpreci: f64,
) -> (GpPnt2d, f64) {
    let mut state = ProjectorReuse::default();
    next_value_of_uv_reuse(s, p2d_prev, p3d, preci, maxpreci, &mut state)
}

/// [`next_value_of_uv`] with the caller's reused [`ProjectorReuse`] state for
/// its `ValueOfUV` fall-throughs (see [`value_of_uv_reuse`]); the Newton arm
/// does not read it.
pub(crate) fn next_value_of_uv_reuse<'a>(
    s: &'a dyn Surface,
    p2d_prev: &GpPnt2d,
    p3d: &GpPnt,
    preci: f64,
    maxpreci: f64,
    state: &mut ProjectorReuse<'a>,
) -> (GpPnt2d, f64) {
    use crate::geom_bnd_lib_surface3d::GeomAbsSurfaceType as TypeKind;
    let dbg2 = crate::debug_flags::zz_vou_hit(p3d.x(), p3d.y(), p3d.z());
    if dbg2 {
        eprintln!(
            "ZZ_VOU2 in prev=({:.17},{:.17}) p=({:.9},{:.9},{:.9})",
            p2d_prev.x(), p2d_prev.y(), p3d.x(), p3d.y(), p3d.z()
        );
    }
    let takes_newton = matches!(
        crate::geom_bnd_lib_surface3d::surface_kind(s),
        TypeKind::BezierSurface
            | TypeKind::BSplineSurface
            | TypeKind::SurfaceOfExtrusion
            | TypeKind::SurfaceOfRevolution
            | TypeKind::OffsetSurface
    );
    let nv = nv_time::on();
    if nv {
        nv_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if !takes_newton {
            nv_time::N_GATE_FALSE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }
    if takes_newton {
        // `cxx:1182-1213`: near a C0 knot the Newton step is unreliable, so the
        // global solve is used instead.
        if let Some((knots_u, knots_v, deg_u, deg_v)) = bspline_behind(s) {
            let (uf, ul) = s.u_range();
            let (vf, vl) = s.v_range();
            let on_u_knot = bspline_c0(knots_u, deg_u, uf, ul)
                && knots_u
                    .iter()
                    .any(|k| (k - p2d_prev.x()).abs() < occt_core::precision::CONFUSION);
            let on_v_knot = bspline_c0(knots_v, deg_v, vf, vl)
                && knots_v
                    .iter()
                    .any(|k| (k - p2d_prev.y()).abs() < occt_core::precision::CONFUSION);
            if on_u_knot || on_v_knot {
                let tk = std::time::Instant::now();
                let r = value_of_uv_with_gap_reuse(s, p3d, preci, state);
                if nv {
                    nv_time::N_KNOT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    nv_time::add(&nv_time::T_KNOT, tk);
                }
                if dbg2 {
                    eprintln!("ZZ_VOU2 knot -> ({:.17},{:.17})", r.0.x(), r.0.y());
                }
                return r;
            }
        }
        // `cxx:1215-1237`.
        let tn = std::time::Instant::now();
        let newton = surface_newton(s, p2d_prev, p3d, preci);
        if nv {
            nv_time::add(&nv_time::T_NEWTON, tn);
        }
        if let Some((sol, res)) = newton {
            let gap = p3d.distance(&s.value(sol.x(), sol.y()));
            if nv {
                nv_time::N_NEWTON.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            if res == 2 || (maxpreci > 0.0 && gap - maxpreci > occt_core::precision::CONFUSION) {
                // `cxx:1226-1230`: `UVFromIso` writes back into `U` / `V`.
                let (gap_val, u, v) = uv_from_iso(s, p3d, preci, sol.x(), sol.y(), &mut state.iso);
                if nv {
                    nv_time::N_NEWTON_ISO.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
                if gap >= gap_val {
                    if dbg2 {
                        eprintln!("ZZ_VOU2 newton+iso -> ({u:.17},{v:.17}) gap={gap_val:.9e}");
                    }
                    return (GpPnt2d::new(u, v), gap_val);
                }
            }
            if dbg2 {
                eprintln!("ZZ_VOU2 newton -> ({:.17},{:.17}) gap={gap:.9e} res={res}", sol.x(), sol.y());
            }
            return (sol, gap);
        }
        if nv {
            nv_time::N_NEWTON_FAIL.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            // Diagnostic only: record where this sample sat when Newton gave up,
            // as `(u - uf) / (ul - uf)` and `(v - vf) / (vl - vf)` in `[0, 1]`
            // plus the raw seed, so the failures can be binned by position in
            // the surface window. Capped so a pathological run cannot grow it
            // without bound.
            let (uf, ul) = s.u_range();
            let (vf, vl) = s.v_range();
            let un = if ul > uf { (p2d_prev.x() - uf) / (ul - uf) } else { 0.0 };
            let vn = if vl > vf { (p2d_prev.y() - vf) / (vl - vf) } else { 0.0 };
            let kind = if bspline_behind(s).is_some() { 1u8 } else { 0u8 };
            if let Ok(mut v) = nv_time::FAILS.lock() {
                if v.len() < 20000 {
                    v.push((kind, 0, un, vn, p2d_prev.x(), p2d_prev.y()));
                }
            }
        }
    }
    // `cxx:1240`.
    let tg = std::time::Instant::now();
    let r = value_of_uv_with_gap_reuse(s, p3d, preci, state);
    if nv {
        nv_time::N_GENERAL.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        nv_time::add(&nv_time::T_GENERAL, tg);
    }
    if dbg2 {
        eprintln!("ZZ_VOU2 fallthrough -> ({:.17},{:.17})", r.0.x(), r.0.y());
    }
    r
}



