use super::*;

pub fn project_curve_on_surface_perform<'a>(
    curve: &'a dyn Curve,
    surf: &'a dyn Surface,
    first: f64,
    last: f64,
    preci: f64,
    tol_first: f64,
    tol_last: f64,
    cache: &mut crate::pcurve_full::projection_cache::ProjectorCache,
) -> Option<Arc<dyn Curve2d>> {
    let to = std::env::var_os("DOGS_PCCHECK_TIME").is_some() || crate::debug_flags::do_s_fix_time();
    let t_all = std::time::Instant::now();
    let mut acc = ProjTime::default();
    // `ShapeAnalysis_Surface::myExtPS` (`ShapeAnalysis_Surface.cxx:1327-1358`):
    // OCCT keeps one `ShapeAnalysis_Surface` per face, so the extrema grid built
    // for the first curve on that surface seeds every later one. `cache` carries
    // it between projections here; see `ProjectorCache::grid`. A curve that
    // never reached `Extrema_ExtPS` leaves `state.grid` empty, so the snapshot
    // taken above goes back to the cache instead of being dropped (OCCT keeps
    // `myInit` in `myExtPS` across curves either way).
    let mut state = ProjectorReuse::default();
    state.grid_snap = cache.grid.take();
    let out = project_curve_on_surface_inner(
        curve,
        surf,
        first,
        last,
        preci,
        tol_first,
        tol_last,
        cache,
        &mut state,
        to,
        &mut acc,
    );
    cache.grid = match state.grid.as_mut().and_then(|g| g.take_grid_snapshot()) {
        Some(snap) => Some(snap),
        None => state.grid_snap.take(),
    };
    if to {
        pj_report(t_all.elapsed().as_secs_f64(), &acc);
    }
    if to && t_all.elapsed().as_secs_f64() > 0.02 {
        eprintln!(
            "PCCHK-PROJ {:.3}s n={} prelog={:.3}s loop={:.3}s corr={:.3}s interp={:.3}s analytic={:.3}s invalid={:.3}s projlib={:.3}s hit={}",
            t_all.elapsed().as_secs_f64(),
            acc.n,
            acc.prolog,
            acc.sample,
            acc.corr,
            acc.interp,
            acc.analytic,
            acc.invalid,
            acc.projlib,
            acc.projlib_hit as u8
        );
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub(super) fn project_curve_on_surface_inner<'a>(
    curve: &'a dyn Curve,
    surf: &'a dyn Surface,
    first: f64,
    last: f64,
    preci: f64,
    tol_first: f64,
    tol_last: f64,
    cache: &mut crate::pcurve_full::projection_cache::ProjectorCache,
    state: &mut ProjectorReuse<'a>,
    to: bool,
    acc: &mut ProjTime,
) -> Option<Arc<dyn Curve2d>> {
    let t_start = std::time::Instant::now();
    cache.done4 = false;
    if !first.is_finite() || !last.is_finite() || last - first < 1e-15 {
        return None;
    }
    let ta = if to { Some(std::time::Instant::now()) } else { None };
    let ana = project_analytic(curve, surf);
    if to {
        acc.analytic = ta.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0);
    }
    if let Some(c2d) = ana {
        acc.analytic_hit = true;
        return Some(c2d);
    }
    // `Perform:cxx:738-748`: `isBSplineCurveInvalid` then `PerformByProjLib`.
    // A B-spline edge whose parameterization speed varies by more than 1500x
    // across its knot intervals is projected by `ProjLib_ProjectedCurve`
    // instead of the sampled approximation below, which is what produces the
    // degree-3 fit on a sliver face rather than the straight pcurve `getLine`
    // would accept.
    let tb = if to { Some(std::time::Instant::now()) } else { None };
    let invalid = is_bspline_curve_invalid(curve, first, last);
    if to {
        acc.invalid = tb.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0);
    }
    if invalid {
        let tp = std::time::Instant::now();
        let r = perform_by_projlib(curve, surf, first, last);
        if let Some(c2d) = r {
            if to {
                acc.projlib = tp.elapsed().as_secs_f64();
                acc.projlib_hit = true;
            }
            return Some(c2d);
        }
    }
    let n = generate_curve_point_count(curve, first, last);
    acc.n = n;
    let mut t_vals: Vec<f64> = (0..n)
        .map(|i| {
            if i == 0 {
                first
            } else if i + 1 == n {
                last
            } else {
                first + (last - first) * (i as f64) / ((n - 1) as f64)
            }
        })
        .collect();
    let mut pts3d: Vec<GpPnt> = t_vals.iter().map(|&t| curve.d0(t)).collect();

    // `approxPCurve` (`cxx:1106-1143`) tries the straight-pcurve shortcut
    // `getLine` before everything else (`cxx:1119`); a hit gives the exact
    // `Geom2d_Line` / 2-pole pcurve OCCT stores for an isoparametric edge and
    // refills `myCache` from its two endpoints (`cxx:1122-1142`).
    let mut gl = crate::pcurve_full::projection_cache::GetLineOut::default();
    let trace_gl = crate::debug_flags::iges_trace();
    if to {
        acc.prolog = t_start.elapsed().as_secs_f64();
    }
    let hit = crate::pcurve_full::projection_cache::line_pcurve_from_points(
        surf, &pts3d, &t_vals, preci, cache, state, &mut gl,
    );
    if to {
        acc.getline = t_start.elapsed().as_secs_f64() - acc.prolog;
    }
    if trace_gl {
        let a = &pts3d[0];
        let b = &pts3d[pts3d.len() - 1];
        eprintln!(
            "TRACE getLine kind={:?} n={} cache_n={} hit={} is_recompute={} from_cache={} lin2d={} np2={} curve=({},{},{})-({},{},{}) probes=({:.4},{:.4})({:.4},{:.4})({:.4},{:.4})({:.4},{:.4})",
            classify_surface_kind(surf),
            pts3d.len(),
            cache.len(),
            hit.is_some(),
            gl.is_recompute,
            gl.is_from_cache,
            hit.as_ref().map_or(false, |c| c.gp_lin2d().is_some()),
            hit.as_ref().map_or(0, |c| c.bspline_poles2d().map_or(0, |(p, _)| p.len())),
            a.x(), a.y(), a.z(),
            b.x(), b.y(), b.z(),
            gl.probes2d[0].x(), gl.probes2d[0].y(),
            gl.probes2d[1].x(), gl.probes2d[1].y(),
            gl.probes2d[2].x(), gl.probes2d[2].y(),
            gl.probes2d[3].x(), gl.probes2d[3].y(),
        );
        // Cache census at the moment `getLine` ran: `cxx:946-961` only takes the
        // `NextValueOfUV` arm when one of these `first` points is within `tol2`
        // of a probe, so the contents decide `from_cache`.
        let probe0 = pts3d[0];
        let probe3 = pts3d[pts3d.len() - 1];
        for j in 0..cache.len() {
            let c = cache.get(j);
            eprintln!(
                "TRACE getLineCache j={} p3d=({:.12},{:.12},{:.12}) uv=({:.12},{:.12}) d0={:.6e} d3={:.6e}",
                j,
                c.first.x(), c.first.y(), c.first.z(),
                c.second.x(), c.second.y(),
                c.first.distance(&probe0),
                c.first.distance(&probe3),
            );
        }
    }
    if let Some(c2d) = hit {
        let change_cycle = cache.change_cycle(&pts3d[0], &pts3d[pts3d.len() - 1]);
        cache.store(
            (&pts3d[0], &gl.first2d),
            (&pts3d[pts3d.len() - 1], &gl.last2d),
            change_cycle,
        );
        return Some(c2d);
    }

    // `approxPCurve` (`cxx:1147-1287`): the isoparametric test and its pre-block.
    // `cxx:1153-1157`: `isAnalytic` is false only for the exact dynamic types
    // `Geom_BezierSurface` / `Geom_BSplineSurface`. `DynamicType()`, not
    // `IsKind`, is what OCCT tests, so a `Geom_RectangularTrimmedSurface`
    // wrapping either patch stays analytic.
    let is_analytic = !(surf.is_bspline_surface() || surf.is_bezier_surface());
    let (uf, ul) = surf.u_range();
    let (vf, vl) = surf.v_range();
    let mut iso_out = IsoParamOut::new(n);
    let t_iso = std::time::Instant::now();
    let iso_param = is_an_isoparametric(surf, &pts3d, &t_vals, &mut iso_out);
    if crate::debug_flags::iges_trace() {
        // `cxx:1164-1168` zero-initialises `pout`, so an unset interior parameter
        // and `isoValue == 0` both print as `0`. This line tells an iso-pinned
        // sample apart from a real projection answer.
        eprintln!(
            "TRACE getLineIso n={} iso={} typeU={} par2d3d={} p1iso={} p2iso={} v1=({:.9},{:.9}) v2=({:.9},{:.9}) t1={:.9} t2={:.9} pout0={:.9} pout1={:.9} poutlast={:.9} nout={}",
            n,
            iso_param as u8,
            iso_out.is_type_u as u8,
            iso_out.iso_par2d3d as u8,
            iso_out.p1_on_iso as u8,
            iso_out.p2_on_iso as u8,
            iso_out.value_p1.x(), iso_out.value_p1.y(),
            iso_out.value_p2.x(), iso_out.value_p2.y(),
            iso_out.t1, iso_out.t2,
            iso_out.params_out.first().copied().unwrap_or(0.0),
            iso_out.params_out.get(1).copied().unwrap_or(0.0),
            iso_out.params_out.last().copied().unwrap_or(0.0),
            iso_out.params_out.len(),
        );
    }
    if to {
        acc.iso_test = t_iso.elapsed().as_secs_f64();
    }
    let mut iso_value = 0.0f64;
    let mut iso_par1 = 0.0f64;
    let mut iso_par2 = 0.0f64;
    let mut value_p1 = iso_out.value_p1;
    let mut value_p2 = iso_out.value_p2;
    let iso_closed;
    if iso_param {
        // `cxx:1190-1209`.
        let (parf, parl) = if iso_out.is_type_u {
            iso_value = value_p1.x();
            iso_par1 = value_p1.y();
            iso_par2 = value_p2.y();
            iso_closed = sa_is_v_closed(surf, preci);
            (vf, vl)
        } else {
            iso_value = value_p1.y();
            iso_par1 = value_p1.x();
            iso_par2 = value_p2.x();
            iso_closed = sa_is_u_closed(surf, preci);
            (uf, ul)
        };
        if !iso_out.iso_par2d3d && !is_analytic {
            // `cxx:1210-1244`: only for a non-analytic surface whose samples
            // are not already the iso points. OCCT computes `Cf` / `Cl` from
            // `cIso` here but never uses them (`cxx:1211-1222` is dead), so the
            // port omits that read.
            let tdeb = iso_out.params_out[1];
            if iso_closed && (iso_par1 == parf || iso_par1 == parl) {
                // `cxx:1224-1244`.
                if (tdeb - parf).abs() < (tdeb - parl).abs() {
                    iso_par1 = parf;
                } else {
                    iso_par1 = parl;
                }
                if iso_out.is_type_u {
                    value_p1.set_y(iso_par1);
                } else {
                    value_p1.set_x(iso_par1);
                }
            }
            if iso_closed && (iso_par2 == parf || iso_par2 == parl) {
                // `cxx:1245-1265`.
                let tfin = iso_out.params_out[n - 2];
                if (tfin - parf).abs() < (tfin - parl).abs() {
                    iso_par2 = parf;
                } else {
                    iso_par2 = parl;
                }
                if iso_out.is_type_u {
                    value_p2.set_y(iso_par2);
                } else {
                    value_p2.set_x(iso_par2);
                }
            }
            if !iso_closed {
                // `cxx:1267-1285`: swap the ends when the outer end is farther
                // from its sample.
                let tfin = iso_out.params_out[n - 2];
                if (tdeb - iso_par1).abs() > (tdeb - iso_par2).abs()
                    && (tfin - iso_par2).abs() > (tfin - iso_par1).abs()
                {
                    std::mem::swap(&mut value_p1, &mut value_p2);
                    if iso_out.is_type_u {
                        iso_value = value_p1.x();
                        iso_par1 = value_p1.y();
                        iso_par2 = value_p2.y();
                    } else {
                        iso_value = value_p1.y();
                        iso_par1 = value_p1.x();
                        iso_par2 = value_p2.x();
                    }
                }
            }
        }
    }

    // `approxPCurve` (`ShapeConstruct_ProjectCurveOnSurface.cxx:1290-1465`): the
    // point-sampling loop. Every interior sample is projected by
    // `NextValueOfUV` walking from the previous parameter point (`cxx:1432`)
    // instead of by an independent global projection. The two endpoints keep the
    // projections `getLine` left in `thePoints2d` (`cxx:1388-1399`) unless
    // `getLine` reported a fixed period jump (`cxx:1401-1424`), in which case
    // they are re-projected from `myCache` or globally. The `isoParam` arms
    // (`cxx:1317-1375`) and the `p1OnIso` / `p2OnIso` endpoint overrides
    // (`cxx:1379-1385`) come from `isAnIsoparametric`, ported above.
    //
    // `needResolveUJump` / `needResolveVJump` (`cxx:1436-1451`) ARE ported here
    // and consumed by `resolve_closed_surface_period_jump` (`cxx:1504`,
    // `cxx:1596-1598`).
    //
    // `cxx:1291`: the running seed tolerance, `myPreci` before the first sample.
    let mut gap = preci;
    // `cxx:1290-1291`: `Up` / `Vp` are the unrestricted surface bounds'
    // widths (`cxx:1160-1161`).
    let up = ul - uf;
    let vp = vl - vf;
    // `cxx:1296-1304`: the sample order reverses when the incoming cache is
    // anchored on the LAST point of this curve.
    let change_cycle_val = cache.change_cycle(&pts3d[0], &pts3d[n - 1]);
    let mut is_from_cache = false;
    let mut saved_point = GpPnt2d::zero();
    let mut pts: Vec<GpPnt2d> = vec![GpPnt2d::zero(); n];
    // `cxx:1020-1021`: `getLine` wrote `thePoints2d(1)` / `thePoints2d(aNb)`
    // before it failed; the `!isRecompute` endpoint arm reads them back.
    pts[0] = gl.first2d;
    pts[n - 1] = gl.last2d;
    // `cxx:1466-1467`: the singularities of the surface. OCCT triggers
    // `ComputeSingularities` lazily from `NbSingularities(myPreci)` inside the
    // loop below (`ShapeAnalysis_Surface.cxx:305-309`) and again at `cxx:1469`;
    // it is a pure function of the surface and its bounds, so it is computed
    // once here and shared by the latch, `correct_degenerated_points` and
    // `resolve_closed_surface_period_jump`.
    let singularities = crate::pcurve_full::singularities::compute_singularities(surf);
    // `cxx:1436-1451`: the jump latch only applies to a `Geom_BSplineSurface`
    // (`theSurf->GetType()`). The type is a property of `surf`, so it is read
    // once here instead of per interior sample.
    let surf_is_bspline = crate::geom_bnd_lib_surface3d::surface_kind(surf)
        == crate::geom_bnd_lib_surface3d::GeomAbsSurfaceType::BSplineSurface;
    // `cxx:1308-1310` `p2d`: loop-carried. OCCT leaves it uninitialized, but
    // every first-iteration arm assigns it before use.
    let mut p2d = GpPnt2d::zero();
    // `cxx:1308-1311`: the lattice of the jump test below.
    let mut need_resolve_u_jump = false;
    let mut need_resolve_v_jump = false;
    let mut prev_p3d = GpPnt::zero();
    let mut prev_p2d = GpPnt2d::zero();
    // `ShapeAnalysis_Surface::myExtPS` (`ShapeAnalysis_Surface.cxx:1350-1358`):
    // one `Extrema_ExtPS` for the whole surface, initialized once, so
    // `Extrema_GenExtPS::BuildGrid`'s `myInit` grid (`cxx:531-536`) is built
    // once per projected curve instead of once per sample, and reused across
    // curves of the same surface through the caller's `state`. The same state
    // carries `myIsoUF`..`myBndVL` (`cxx:612-623`, `:1898-1922`), the four
    // bound isos and their boxes that `UVFromIso` rebuilds per sample
    // otherwise (`cxx:1542`).
    let t_loop = std::time::Instant::now();
    for ii in 1..=n {
        // `cxx:1313`: the sample order may be reversed.
        let pnt_index = if change_cycle_val { n - ii + 1 } else { ii };
        let p3d = pts3d[pnt_index - 1];
        if iso_param {
            // `cxx:1317-1375`: the isoparametric arms.
            let mut t_par = 0.0f64;
            if iso_out.iso_par2d3d {
                // `cxx:1319-1328`.
                t_par = if iso_par2 > iso_par1 {
                    t_vals[pnt_index - 1]
                } else {
                    iso_out.t1 + iso_out.t2 - t_vals[pnt_index - 1]
                };
            } else if !is_analytic {
                // `cxx:1330-1346`: the projected iso parameters `pout`.
                t_par = if pnt_index == 1 {
                    iso_par1
                } else if pnt_index == n {
                    iso_par2
                } else {
                    iso_out.params_out[pnt_index - 1]
                };
            }
            if !iso_out.iso_par2d3d && is_analytic {
                // `cxx:1347-1362`: an analytic surface whose samples are not
                // already the iso points still projects by `NextValueOfUV`;
                // only the two ends take the iso values.
                if pnt_index == 1 {
                    p2d = value_p1;
                } else if pnt_index == n {
                    p2d = value_p2;
                } else {
                    let (q, g) = next_value_of_uv_reuse(
                        surf,
                        &p2d,
                        &p3d,
                        preci,
                        occt_core::precision::CONFUSION + 1000.0 * gap,
                        state,
                    );
                    p2d = q;
                    gap = g;
                }
            } else if iso_out.is_type_u {
                // `cxx:1364-1376`.
                p2d = GpPnt2d::new(iso_value, t_par);
            } else {
                p2d = GpPnt2d::new(t_par, iso_value);
            }
        } else if pnt_index == 1 && iso_out.p1_on_iso {
            // `cxx:1379-1381`: endpoint override from `isAnIsoparametric`,
            // which can be set even when `isoParam` is false.
            p2d = value_p1;
        } else if pnt_index == n && iso_out.p2_on_iso {
            // `cxx:1382-1384`.
            p2d = value_p2;
        } else if pnt_index == 1 || pnt_index == n {
            if !gl.is_recompute {
                // `cxx:1388-1399`: no period jump among the `getLine` probes, so
                // the endpoint keeps the seeded-Newton projection there.
                p2d = pts[pnt_index - 1];
                gap = gl.last_gap;
                if pnt_index == 1 {
                    is_from_cache = gl.is_from_cache;
                    saved_point = p2d;
                }
                continue;
            }
            // `cxx:1401-1424`: a period jump was fixed, so re-project the
            // endpoint from `myCache` (walking Newton) or, without a cache hit,
            // globally.
            match cache.find(&p3d, preci * preci) {
                Some(cache_pnt) => {
                    let (q, g) = next_value_of_uv_reuse(
                        surf,
                        &cache_pnt.second,
                        &p3d,
                        preci,
                        occt_core::precision::CONFUSION + gap,
                        state,
                    );
                    p2d = q;
                    gap = g;
                    if pnt_index == 1 {
                        is_from_cache = true;
                        saved_point = cache_pnt.second;
                    }
                }
                None => {
                    let (q, g) = value_of_uv_with_gap_reuse(surf, &p3d, preci, state);
                    p2d = q;
                    gap = g;
                }
            }
        } else {
            // `cxx:1432`: the interior sample walks from the previous one.
            let (q, g) = next_value_of_uv_reuse(
                surf,
                &p2d,
                &p3d,
                preci,
                occt_core::precision::CONFUSION + 1000.0 * gap,
                state,
            );
            p2d = q;
            gap = g;
        }
        pts[pnt_index - 1] = p2d;
        // `cxx:1436-1451`: `needResolveUJump` / `needResolveVJump`. A sample
        // whose U (V) parameter moved a full period while its 3D point stayed
        // within `myPreci` of the previous one is a seam crossing the point-wise
        // projection resolved the wrong way; the flags widen the consumers below
        // (`cxx:1504`, `cxx:1596-1598`) from "the surface is closed" to "this
        // pcurve jumped a period". Only an interior sample of a longer sequence
        // (`theNbPnt > 23`, `ii > 2`, `ii < theNbPnt`) that lands on a
        // `Geom_BSplineSurface` with a singularity and is not already
        // U(V)-closed qualifies.
        if n > 23 && ii > 2 && ii < n {
            if surf_is_bspline
                && prev_p3d.distance(&p3d) < preci
                && crate::pcurve_full::singularities::nb_singularities(&singularities, preci) > 0
            {
                if (p2d.x() - prev_p2d.x()).abs() > 0.95 * up
                    && !sa_is_u_closed(surf, preci)
                {
                    need_resolve_u_jump = true;
                }
                if (p2d.y() - prev_p2d.y()).abs() > 0.95 * vp
                    && !sa_is_v_closed(surf, preci)
                {
                    need_resolve_v_jump = true;
                }
            }
        }
        // `cxx:1452-1453`.
        prev_p3d = p3d;
        prev_p2d = p2d;
        // `cxx:1455-1463`: the seed for the next sample is the linear
        // extrapolation of this sample against the previously stored one.
        if ii > 1 {
            let base = if change_cycle_val {
                pts[pnt_index]
            } else {
                pts[pnt_index - 2]
            };
            p2d = GpPnt2d::new(2.0 * p2d.x() - base.x(), 2.0 * p2d.y() - base.y());
        }
    }
    if to {
        acc.sample = t_loop.elapsed().as_secs_f64();
    }
    let t_corr0 = std::time::Instant::now();
    // `approxPCurve` (`cxx:1466-1470`): the singularities of the surface
    // (`ShapeAnalysis_Surface::ComputeSingularities`) feed both the
    // degenerate-point projection of the sampled pcurve and the singularity
    // loop that corrects its ends. The degenerate-point projection is guarded
    // by `if (!isoPar2d3d)` at
    // `ShapeConstruct_ProjectCurveOnSurface.cxx:1467`.
    if !iso_out.iso_par2d3d {
        crate::pcurve_full::singularities::correct_degenerated_points(
            surf,
            curve,
            &singularities,
            preci,
            tol_first,
            tol_last,
            &pts3d,
            &t_vals,
            &mut pts,
        );
    }
    // `approxPCurve` (`cxx:1499-1890`): before any curve is built, remove the
    // full-period jumps that the point-wise projection left in the sampled UV
    // sequence of a closed surface, then run "Handle AdjustOverDegen".
    cache.done4 = resolve_closed_surface_period_jump(
        surf,
        curve,
        &singularities,
        preci,
        need_resolve_u_jump,
        need_resolve_v_jump,
        is_from_cache,
        saved_point,
        cache.adjust_over_degen_off,
        &mut t_vals,
        &mut pts3d,
        &mut pts,
    );
    if to {
        acc.corr = t_corr0.elapsed().as_secs_f64();
    }
    // `Perform:cxx:771`: `theC2D = interpolatePCurve(aNbPini, aPoints2d, aParams)`,
    // the single other source of `theC2D` besides `getLine`. A `None` result is
    // OCCT's null `theC2D` (`cxx:773`, `ShapeExtend_FAIL1`).
    let t_interp0 = std::time::Instant::now();
    let c2d = crate::pcurve_full::projection_cache::interpolate_pcurve(&pts, &t_vals, preci)?;
    if to {
        acc.interp = t_interp0.elapsed().as_secs_f64();
    }
    // `cxx:1892-1903`: `myCache` is refilled from the pcurve just built, so the
    // next pcurve on this surface is projected from these endpoints.
    let change_cycle = cache.change_cycle(&pts3d[0], &pts3d[pts3d.len() - 1]);
    cache.store(
        (&pts3d[0], &pts[0]),
        (&pts3d[pts3d.len() - 1], &pts[pts.len() - 1]),
        change_cycle,
    );
    Some(c2d)
}
