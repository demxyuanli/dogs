use super::prelude::*;
use super::*;

/// Debug probe: flag a COS range write whose first parameter is `pi/6` plus a
/// whole number of periods (a3n00 Edge 3 on the 169.646 cylinder face). Gated
/// by `OCC_PCRANGE_TAG`.
pub(crate) fn tag_rep_range_shift(who: &str, s: &TopoShape, first: f64, last: f64) {
    if !crate::debug_flags::occ_pcrange_tag() {
        return;
    }
    const TWO_PI: f64 = std::f64::consts::TAU;
    let off = (first - std::f64::consts::FRAC_PI_6).rem_euclid(TWO_PI);
    let shifted = off < 1e-9 || (TWO_PI - off) < 1e-9;
    if !shifted || (first - std::f64::consts::FRAC_PI_6).abs() < 1e-9 {
        return;
    }
    eprintln!(
        "PCRANGE-REP {who} edge={:p} first={first:.17e} last={last:.17e}\n{}",
        std::sync::Arc::as_ptr(&s.tshape),
        std::backtrace::Backtrace::force_capture()
    );
}

use occt_core::elib::{clib, slib};
use occt_core::gp::{GpCirc, GpPnt, GpVec};
use occt_core::precision::{ANGULAR, CONFUSION, PCONFUSION, Precision};
use occt_geom::Surface;
use occt_geom::curve::Curve;
use occt_geom2d::curve::Curve2d;


use crate::boptools_2d::{curve_on_surface_oriented, replace_pcurve};
use crate::brep_surface::SurfaceKind;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::pcurve_full::classify_surface_kind;
use crate::topo_tools::{edge_vertices, edges_of_wire, is_same};

/// When the 3D range is a proper subset of the pcurve geometry domain, set
/// the COS representation back to that domain so `FixEdgeCurves` sees
/// `First != fp2d` and `TempSameRange` remaps (`ShapeFix_Wire.cxx:967-971`).
pub fn restore_pcurve_geom_range(wire: &Wire, face: &Face) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    for e in edges_of_wire(wire) {
        let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) else {
            continue;
        };
        if pc.is_periodic() {
            continue;
        }
        let (cf, cl) = (pc.first_parameter(), pc.last_parameter());
        if !cf.is_finite() || !cl.is_finite() {
            continue;
        }
        let (first, last) = BRepTool::edge_parameters(&e);
        if !first.is_finite() || !last.is_finite() {
            continue;
        }
        if first + PCONFUSION < cf || last > cl + PCONFUSION {
            continue;
        }
        if (first - cf).abs() <= PCONFUSION && (last - cl).abs() <= PCONFUSION {
            continue;
        }
        if last - first <= PCONFUSION {
            continue;
        }
        reg.set_pcurve_range(&e.0, face_key, cf, cl);
    }
}

/// `TranslateEdgeLoop.cxx:844-868`: `ShapeFix_EdgeProjAux::Compute` then
/// `B.Range(edge, face, First, Last)` or `RemovePCurve`.
pub fn project_wire_pcurve_ranges(wire: &Wire, face: &Face, preci: f64) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    // `TranslateEdgeLoop.cxx:844`: EdgeProjAux runs only when
    // `!aTool.ComputePCurve()`. That flag becomes true if any loop edge
    // lacked a STEP pcurve (`cxx:570/590/670/681`).
    //
    // The order relative to `CheckPCurves` matters: `cxx:844-868` writes the
    // projected window into the pcurve range *before* `cxx:875`'s
    // `XSAlgo_ShapeProcessor::CheckPCurve` runs. See
    // `step/read_topology/translate_face.rs::resolve_face`.
    if edges_of_wire(wire)
        .iter()
        .any(|e| curve_on_surface_oriented(e, face, false).is_none())
    {
        return;
    }
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    for e in edges_of_wire(wire) {
        match edge_proj_aux_compute(&e, face, preci) {
            Some((first, last, need_rev)) if (first - last).abs() >= PCONFUSION => {
                // `TranslateEdgeLoop.cxx:853-859`: whenever `IsFirstDone` and
                // `IsLastDone` and the window is non-degenerate, the loop
                // writes `B.Range(edge, Face, FirstParam, LastParam)` — the
                // pcurve range only (`BRep_Builder.hxx:311-315`); the 3d range
                // of the edge is untouched. The window is written verbatim
                // even when it sits a whole period away from the 3d range
                // (Torus V-seam: Init2d `(-pi,pi)` vs 3d `(pi,3pi)`): OCCT does
                // the same, and the resulting counts match `data/occ-torus.obj`
                // exactly (1369/2592), plus linkrods 3474/5025 vs occ 3494/5078
                // (was 4313/6386 before this write) and Shape-2 3091/4764 vs occ
                // 3098/4778 (was 2815/4034).
                //
                // `ShapeFix_EdgeProjAux.cxx:455-457` and `UpdateParam2d`'s
                // `ReversedParameter` arm (`cxx:679-683`) reverse the shared
                // pcurve handle in place (`theCurve2d->Reverse()`), so every
                // later consumer sees the reversed curve: `CheckPCurve`'s
                // `TempSameRange` then shifts it by a whole period against the
                // 3d range and reports the deviation that triggers
                // `FixAddPCurve` (`XSAlgo_ShapeProcessor.cxx:449`). Without the
                // reverse the same chain sees a same-sense line, the deviation
                // stays at 1e-7 and the reproject arm never fires (top.step
                // Face 321: OCCT ends with V = 1.5707963267948823 from
                // `FixAddPCurve`, the unreversed line keeps V = pi/2 and moves
                // the face V-min across the pi/2 octant).
                if need_rev && !crate::debug_flags::pcrev_skip() {
                    if crate::debug_flags::pcrev() {
                        if let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) {
                            eprintln!(
                                "PCREV edge={:p} id={} lin={} circ={} bsp={} cf={cf:.9} cl={cl:.9} -> ({first:.9},{last:.9})",
                                std::sync::Arc::as_ptr(&e.0.tshape),
                                e.0.tshape.read().unwrap().id,
                                pc.is_geom2d_line(),
                                pc.is_geom2d_circle(),
                                pc.is_bspline2d(),
                                cf = pc.first_parameter(),
                                cl = pc.last_parameter(),
                            );
                        }
                    }
                    if let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) {
                        crate::boptools_2d::replace_pcurve(
                            &e,
                            face,
                            std::sync::Arc::from(pc.reversed()),
                        );
                    }
                }
                reg.set_pcurve_range(&e.0, face_key, first, last);
            }
            Some(_) => {}
            None => {
                let has_pc = curve_on_surface_oriented(&e, face, false).is_some();
                if has_pc {
                    reg.remove_pcurves_on_surface(&e.0, &face.0);
                }
            }
        }
    }
}

/// `TranslateEdgeLoop.cxx:175` `XSAlgo_ShapeProcessor::CheckPCurve` per edge.
pub fn check_pcurves_xsalgo(wire: &Wire, face: &Face, preci: f64) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    let edges = edges_of_wire(wire);
    let seams = super::wire_fix::seam_flags(&edges);
    for (i, e) in edges.iter().enumerate() {
        let _ = edge_pcurve_check(e, face, preci, seams[i]);
    }
}

/// `ShapeFix_EdgeProjAux::Compute` (`cxx:76-103`) via `Init2d`.
pub fn edge_proj_aux_params(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64)> {
    let (u1, u2, _) = edge_proj_aux_compute(edge, face, preci)?;
    Some((u1, u2))
}

/// Returns `(first, last, need_reverse)`. Reverse is not applied here; the
/// caller applies `replace_pcurve` only when accepting the Init2d window.
fn edge_proj_aux_compute(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    edge_proj_aux_compute_inner(edge, face, preci)
}

fn edge_proj_aux_compute_inner(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    let (u1, u2, need_rev) = init2d(edge, face, preci)?;
    if u1 >= u2 {
        Some((u2, u1, need_rev))
    } else {
        Some((u1, u2, need_rev))
    }
}

fn is_geom2d_line(c: &dyn Curve2d) -> bool {
    !c.first_parameter().is_finite()
        && !c.last_parameter().is_finite()
        && c.d2(0.0).2.square_magnitude() < 1e-30
}

fn reverse_circ_dir(circ: &mut GpCirc) {
    let mut ax = circ.position();
    ax.set_direction(ax.direction().reversed());
    circ.set_position(&ax);
}

/// `Adaptor3d_CurveOnSurface::EvalKPart` (`cxx:1579-1728`) when the pcurve
/// is a 2d line on a sphere / cylinder / torus iso.
fn cons_circle(pc: &dyn Curve2d, surf: &dyn Surface) -> Option<GpCirc> {
    if !is_geom2d_line(pc) {
        return None;
    }
    let loc = pc.d0(0.0);
    let dir = pc.d1(0.0).1;
    let (dx, dy) = (dir.x(), dir.y());
    if dy.abs() <= ANGULAR && dx.abs() > ANGULAR {
        let v = loc.y();
        let (mut circ, zaxis) = if let Some(t) = surf.gp_torus() {
            (
                slib::torus_v_iso(t.position(), t.major_radius(), t.minor_radius(), v),
                t.position().axis().clone(),
            )
        } else if let Some(s) = surf.gp_sphere() {
            (
                slib::sphere_v_iso(s.position(), s.radius(), v),
                s.position().axis().clone(),
            )
        } else if let Some(c) = surf.gp_cylinder() {
            (
                slib::cylinder_v_iso(&c.position(), c.radius(), v),
                c.position().axis().clone(),
            )
        } else {
            return None;
        };
        circ.rotate(&zaxis, loc.x());
        if dx < 0.0 {
            reverse_circ_dir(&mut circ);
        }
        Some(circ)
    } else if dx.abs() <= ANGULAR && dy.abs() > ANGULAR {
        if let Some(t) = surf.gp_torus() {
            let mut circ =
                slib::torus_u_iso(t.position(), t.major_radius(), t.minor_radius(), loc.x());
            let axis = circ.position().axis().clone();
            circ.rotate(&axis, loc.y());
            if dy < 0.0 {
                reverse_circ_dir(&mut circ);
            }
            Some(circ)
        } else if let Some(s) = surf.gp_sphere() {
            let mut circ = slib::sphere_u_iso(s.position(), s.radius(), 0.0);
            let yrev = s
                .position()
                .x_direction()
                .crossed(&s.position().direction())
                .ok()?;
            let axe_y = occt_core::gp::GpAx1::new(s.position().location(), yrev);
            circ.rotate(&axe_y, loc.y());
            circ.rotate(s.position().axis(), loc.x());
            if dy < 0.0 {
                reverse_circ_dir(&mut circ);
            }
            Some(circ)
        } else {
            None
        }
    } else {
        None
    }
}

/// `Geom2d_Curve::ReversedParameter` (`Geom2d_Curve.hxx`; the concrete
/// overrides are `FirstParameter() + LastParameter() - U`, e.g.
/// `Geom2d_Circle::ReversedParameter`). Shared with
/// `ShapeFix_Wire::CopyReversePcurves` (`ShapeFix_Wire.cxx:4154-4156`).
pub(super) fn reversed_parameter(c: &dyn Curve2d, u: f64) -> f64 {
    let (cf, cl) = (c.first_parameter(), c.last_parameter());
    if cf.is_finite() && cl.is_finite() {
        cf + cl - u
    } else {
        -u
    }
}

fn cut_infinite_line(c: &dyn Curve2d, surf: &dyn Surface) -> (f64, f64, bool, bool) {
    let (mut uf, mut ul) = surf.u_range();
    let (mut vf, mut vl) = surf.v_range();
    // `ShapeFix_EdgeProjAux.cxx:281-296`: clamp to +/-23 (`ln(1e10)`) when the
    // basis is a hyperbola. `Curve::gp_hyperbola` is the `GeomAbs_Hyperbola`
    // query (`Adaptor3d_Curve::GetType`).
    if surf.is_surface_of_linear_extrusion() {
        // `cxx:281-288`: extrusion — clamp U.
        if let Some(basis) = surf.extrusion_basis_curve() {
            if basis.gp_hyperbola().is_some() {
                uf = uf.max(-23.0);
                ul = ul.min(23.0);
            }
        }
    }
    if surf.is_surface_of_revolution() {
        // `cxx:289-296`: revolution — clamp V.
        if let Some(basis) = surf.revolution_basis_curve() {
            if basis.gp_hyperbola().is_some() {
                vf = vf.max(-23.0);
                vl = vl.min(23.0);
            }
        }
    }
    let pnt = c.d0(0.0);
    let dir = c.d1(0.0).1;
    let dx = dir.x();
    let dy = dir.y();
    let mut par_u = false;
    let mut par_v = false;
    if uf.is_finite() && ul.is_finite() && vf.is_finite() && vl.is_finite() {
        let (cfi, cli) = if dy == 0.0 && dx != 0.0 {
            par_u = true;
            ((uf - pnt.x()) / dx, (ul - pnt.x()) / dx)
        } else if dx == 0.0 && dy != 0.0 {
            par_v = true;
            ((vf - pnt.y()) / dy, (vl - pnt.y()) / dy)
        } else if dx != 0.0 && dy != 0.0 {
            let xfi = (uf - pnt.x()) / dx;
            let xli = (ul - pnt.x()) / dx;
            let yfi = (vf - pnt.y()) / dy;
            let yli = (vl - pnt.y()) / dy;
            if dx * dy > 0.0 {
                (
                    if (xli - xfi).abs() < (xli - yfi).abs() {
                        xfi
                    } else {
                        yfi
                    },
                    if (xfi - xli).abs() < (xfi - yli).abs() {
                        xli
                    } else {
                        yli
                    },
                )
            } else {
                (
                    if (xli - xfi).abs() < (xli - yli).abs() {
                        xfi
                    } else {
                        yli
                    },
                    if (yli - xli).abs() < (yli - yfi).abs() {
                        xli
                    } else {
                        yfi
                    },
                )
            }
        } else {
            return (-10000.0, 10000.0, false, false);
        };
        return if cfi < cli {
            (cfi, cli, par_u, par_v)
        } else {
            (cli, cfi, par_u, par_v)
        };
    }
    if uf.is_finite() && ul.is_finite() {
        if dx != 0.0 {
            if dy == 0.0 {
                par_u = true;
            }
            let cfi = (uf - pnt.x()) / dx;
            let cli = (ul - pnt.x()) / dx;
            return if cfi < cli {
                (cfi, cli, par_u, par_v)
            } else {
                (cli, cfi, par_u, par_v)
            };
        }
        return (-10000.0, 10000.0, par_u, par_v);
    }
    (-10000.0, 10000.0, par_u, par_v)
}

fn cons_d0(pc: &dyn Curve2d, surf: &dyn Surface, t: f64) -> GpPnt {
    let uv = pc.d0(t);
    surf.d0(uv.x(), uv.y())
}

/// `ShapeAnalysis_Curve::Project` on `Adaptor3d_CurveOnSurface` with
/// `AdjustToEnds=false` (`ShapeAnalysis_Curve.cxx:205-261`).
fn project_cons(
    pc: &Arc<dyn Curve2d>,
    surf: &Arc<dyn Surface>,
    pt: &GpPnt,
    cf: f64,
    cl: f64,
    preci: f64,
) -> Option<(f64, f64)> {
    if !cf.is_finite() || !cl.is_finite() {
        return project_act(pc, surf, pt, cf, cl, preci);
    }
    let low = cons_d0(pc.as_ref(), surf.as_ref(), cf);
    let high = cons_d0(pc.as_ref(), surf.as_ref(), cl);
    let dl = low.distance(pt);
    let dh = high.distance(pt);
    if dl <= CONFUSION {
        return Some((cf, dl));
    }
    if dh <= CONFUSION {
        return Some((cl, dh));
    }
    let (param, dist) = project_act(pc, surf, pt, cf, cl, preci)?;
    if dist < dl + CONFUSION && dist < dh + CONFUSION {
        return Some((param, dist));
    }
    if dl < dh {
        Some((cf, dl))
    } else {
        Some((cl, dh))
    }
}

/// `ShapeAnalysis_Curve::ProjectOnSegments` (`ShapeAnalysis_Curve.cxx:81-122`):
/// scan `theSegmentCount + 1` samples of `[start, end]`, keep the closest, and
/// narrow the window to the segment around it.
fn project_on_segments(
    cons: &dyn Curve,
    pt: &GpPnt,
    segment_count: usize,
    start: &mut f64,
    end: &mut f64,
    proj_dist: &mut f64,
    proj_point: &mut GpPnt,
    proj_param: &mut f64,
) {
    if segment_count == 0 {
        return;
    }
    let step = (*end - *start) / segment_count as f64;
    let mut min_sq = *proj_dist * *proj_dist;
    let mut changed = false;
    for i in 0..=segment_count {
        let t = *start + step * i as f64;
        let q = cons.d0(t);
        let sq = q.square_distance(pt);
        if sq < min_sq {
            min_sq = sq;
            *proj_point = q;
            *proj_param = t;
            changed = true;
        }
    }
    if changed {
        *proj_dist = min_sq.sqrt();
    }
    *end = end.min(*proj_param + step);
    *start = start.max(*proj_param - step);
}

/// `ShapeAnalysis_Curve::ProjectAct` (`ShapeAnalysis_Curve.cxx:265-497`): the
/// `Extrema_ExtPC` minimum on the curve-on-surface, then the analytic arms and
/// the `ProjectOnSegments` / `Extrema_LocateExtPC` ladder of the generic arm.
fn project_act(
    pc: &Arc<dyn Curve2d>,
    surf: &Arc<dyn Surface>,
    pt: &GpPnt,
    cf: f64,
    cl: f64,
    preci: f64,
) -> Option<(f64, f64)> {
    let cons = occt_geom::curve_on_surface::CurveOnSurface::new(pc.clone(), surf.clone());
    let (u_min, u_max) = (cf, cl);
    // `cxx:280-303`: keep the smallest `IsMin` solution of `Extrema_ExtPC`.
    let mut param = 0.0;
    let mut proj = GpPnt::zero();
    let mut ok = false;
    let mut best_sq = f64::INFINITY;
    for s in occt_geom::extrema_pc::extrema_ext_pc_range(&cons, pt, u_min, u_max) {
        if !s.is_min {
            continue;
        }
        if s.sq_dist < best_sq {
            best_sq = s.sq_dist;
            param = s.u;
            proj = s.point;
            ok = true;
        }
    }
    // `cxx:315-325`: the values kept when the projection is not successful.
    let computed_param = param;
    let computed_proj = proj;
    let mut is_closed_curve = false;
    let mut period = 0.0;
    let mut proj_dist = f64::INFINITY;
    let mut mod_min = f64::INFINITY;
    let mut have_old = false;
    let mut old_param = 0.0;
    let mut old_proj = GpPnt::zero();
    // `cxx:327-345`.
    if ok {
        have_old = true;
        old_proj = proj;
        old_param = param;
        proj_dist = proj.distance(pt);
        mod_min = proj_dist;
        if proj_dist > preci {
            ok = false;
        }
        if cons.is_closed() {
            is_closed_curve = true;
            period = u_max - u_min;
        }
    }
    if !ok {
        // `cxx:351`: "Generally speaking, we try to ALWAYS return a result
        // that's NOT EVEN GOOD."
        param = 0.0;
        if let Some(circ) = cons.gp_circ() {
            // `cxx:357-374`.
            proj = circ.position().location();
            if circ.radius() <= occt_core::precision::REAL_SMALL
                || pt.square_distance(&proj) <= occt_core::precision::REAL_SMALL
            {
                param = u_min;
                let x_axis = circ.x_axis();
                let d = x_axis.direction();
                proj = GpPnt::new(
                    proj.x() + d.x() * circ.radius(),
                    proj.y() + d.y() * circ.radius(),
                    proj.z() + d.z() * circ.radius(),
                );
            } else {
                param = clib::circle_parameter(&circ.position(), pt);
                proj = clib::circle_value(&circ, param);
            }
            is_closed_curve = true;
            period = std::f64::consts::TAU;
        } else if let Some(hypr) = cons.gp_hyperbola() {
            // `cxx:376-381`.
            param = clib::parameter_hypr(&hypr, pt);
            proj = clib::hyperbola_value(&hypr, param);
        } else if let Some(parab) = cons.gp_parabola() {
            // `cxx:383-388`.
            param = clib::parameter_parab(&parab, pt);
            proj = clib::parabola_value(&parab, param);
        } else if let Some(lin) = cons.gp_line() {
            // `cxx:390-394`.
            param = clib::line_parameter(&lin, pt);
            proj = clib::line_value(&lin, param);
        } else if let Some(elips) = cons.gp_ellipse() {
            // `cxx:396-401`.
            param = clib::parameter_elips(&elips, pt);
            proj = clib::ellipse_value(&elips, param);
            is_closed_curve = true;
            period = std::f64::consts::TAU;
        } else {
            // `cxx:404-477`: BSpline or other, no easy solution.
            let (mut a, mut b) = (u_min, u_max);
            proj_dist = f64::INFINITY;
            project_on_segments(
                &cons,
                pt,
                25,
                &mut a,
                &mut b,
                &mut proj_dist,
                &mut proj,
                &mut param,
            );
            if proj_dist <= preci {
                return Some((param, proj_dist));
            }
            // `Extrema_LocateExtPC(thePoint, theCurve, theProjParam, uMin, uMax, theTolerance)`.
            if let Some((t, q)) =
                crate::int_tools_vertex_line::extrema_locate_ext_pc(&cons, pt, param, a, b)
            {
                param = t;
                proj = q;
                let dist_newton = pt.distance(&proj);
                if dist_newton < mod_min {
                    return Some((param, dist_newton));
                }
            }
            for segment_count in [40usize, 20, 25, 40] {
                project_on_segments(
                    &cons,
                    pt,
                    segment_count,
                    &mut a,
                    &mut b,
                    &mut proj_dist,
                    &mut proj,
                    &mut param,
                );
                if proj_dist <= preci {
                    return Some((param, proj_dist));
                }
            }
            if proj_dist > mod_min {
                proj_dist = mod_min;
                param = computed_param;
                proj = computed_proj;
            }
            let _ = proj;
            return Some((param, proj_dist));
        }
    }
    // `cxx:480-483`: closed curve, parameter outside the range.
    if is_closed_curve && (param < u_min || param > u_max) {
        param += adjust_by_period(param, 0.5 * (u_min + u_max), period);
    }
    // `cxx:485-494`: keep the better of the old and the new solution.
    if have_old && old_proj.square_distance(pt) < proj.square_distance(pt) {
        proj = old_proj;
        param = old_param;
    }
    let dist = proj.distance(pt);
    if Precision::is_infinite(dist) {
        return None;
    }
    Some((param, dist))
}

/// `ShapeAnalysis_Curve::IsPeriodic(const Handle(Geom2d_Curve)&)`
/// (`ShapeAnalysis_Curve.cxx:1471-1489`): a trimmed or offset curve answers for
/// its basis; every other type keeps its own `IsPeriodic()`.
fn shape_analysis_is_periodic(c: &dyn Curve2d) -> bool {
    if let Some(b) = c.trimmed_basis() {
        return shape_analysis_is_periodic(b);
    }
    if let Some(b) = c.offset_basis() {
        return shape_analysis_is_periodic(b);
    }
    c.is_periodic()
}

/// `Geom2d_Curve::IsClosed` per concrete type: `Geom2d_Circle` and
/// `Geom2d_Ellipse` return true unconditionally (`Geom2d_Circle.hxx`,
/// `Geom2d_Ellipse.hxx`); `Geom2d_TrimmedCurve` / `Geom2d_OffsetCurve` forward
/// to the basis (`Geom2d_TrimmedCurve.cxx`, `Geom2d_OffsetCurve.cxx`); every
/// other type keeps the base `Standard_False`. This is the attribute the
/// `cxx:636` arm tests - deliberately not an endpoint-distance test, which on a
/// `Geom2d_Circle` with its natural `(0, 2*pi)` range would answer the same but
/// on the infinite-range circles and lines of a STEP p-curve would not.
fn curve2d_is_closed(c: &dyn Curve2d) -> bool {
    if let Some(b) = c.trimmed_basis() {
        return curve2d_is_closed(b);
    }
    if let Some(b) = c.offset_basis() {
        return curve2d_is_closed(b);
    }
    c.is_geom2d_circle() || c.is_geom2d_ellipse()
}

/// `ShapeFix_EdgeProjAux::UpdateParam2d` (`cxx:619-685`). Returns `true` for
/// the final arm, which reverses the shared pcurve in place (`cxx:679-682`);
/// the caller applies the reverse.
fn update_param2d(c: &dyn Curve2d, first: &mut f64, last: &mut f64) -> bool {
    if *first < *last {
        return false;
    }
    let cf = c.first_parameter();
    let cl = c.last_parameter();
    let preci2d = PCONFUSION;
    // `cxx:632-635`.
    if shape_analysis_is_periodic(c) {
        crate::geom_bnd_lib_elclib2d::adjust_periodic(cf, cl, preci2d, first, last);
        return false;
    }
    // `cxx:636-656`: the two adjustments sit on one `else if` chain; a window
    // that touches neither end returns without a reverse.
    if curve2d_is_closed(c) {
        if (*first - cl).abs() <= preci2d {
            *first = cf;
        } else if (*last - cf).abs() <= preci2d {
            *last = cl;
        }
        return false;
    }
    // `cxx:658-671`: a `Geom2d_BSplineCurve` whose own start/end points
    // coincide within `PConfusion` gets the same adjustments, never a reverse.
    if c.is_bspline2d() {
        if c.d0(cf).distance(&c.d0(cl)) <= preci2d {
            if (*first - cl).abs() <= preci2d {
                *first = cf;
            } else if (*last - cf).abs() <= preci2d {
                *last = cl;
            }
        }
        return false;
    }
    // `cxx:672-684`: every other type is reversed in place.
    let tmp1 = *first;
    let tmp2 = *last;
    *first = c.reversed_parameter(tmp1);
    *last = c.reversed_parameter(tmp2);
    true
}

/// `ShapeFix_EdgeProjAux::Init2d` (`cxx:208-536`).
/// Returns `(first, last, need_reverse)` without mutating the edge pcurve.
fn init2d(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    let surf = BRepTool::face_surface(face)?;
    let (pc, _, _) = curve_on_surface_oriented(edge, face, false)?;
    let (pt1, pt2) = if let Some(c3d) = BRepTool::edge_curve(edge) {
        let (a, b) = BRepTool::edge_parameters(edge);
        (c3d.d0(a), c3d.d0(b))
    } else {
        let (v1, v2) = edge_vertices(edge);
        (BRepTool::vertex_point(&v1?), BRepTool::vertex_point(&v2?))
    };
    let (v1, v2) = edge_vertices(edge);
    if let (Some(v1), Some(v2)) = (v1.as_ref(), v2.as_ref()) {
        if is_same(&v1.0, &v2.0) {
            let dg = degenerated_values(surf.as_ref(), &pt1, preci);
            if let Some((pt1_val, pt2_val, firstpar, lastpar)) = dg
            {
                if is_geom2d_line(pc.as_ref())
                    && pt1_val.distance(&pc.d0(firstpar)) <= preci
                    && pt2_val.distance(&pc.d0(lastpar)) <= preci
                {
                    return Some((firstpar, lastpar, false));
                }
            }
        }
    }

    let mut cf = pc.first_parameter();
    let mut cl = pc.last_parameter();
    let mut par_u = false;
    let mut par_v = false;
    if !cf.is_finite() || !cl.is_finite() {
        if is_geom2d_line(pc.as_ref()) {
            let cut = cut_infinite_line(pc.as_ref(), surf.as_ref());
            cf = cut.0;
            cl = cut.1;
            par_u = cut.2;
            par_v = cut.3;
        } else {
            // `cxx:386-399` BSpline Reparametrize on infinite non-line is
            // unported (`BSplCLib::Reparametrize` on a Geom2d_BSpline copy).
            cf = -10000.0;
            cl = 10000.0;
        }
    }

    // `cxx:421-439`: `Project` returns the distance only to guard
    // `Precision::IsInfinite(dist)`; `project_cons` already maps that case to
    // `None`, so the value itself has no further use.
    let (w1, d1) = project_cons(&pc, &surf, &pt1, cf, cl, preci)?;
    let (w2, d2) = project_cons(&pc, &surf, &pt2, cf, cl, preci)?;
    if crate::debug_flags::pcinit() {
        let (a, b) = BRepTool::edge_parameters(edge);
        let e0 = cons_d0(pc.as_ref(), surf.as_ref(), cf);
        let e1 = cons_d0(pc.as_ref(), surf.as_ref(), cl);
        eprintln!(
            "PCINIT edge={:p} id={} 3d=({a:.9},{b:.9}) nat=({cf:.9},{cl:.9}) p0=({:.9},{:.9}) pcl=({:.9},{:.9}) dl={:.6e} dh={:.6e} w1=({w1:.9},{d1:.6e}) w2=({w2:.9},{d2:.6e})",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            edge.0.tshape.read().unwrap().id,
            pc.d0(cf).x(),
            pc.d0(cf).y(),
            pc.d0(cl).x(),
            pc.d0(cl).y(),
            e0.distance(&pt2),
            e1.distance(&pt2),
        );
    }
    let mut first = w1;
    let mut last = w2;
    let mut rev = false;
    if (w1 - w2).abs() < PCONFUSION && !surf.is_u_periodic() && !surf.is_v_periodic() {
        return Some((first, last, false));
    }
    if first == cf && last == cl {
        return Some((first, last, false));
    }
    if first == cl && last == cf {
        // `cxx:455-457` Reverse — deferred until `B.Range` accepts this window.
        first = reversed_parameter(pc.as_ref(), cl);
        last = reversed_parameter(pc.as_ref(), cf);
        return Some((first, last, true));
    }
    if cons_d0(pc.as_ref(), surf.as_ref(), cf)
        .distance(&cons_d0(pc.as_ref(), surf.as_ref(), cl))
        < CONFUSION
    {
        if (first - cf).abs() < PCONFUSION && (last - cf).abs() < PCONFUSION {
            last = cl;
        } else if (first - cl).abs() < PCONFUSION && (last - cl).abs() < PCONFUSION {
            first = cf;
        }
    }
    if par_u || par_v {
        let (uf, ul) = surf.u_range();
        let (vf, vl) = surf.v_range();
        let period = if par_u { ul - uf } else { vl - vf };
        // `cxx:486-489` AdjustToPeriod(w, 0, period) == AdjustByPeriod(w, period/2, period).
        first += adjust_by_period(first, 0.5 * period, period);
        last += adjust_by_period(last, 0.5 * period, period);
        if let Some(c3d) = BRepTool::edge_curve(edge) {
            let (a, b) = BRepTool::edge_parameters(edge);
            let mid = c3d.d0((a + b) / 2.0);
            if let Some((mut wmid, _)) = project_cons(&pc, &surf, &mid, cf, cl, preci) {
                wmid += adjust_by_period(wmid, 0.5 * period, period);
                // `ShapeFix_EdgeProjAux.cxx:500-533` (equal ends use `w1 >= w2`).
                // Torus V-seam LINE Point(t)=(0,t): the cut window is the surface
                // V bounds `cf=0, cl=2pi`, both vertices project to `pi` (cxx:449
                // is skipped because `pi != 0/2pi`), the COS ends coincide
                // (`cxx:462`), and `Project(mid)` returns `uMin=cf=0` because the
                // mid point equals the low bound within `Confusion`
                // (`ShapeAnalysis_Curve.cxx:231-236`), so cxx:503-504 yields
                // `(-pi, pi)`. Measured: `cf=0 cl=2pi w1=w2=pi wmid=0` -> window
                // `(-pi,pi)`; u-seam: `cf=-2pi cl=-0 w1=w2=-2pi wmid=pi` ->
                // `(-2pi,0)`. Both windows are written verbatim (see the caller).
                if first >= last {
                    if last > wmid {
                        first -= period;
                    } else if first > wmid {
                        rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                    } else {
                        last += period;
                    }
                } else if first > wmid {
                    last -= period;
                    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                } else if last < wmid {
                    first += period;
                    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                }
            }
        } else {
            rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
            return Some((first, last, rev));
        }
    }
    // `cxx:535` UpdateParam2d. Its final arm (`cxx:679-682`) reverses the shared
    // pcurve in place; the caller applies that reverse, so `first`/`last` here
    // are already the reversed parameters (`ReversedParameter`, set by
    // `update_param2d`).
    let before = (first, last);
    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
    if crate::debug_flags::pcinit() {
        eprintln!(
            "PCINIT2 id={} rev={rev} pre=({:.9},{:.9}) post=({first:.9},{last:.9})",
            edge.0.tshape.read().unwrap().id,
            before.0,
            before.1
        );
    }
    Some((first, last, rev))
}

fn make_edge_on_curve(edge: &Edge) -> Option<Edge> {
    let c3d = BRepTool::edge_curve(edge)?;
    let (first, last) = BRepTool::edge_parameters(edge);
    if !first.is_finite() || !last.is_finite() {
        return None;
    }
    let b = TopoBuilder::new();
    let mut tmp = b.make_edge(c3d.clone(), first, last);
    let v1 = b.make_vertex(c3d.d0(first), 0.0);
    let v2 = b.make_vertex(c3d.d0(last), 0.0);
    b.add_edge_vertices(&mut tmp, &v1, &v2);
    Some(tmp)
}

/// `ShapeAnalysis_Edge::PCurve(TopoDS::Edge(theEdge.Reversed()), theFace, C,
/// ..., false)`: the curve `BRep_Tool::CurveOnSurface` returns for the
/// *flipped* orientation of `edge`, i.e. `PCurve2` instead of `PCurve` when the
/// representation is a curve on a closed surface (`BRep_Tool.cxx:354-361`). On a
/// seam (closed surface) that is the other curve of the pair; when the edge
/// carries a single pcurve the rule collapses to that same curve, which is what
/// `XSAlgo_ShapeProcessor.cxx:422-427` / `:473-478` compare against the forward
/// one before falling back to a copy.
///
/// `TopoDS::Edge(theEdge.Reversed())` is `TopoDS_Shape::Reversed()`
/// (`TopoDS_Shape.lxx`), which *flips* `FORWARD <-> REVERSED`; it is not
/// `Oriented(TopAbs_REVERSED)`, which *sets* the orientation and would leave an
/// already-REVERSED edge unchanged.
fn pcurve_on_reversed(edge: &Edge, face: &Face) -> Option<Arc<dyn Curve2d>> {
    let mut flipped = edge.0.clone();
    flipped.reverse();
    curve_on_surface_oriented(&Edge(flipped), face, false).map(|(pc, _, _)| pc)
}

/// `XSAlgo_ShapeProcessor::CheckPCurve` (`XSAlgo_ShapeProcessor.cxx:344-505`).
/// The `:403-505` temporary-edge FixSameParameter / FixAddPCurve write-back is
/// on (`CHECK_PCURVE_REPROJECT`); Approx_BSplineApprox quality remains a
/// separate gap inside `fix_add_pcurve`.
const CHECK_PCURVE_REPROJECT: bool = true;

// Diagnostic only (`DOGS_PCCHECK_TIME`): splits the `CheckPCurve` budget so a
// slow STEP read can be attributed to the actual stage instead of guessed. All
// counters are inert when the variable is unset.
mod pcchk_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(super) static N: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_COS: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_SPAN: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_TMP: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_FIXSP: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_ADD: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_WB: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_ADD: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_USED: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_DROP_SPAN: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_DROP_DIST: AtomicU64 = AtomicU64::new(0);

    pub(super) fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("DOGS_PCCHECK_TIME").is_some())
    }

    pub(super) fn add(c: &AtomicU64, t: Option<std::time::Instant>) {
        if let Some(t) = t {
            c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    pub(super) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "STEP_PCCHECK_TIME calls={} pcurve={:.3}s span={:.3}s tmp={:.3}s fixsp={:.3}s add_pcurve={:.3}s write_back={:.3}s add_runs={} add_used={} drop_span={} drop_dist={}",
            N.load(Ordering::Relaxed),
            s(&T_COS),
            s(&T_SPAN),
            s(&T_TMP),
            s(&T_FIXSP),
            s(&T_ADD),
            s(&T_WB),
            N_ADD.load(Ordering::Relaxed),
            N_USED.load(Ordering::Relaxed),
            N_DROP_SPAN.load(Ordering::Relaxed),
            N_DROP_DIST.load(Ordering::Relaxed)
        );
    }
}

/// `XSAlgo_ShapeProcessor::CheckPCurve` (`XSAlgo_ShapeProcessor.cxx:344-505`).
pub(crate) fn edge_pcurve_check(edge: &Edge, face: &Face, preci: f64, is_seam: bool) -> bool {
    let to = pcchk_time::on();
    if to {
        pcchk_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let found = curve_on_surface_oriented(edge, face, false);
    pcchk_time::add(&pcchk_time::T_COS, t);
    let Some((c2d, p1, p2)) = found else {
        return false;
    };
    let Some(surf) = BRepTool::face_surface(face) else {
        return false;
    };
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let uv1 = c2d.d0(p1);
    let uv2 = c2d.d0(p2);
    let (u1, u2) = surf.u_range();
    let (v1, v2) = surf.v_range();
    let span_x = (uv1.x() - uv2.x()).abs();
    let span_y = (uv1.y() - uv2.y()).abs();
    pcchk_time::add(&pcchk_time::T_SPAN, t);
    if span_x / 8.0 > (u2 / 6.0 - u1 / 6.0) || span_y / 8.0 > (v2 / 6.0 - v1 / 6.0) {
        if to {
            pcchk_time::N_DROP_SPAN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        if crate::debug_flags::pc_set() {
            eprintln!(
                "PCSPAN edge={:p} uv1=({:.6},{:.6}) uv2=({:.6},{:.6}) u=[{u1:.6},{u2:.6}] v=[{v1:.6},{v2:.6}] span=({span_x:.6},{span_y:.6})",
                std::sync::Arc::as_ptr(&edge.0.tshape),
                uv1.x(),
                uv1.y(),
                uv2.x(),
                uv2.y()
            );
        }
        GeometryRegistry::global().remove_pcurves_on_surface(&edge.0, &face.0);
        return false;
    }
    let c3d_pt1;
    let c3d_pt2;
    let (a, b) = BRepTool::edge_parameters(edge);
    if let Some(c3d) = BRepTool::edge_curve(edge) {
        c3d_pt1 = c3d.d0(a);
        c3d_pt2 = c3d.d0(b);
    } else {
        let (v1, v2) = (first_vertex(edge), last_vertex(edge));
        let (Some(v1), Some(v2)) = (v1, v2) else {
            return false;
        };
        c3d_pt1 = BRepTool::vertex_point(&v1);
        c3d_pt2 = BRepTool::vertex_point(&v2);
    }
    let s1 = surf.d0(uv1.x(), uv1.y());
    let s2 = surf.d0(uv2.x(), uv2.y());
    let d1 = c3d_pt1.distance(&s1);
    let d2 = c3d_pt2.distance(&s2);
    if d1 > preci || d2 > preci {
        if crate::debug_flags::pc_set() {
            let reg = GeometryRegistry::global();
            let fk = GeometryRegistry::shape_key(&face.0);
            eprintln!(
                "PCDIST edge={:p} preci={preci:.6e} d1={d1:.6e} d2={d2:.6e} uv1=({:.9},{:.9}) uv2=({:.9},{:.9}) p=({p1:.9},{p2:.9}) nat=({:.9},{:.9}) rr={:?} rr2={:?} 3d=({a:.9},{b:.9})",
                std::sync::Arc::as_ptr(&edge.0.tshape),
                uv1.x(),
                uv1.y(),
                uv2.x(),
                uv2.y(),
                c2d.first_parameter(),
                c2d.last_parameter(),
                reg.pcurve_range_on_face(&edge.0, &face.0),
                reg.pcurve_range(&edge.0, fk)
            );
        }
        GeometryRegistry::global().remove_pcurves_on_surface(&edge.0, &face.0);
        if to {
            pcchk_time::N_DROP_DIST.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        return false;
    }
    // `XSAlgo_ShapeProcessor.cxx:403-505`: temporary-edge FixSameParameter,
    // optional FixAddPCurve re-projection, write-back. Gate stays on for CF
    // parity; re-projection quality still depends on `fix_add_pcurve` (no
    // Approx_BSplineApprox port). Measured inert for STEP vertex/face counts.
    if !CHECK_PCURVE_REPROJECT {
        return true;
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let tar = make_edge_on_curve(edge);
    pcchk_time::add(&pcchk_time::T_TMP, t);
    let Some(mut tmp) = tar else {
        return false;
    };
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    if is_seam {
        // `XSAlgo_ShapeProcessor.cxx:415-429`: `aSeamPCurve` is
        // `PCurve(theEdge.Reversed(), theFace, ..., false)`; a null handle (no
        // second pcurve) or a handle equal to `aCurve2D` makes it a copy of
        // `aCurve2D`.
        let seam = pcurve_on_reversed(edge, face)
            .filter(|pc| !Arc::ptr_eq(pc, &c2d))
            .unwrap_or_else(|| Arc::from(c2d.clone_dyn()));
        reg.set_edge_pcurves(&tmp.0, face_key, vec![c2d.clone(), seam]);
    } else {
        reg.set_edge_pcurve(&tmp.0, face_key, c2d.clone());
    }
    reg.set_pcurve_range(&tmp.0, face_key, p1, p2);
    reg.set_same_range(&tmp.0, false);
    if crate::debug_flags::pcset_bt() {
        eprintln!(
            "PCCHK-PRE edge={:p} tmp_range={:?} 3d=({:.17e},{:.17e})",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            reg.pcurve_range(&tmp.0, face_key),
            a,
            b
        );
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    // `XSAlgo_ShapeProcessor.cxx:443`: `anEdgeFixer->FixSameParameter(aTmpEdge)`
    // is the *single-argument* overload, i.e. the empty-face arm
    // (`ShapeFix_Edge.cxx:790-794`), so the deviation walks every Cos.
    crate::shhealing::wire_fix::fix_same_parameter_no_face(&tmp);
    pcchk_time::add(&pcchk_time::T_FIXSP, t);
    if crate::debug_flags::do_s_pcchk_trace() {
        eprintln!(
            "PCCHK-TMP edge={:p} face={:p} tol={:.9e} same_range={} same_p={}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            std::sync::Arc::as_ptr(&face.0.tshape),
            BRepTool::edge_tolerance(&tmp),
            reg.edge_geom(&tmp.0).map(|g| g.same_range).unwrap_or(true),
            reg.same_parameter(&tmp)
        );
    }
    if crate::debug_flags::pcset_bt() {
        eprintln!(
            "PCCHK-POST edge={:p} tmp_range={:?} same_range={} same_param={} tol={:.9e}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            reg.pcurve_range(&tmp.0, face_key),
            reg.same_range(&tmp.0),
            reg.same_parameter(&tmp.0),
            BRepTool::edge_tolerance(&tmp)
        );
    }
    let mut tol = BRepTool::edge_tolerance(&tmp);
    let mut same_range = reg.edge_geom(&tmp.0).map(|g| g.same_range).unwrap_or(true);
    let mut same_param = BRepTool::same_parameter(&tmp);
    // True when `tmp` was replaced by a fresh `FixAddPCurve` edge. That temp
    // edge is always FORWARD-built with slots `(primary, translated)`, so the
    // REVERSED write-back swap below (`cxx:479-486`) would invert them. The
    // swap is only correct when `aCurve2D` was read from `theEdge.Reversed()`
    // (no reproject): then `(aSeam, aCurve2D)` restores `(slot1, slot2)`.
    let mut used_reproject = false;
    if tol > 1.0_f64.min(2.0 * preci) || !same_range {
        if let Some(pr) = make_edge_on_curve(edge) {
            if to {
                pcchk_time::N_ADD.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            let t0 = std::time::Instant::now();
            // `XSAlgo` drives its own `ShapeFix_Edge`, so this cache is fresh.
            let mut cache = crate::pcurve_full::ProjectorCache::new();
            let _ = fix_add_pcurve(&pr, face, is_seam, preci, &mut cache);
            // `XSAlgo_ShapeProcessor.cxx:454`: again the single-argument overload.
            crate::shhealing::wire_fix::fix_same_parameter_no_face(&pr);
            pcchk_time::add(&pcchk_time::T_ADD, t);
            if to && t0.elapsed().as_secs_f64() > 0.02 {
                let kind = BRepTool::face_surface(face)
                    .map(|s| crate::pcurve_full::classify_surface_kind(s.as_ref()));
                let c3d = BRepTool::edge_curve(edge);
                eprintln!(
                    "PCCHK-SLOW {:.3}s seam={} surf={:?} bsp3d={} tol={:.3e} preci={:.3e}",
                    t0.elapsed().as_secs_f64(),
                    is_seam as u8,
                    kind,
                    c3d.is_some_and(|c| c.bspline_poles().is_some()),
                    BRepTool::edge_tolerance(&pr),
                    preci
                );
            }
            let tol_pr = BRepTool::edge_tolerance(&pr);
            let take = tol_pr < tol || !same_range;
            if crate::debug_flags::do_s_pcchk_trace() {
                eprintln!("PCCHK-ADD tol={tol:.9e} tol_pr={tol_pr:.9e} take={}", take as i32);
            }
            if take {
                same_range = reg.edge_geom(&pr.0).map(|g| g.same_range).unwrap_or(true);
                same_param = BRepTool::same_parameter(&pr);
                tol = tol_pr;
                tmp = pr;
                used_reproject = true;
                if to {
                    pcchk_time::N_USED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
            }
        }
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let Some((out_pc, out_f, out_l)) = curve_on_surface_oriented(&tmp, face, false) else {
        return false;
    };
    // `cxx:465-487`: take the corrected pcurves off the temporary edge and put
    // them back on the original one.
    if is_seam {
        // `aSeamPCurve` is `PCurve(aTmpEdge.Reversed(), theFace, ..., false)`
        // (`cxx:471-477`); a null handle or a handle equal to `aCurve2D` makes
        // it a copy of `aCurve2D`. Written before `aCurve2D` when the original
        // edge is REVERSED (`cxx:479-486`) — but only when those curves were
        // oriented-read from `theEdge`. After `FixAddPCurve` the temp edge is
        // FORWARD-built as `(primary, translated)` and must stay that way
        // (Torus.step: REVERSED-first reproject + swap left slot1 at -pi and
        // the later FORWARD call then skipped reproject with tol already good).
        let seam = pcurve_on_reversed(&tmp, face)
            .filter(|pc| !Arc::ptr_eq(pc, &out_pc))
            .unwrap_or_else(|| Arc::from(out_pc.clone_dyn()));
        if edge.0.orientation().is_reversed() && !used_reproject {
            reg.set_edge_pcurves(&edge.0, face_key, vec![seam, out_pc]);
        } else {
            reg.set_edge_pcurves(&edge.0, face_key, vec![out_pc, seam]);
        }
    } else {
        replace_pcurve(edge, face, out_pc);
    }
    // `cxx:491` `aBuilder.UpdateEdge(..., aTolerance)`: `BRep_Builder::UpdateEdge`
    // (`BRep_Builder.cxx:668-671`, two-curve overload `:715-719`) ends in
    // `BRep_TEdge::UpdateTolerance(Tol)`, which only raises
    // (`BRep_TEdge.lxx:33-37`: `if (T > myTolerance) myTolerance = T;`), so the
    // write cannot lower the edge tolerance.
    let tol_cur = BRepTool::edge_tolerance(edge);
    reg.set_edge_tolerance(&edge.0, tol_cur.max(tol));
    // `cxx:492-493` `aBuilder.UpdateVertex(aVertex1/aVertex2, aTolerance)`; the
    // vertex write is `ShapeFix_ShapeTolerance`-free raise-only in practice
    // because `UpdateVertex` also routes through `BRep_TVertex::UpdateTolerance`.
    let v1_before = first_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v));
    let v2_before = last_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v));
    if let Some(v) = first_vertex(edge) {
        v.set_tolerance(BRepTool::vertex_tolerance(&v).max(tol));
    }
    if let Some(v) = last_vertex(edge) {
        v.set_tolerance(BRepTool::vertex_tolerance(&v).max(tol));
    }
    if crate::debug_flags::do_s_pcchk_trace() {
        let pt = |v: Option<Vertex>| match v {
            Some(v) => {
                let p = BRepTool::vertex_point(&v);
                format!("({:.6},{:.6},{:.6})", p.x(), p.y(), p.z())
            }
            None => "None".to_string(),
        };
        eprintln!(
            "PCCHK-WB edge={:p} face={:p} tol={:.9e} reproj={} v1={:?}->{:?} v2={:?}->{:?} p1={} p2={}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            std::sync::Arc::as_ptr(&face.0.tshape),
            tol,
            used_reproject as u8,
            v1_before,
            first_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v)),
            v2_before,
            last_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v)),
            pt(first_vertex(edge)),
            pt(last_vertex(edge)),
        );
    }
    // `cxx:494-503`.
    reg.set_pcurve_range(&edge.0, face_key, out_f, out_l);
    if reg.edge_geom(&edge.0).map(|g| g.same_range).unwrap_or(true) {
        reg.set_same_range(&edge.0, same_range);
    }
    if BRepTool::same_parameter(edge) {
        reg.set_same_parameter(&edge.0, same_param);
    }
    pcchk_time::add(&pcchk_time::T_WB, t);
    true
}

/// Print the `DOGS_PCCHECK_TIME` totals (`STEP_PCCHECK_TIME`).
pub fn dump_pcchk_time() {
    pcchk_time::dump();
}
