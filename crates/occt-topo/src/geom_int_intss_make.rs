//! `GeomInt_IntSS::MakeCurve`. Source: `GeomInt_IntSS_1.cxx:275`.

use std::sync::Arc;

use occt_core::bnd::BndBox2d;
use occt_core::gp::{GpPnt, GpPnt2d};
use occt_core::precision::{PCONFUSION, Precision};
use occt_geom::geom_lib_check_bspline::{Check2dBSplineCurve, CheckBSplineCurve};
use occt_geom::{
    Curve, GeomBSplineCurve, GeomCircle, GeomEllipse, GeomHyperbola, GeomLine, GeomParabola,
    GeomTrimmedCurve, Surface,
};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;
use occt_geom2d::Geom2dBSplineCurve;

use crate::approx_int::define_par_type;
use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::fclass2d::FaceState;
use crate::geom_int::intss::IntSS;
use crate::geom_int::intss_bspline::{int_ss_make_bspline, int_ss_make_bspline2d};
use crate::geom_int::intss_pcurve::{
    adjust_u_periodic_curve2d, build_pcurves, treat_rline, trim_iline_on_surf_boundaries,
};
use crate::geom_int::line_tool;
use crate::geom_int::quadric::surface_parameters;
use crate::geom_int::types::{GLineKind, GeomIntLine, IntPatchIType};
use crate::geom_int::wl_approx::{MultiBSpCurve, ParametrizationType, WlApprox};
use crate::int_tools_wline::WLine;

const TWO_PI: f64 = 2.0 * std::f64::consts::PI;
/// `myTolCheck` / `myTolAngCheck` (`GeomInt_IntSS.lxx:26-27`).
const TOL_CHECK: f64 = 1.0e-7;
const TOL_ANG_CHECK: f64 = 1.0e-6;

pub(crate) fn make_curve(
    iss: &mut IntSS,
    line: &GeomIntLine,
    approx: bool,
    approx_s1: bool,
    approx_s2: bool,
    tol: f64,
) {
    let mut tolpc = tol;
    let approx_val = approx;
    let approx1 = approx_s1;
    let approx2 = approx_s2;
    let tol_approx = 1.0e-7;
    let typl = line.arc_type();

    iss.l_construct.perform(line);
    if !iss.l_construct.is_done() || iss.l_construct.nb_parts() <= 0 {
        return;
    }

    match typl {
        IntPatchIType::Lin | IntPatchIType::Parabola | IntPatchIType::Hyperbola => {
            make_lin_parab_hypr(iss, line, typl, approx1, approx2, &mut tolpc);
        }
        IntPatchIType::Circle | IntPatchIType::Ellipse => {
            make_circle_ellipse(iss, line, typl, approx1, approx2, &mut tolpc);
        }
        IntPatchIType::Analytic => {
            // `cxx:611-614`: "This case was processed earlier (in
            // IntPatch_Intersection)" — empty arm.
            let _ = approx_val;
            let _ = tol_approx;
        }
        IntPatchIType::Walking => {
            if let Some(wl) = line.as_wline() {
                make_walking(
                    iss,
                    wl,
                    approx_val,
                    approx1,
                    approx2,
                    tol_approx,
                );
            }
        }
        IntPatchIType::Restriction => {
            if let Some(rl) = line.as_rline() {
                make_restriction(iss, rl, approx1, approx2);
            }
        }
    }
}

fn surface_arcs(iss: &IntSS) -> Option<(Arc<dyn Surface>, Arc<dyn Surface>)> {
    Some((iss.hs1.clone()?, iss.hs2.clone()?))
}

fn gline_curve(typl: IntPatchIType, line: &GeomIntLine) -> Option<Arc<dyn Curve>> {
    let g = line.as_gline()?;
    Some(match (typl, &g.kind) {
        (IntPatchIType::Lin, GLineKind::Lin(l)) => Arc::new(GeomLine::new(l.clone())),
        (IntPatchIType::Parabola, GLineKind::Parab(p)) => Arc::new(GeomParabola::new(p.clone())),
        (IntPatchIType::Hyperbola, GLineKind::Hypr(h)) => Arc::new(GeomHyperbola::new(h.clone())),
        (IntPatchIType::Circle, GLineKind::Circ(c)) => Arc::new(GeomCircle::new(c.clone())),
        (IntPatchIType::Ellipse, GLineKind::Elips(e)) => Arc::new(GeomEllipse::new(e.clone())),
        _ => return None,
    })
}

fn maybe_pcurve(
    iss: &mut IntSS,
    want: bool,
    fprm: f64,
    lprm: f64,
    s: &dyn Surface,
    c3: &dyn Curve,
    tolpc: &mut f64,
) -> Option<Arc<dyn Curve2d>> {
    if !want {
        return None;
    }
    let c2d = build_pcurves(fprm, lprm, tolpc, s, c3)?;
    iss.bump_tol_2d(*tolpc);
    Some(c2d)
}

fn maybe_trimmed_pcurve(
    iss: &mut IntSS,
    want: bool,
    fprm: f64,
    lprm: f64,
    s: &dyn Surface,
    c3: &dyn Curve,
    tolpc: &mut f64,
) -> Option<Arc<dyn Curve2d>> {
    let c2d = maybe_pcurve(iss, want, fprm, lprm, s, c3, tolpc)?;
    Some(Arc::new(Geom2dTrimmedCurve::new(c2d, fprm, lprm)))
}

fn make_lin_parab_hypr(
    iss: &mut IntSS,
    line: &GeomIntLine,
    typl: IntPatchIType,
    approx1: bool,
    approx2: bool,
    tolpc: &mut f64,
) {
    let Some(newc) = gline_curve(typl, line) else {
        return;
    };
    let Some((s1, s2)) = surface_arcs(iss) else {
        return;
    };
    let s1 = s1.as_ref();
    let s2 = s2.as_ref();
    let nb_parts_val = iss.l_construct.nb_parts();
    for i in 1..=nb_parts_val {
        let Some((fprm, lprm)) = iss.l_construct.part(i) else {
            continue;
        };
        if !Precision::is_negative_infinite(fprm) && !Precision::is_positive_infinite(lprm) {
            let ct3d: Arc<dyn Curve> = Arc::new(GeomTrimmedCurve::new(newc.clone(), fprm, lprm));
            let c1 = maybe_trimmed_pcurve(iss, approx1, fprm, lprm, s1, newc.as_ref(), tolpc);
            let c2 = maybe_trimmed_pcurve(iss, approx2, fprm, lprm, s2, newc.as_ref(), tolpc);
            iss.append_line(ct3d, c1, c2);
            continue;
        }
        // `cxx:389-398`: Extrusion / Offset / Revolution append the infinite
        // curve without domain classification.
        if is_extrusion_offset_or_revolution(s1) || is_extrusion_offset_or_revolution(s2) {
            iss.append_line(newc.clone(), None, None);
            continue;
        }
        let b_fnit = Precision::is_negative_infinite(fprm);
        let b_lpit = Precision::is_positive_infinite(lprm);
        let d_t = 100.0;
        let test_prm = if b_fnit && !b_lpit {
            lprm - d_t
        } else if !b_fnit && b_lpit {
            fprm + d_t
        } else {
            0.0
        };
        let ptref = newc.d0(test_prm);
        if classify_both(iss, &ptref) {
            iss.append_line(newc.clone(), None, None);
        }
    }
}

fn classify_both(iss: &IntSS, ptref: &GpPnt) -> bool {
    let Some((s1, s2)) = surface_arcs(iss) else {
        return false;
    };
    let Some((d1, d2)) = iss.l_construct.domain_clones() else {
        return false;
    };
    let tol_x = Precision::CONFUSION;
    let Some((u1, v1)) = surface_parameters(s1.as_ref(), ptref) else {
        return false;
    };
    let Some((u2, v2)) = surface_parameters(s2.as_ref(), ptref) else {
        return false;
    };
    d1.classify(GpPnt2d::new(u1, v1), tol_x) != FaceState::Out
        && d2.classify(GpPnt2d::new(u2, v2), tol_x) != FaceState::Out
}

fn make_circle_ellipse(
    iss: &mut IntSS,
    line: &GeomIntLine,
    typl: IntPatchIType,
    approx1: bool,
    approx2: bool,
    tolpc: &mut f64,
) {
    let Some(newc) = gline_curve(typl, line) else {
        return;
    };
    let Some((s1, s2)) = surface_arcs(iss) else {
        return;
    };
    let s1 = s1.as_ref();
    let s2 = s2.as_ref();
    let real_eps = f64::EPSILON;
    let period = TWO_PI;
    let nb_parts_val = iss.l_construct.nb_parts();
    for i in 1..=nb_parts_val {
        let Some((fprm, lprm)) = iss.l_construct.part(i) else {
            continue;
        };
        if fprm.abs() > real_eps || (lprm - period).abs() > real_eps {
            append_trimmed_conic(iss, newc.clone(), fprm, lprm, s1, s2, approx1, approx2, tolpc);
            continue;
        }
        if nb_parts_val == 1 && fprm.abs() < real_eps && (lprm - TWO_PI).abs() < real_eps {
            append_trimmed_conic(iss, newc.clone(), fprm, lprm, s1, s2, approx1, approx2, tolpc);
            break;
        }
        let two_pi_div_17 = TWO_PI / 17.0;
        for j in 0..=17 {
            let ptref = newc.d0(j as f64 * two_pi_div_17);
            if classify_both(iss, &ptref) {
                let c1 = maybe_pcurve(iss, approx1, fprm, lprm, s1, newc.as_ref(), tolpc);
                let c2 = maybe_pcurve(iss, approx2, fprm, lprm, s2, newc.as_ref(), tolpc);
                iss.append_line(newc.clone(), c1, c2);
                break;
            }
        }
    }
}

fn append_trimmed_conic(
    iss: &mut IntSS,
    newc: Arc<dyn Curve>,
    fprm: f64,
    lprm: f64,
    s1: &dyn Surface,
    s2: &dyn Surface,
    approx1: bool,
    approx2: bool,
    tolpc: &mut f64,
) {
    let tc3d = GeomTrimmedCurve::new(newc.clone(), fprm, lprm);
    let f = tc3d.first_parameter();
    let l = tc3d.last_parameter();
    let c1 = maybe_pcurve(iss, approx1, fprm, lprm, s1, newc.as_ref(), tolpc);
    let c2 = maybe_pcurve(iss, approx2, fprm, lprm, s2, newc.as_ref(), tolpc);
    let _ = (f, l);
    iss.append_line(Arc::new(tc3d), c1, c2);
}

fn make_walking(
    iss: &mut IntSS,
    wl: &WLine,
    approx: bool,
    approx1: bool,
    approx2: bool,
    tol_approx: f64,
) {
    let Some((s1, s2)) = surface_arcs(iss) else {
        return;
    };
    let s1 = s1.as_ref();
    let s2 = s2.as_ref();
    if !approx {
        let nb_parts_val = iss.l_construct.nb_parts();
        for i in 1..=nb_parts_val {
            let Some((fprm, lprm)) = iss.l_construct.part(i) else {
                continue;
            };
            let ifprm = fprm as i32;
            let ilprm = lprm as i32;
            let h1 = if approx1 {
                int_ss_make_bspline2d(wl, ifprm, ilprm, true)
            } else {
                None
            };
            let h2 = if approx2 {
                int_ss_make_bspline2d(wl, ifprm, ilprm, false)
            } else {
                None
            };
            if let Some(bsp) = int_ss_make_bspline(wl, ifprm, ilprm) {
                iss.append_line(bsp, h1, h2);
            }
        }
        return;
    }

    let mut theapp3d = WlApprox::new();
    let tol2d = tol_approx;
    let tol_ss = 2.0e-7;
    theapp3d.set_parameters(
        tol_approx,
        tol2d,
        4,
        8,
        0,
        30,
        !iss.same_surfaces,
        ParametrizationType::ChordLength,
    );
    let mut seq_of_l: Vec<WLine> = Vec::new();
    let b_is_decomposited = line_tool::decomposition_from_constructor(
        wl,
        s1,
        s2,
        tol_ss,
        &iss.l_construct,
        &mut seq_of_l,
    );
    let nb_parts_val = iss.l_construct.nb_parts();
    let nb_seq_of_l = seq_of_l.len() as i32;
    let nbiter = if b_is_decomposited {
        nb_seq_of_l
    } else {
        nb_parts_val
    };
    for i in 1..=nbiter {
        let (piece, ifprm, ilprm) = if b_is_decomposited {
            let w = &seq_of_l[(i as usize).saturating_sub(1)];
            (w, 1, w.nb_pnts())
        } else {
            let Some((fprm, lprm)) = iss.l_construct.part(i) else {
                continue;
            };
            (wl, fprm as i32, lprm as i32)
        };
        walking_approx_one(
            iss,
            piece,
            ifprm,
            ilprm,
            approx,
            approx1,
            approx2,
            tol_approx,
            &mut theapp3d,
        );
    }
}

fn walking_approx_one(
    iss: &mut IntSS,
    wl: &WLine,
    ifprm: i32,
    ilprm: i32,
    approx: bool,
    approx1: bool,
    approx2: bool,
    tol_approx: f64,
    theapp3d: &mut WlApprox,
) {
    let Some((s1_arc, s2_arc)) = surface_arcs(iss) else {
        return;
    };
    let s1 = s1_arc.as_ref();
    let s2 = s2_arc.as_ref();
    let mut an_approx = approx;
    let mut an_approx1 = approx1;
    let mut an_approx2 = approx2;
    let typs1 = classify_surface(s1);
    let typs2 = classify_surface(s2);
    if typs1 == SurfaceKind::Plane {
        an_approx = false;
        an_approx1 = true;
    } else if typs2 == SurfaceKind::Plane {
        an_approx = false;
        an_approx2 = true;
    }
    // `cxx:710-713`: `ApproxInt_KnotTools::DefineParType`.
    let a_par_type = ParametrizationType::from_approx(define_par_type(
        wl,
        ifprm,
        ilprm,
        an_approx,
        an_approx1,
        an_approx2,
    ));
    let tol2d = tol_approx;
    theapp3d.set_parameters(
        tol_approx,
        tol2d,
        4,
        8,
        0,
        30,
        !iss.same_surfaces,
        a_par_type,
    );
    if typs1 == SurfaceKind::Plane {
        theapp3d.perform(s1, s2, wl, false, true, approx2, ifprm, ilprm);
    } else if typs2 == SurfaceKind::Plane {
        theapp3d.perform(s1, s2, wl, false, approx1, true, ifprm, ilprm);
    } else {
        // `cxx:730-738`: both Bezier/BSpline => force approx_with_tangency.
        if !iss.same_surfaces
            && (s1.is_bezier_surface() || s1.is_bspline_surface())
            && (s2.is_bezier_surface() || s2.is_bspline_surface())
        {
            theapp3d.set_parameters(
                tol_approx,
                tol2d,
                4,
                8,
                0,
                30,
                true,
                a_par_type,
            );
        }
        theapp3d.perform(s1, s2, wl, true, approx1, approx2, ifprm, ilprm);
    }

    if !theapp3d.is_done() {
        let h1 = if approx1 {
            int_ss_make_bspline2d(wl, ifprm, ilprm, true)
        } else {
            None
        };
        let h2 = if approx2 {
            int_ss_make_bspline2d(wl, ifprm, ilprm, false)
        } else {
            None
        };
        if let Some(bsp) = int_ss_make_bspline(wl, ifprm, ilprm) {
            iss.append_line(bsp, h1, h2);
        }
        return;
    }

    if approx1 || approx2 || typs1 == SurfaceKind::Plane || typs2 == SurfaceKind::Plane {
        iss.bump_tol_2d(theapp3d.tol_reached_2d());
    }
    if typs1 == SurfaceKind::Plane || typs2 == SurfaceKind::Plane {
        iss.tol_reached_3d = iss.tol_reached_2d;
    } else {
        iss.bump_tol_3d(theapp3d.tol_reached_3d());
    }

    let nb_multi = theapp3d.nb_multi_curves();
    for j in 1..=nb_multi {
        let Some(mbspc) = theapp3d.value(j).cloned() else {
            continue;
        };
        if typs1 == SurfaceKind::Plane {
            append_plane_lift(iss, s1, s2, &mbspc, true, approx1, approx2);
        } else if typs2 == SurfaceKind::Plane {
            append_plane_lift(iss, s1, s2, &mbspc, false, approx1, approx2);
        } else {
            append_walking_done(iss, s1, s2, &mbspc, approx1, approx2);
        }
    }
}

/// Build 3D BSpline from MultiBSpCurve poles/knots/mults/degree (`cxx:805-808`).
fn bspline_from_mbspc(
    poles: Vec<occt_core::gp::GpPnt>,
    mbspc: &MultiBSpCurve,
) -> Option<GeomBSplineCurve> {
    if poles.len() < 2 {
        return None;
    }
    let degree = mbspc.degree.max(1) as usize;
    if !mbspc.knots.is_empty() && !mbspc.mults.is_empty() {
        GeomBSplineCurve::from_poles_knots_mults(
            poles,
            mbspc.knots.clone(),
            mbspc.mults.clone(),
            degree,
        )
        .ok()
    } else {
        let k = degree1_flat_knots(poles.len(), degree);
        GeomBSplineCurve::new(poles, k, degree).ok()
    }
}

fn bspline2d_from_mbspc(
    pts: &[occt_core::gp::GpPnt2d],
    mbspc: &MultiBSpCurve,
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
        let k = degree1_flat_knots(pts.len(), degree);
        Geom2dBSplineCurve::new(xs, ys, k, degree).ok()
    }
}

fn degree1_flat_knots(n_poles: usize, degree: usize) -> Vec<f64> {
    // Flat knot count = poles + degree + 1.
    let n_knots = n_poles + degree + 1;
    let mut k = Vec::with_capacity(n_knots);
    for i in 0..n_knots {
        if i <= degree {
            k.push(0.0);
        } else if i >= n_poles {
            k.push((n_poles - 1) as f64);
        } else {
            k.push((i - degree) as f64);
        }
    }
    k
}

fn fix_tangent_3d(mut bs: GeomBSplineCurve) -> GeomBSplineCurve {
    // `cxx:809-810`: GeomLib_CheckBSplineCurve(...).FixTangent(true, true).
    let mut chk = CheckBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    bs
}

fn fix_tangent_2d(mut bs: Geom2dBSplineCurve) -> Geom2dBSplineCurve {
    let mut chk = Check2dBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    bs
}

fn is_extrusion_offset_or_revolution(s: &dyn Surface) -> bool {
    s.is_surface_of_linear_extrusion() || s.is_offset_surface() || s.is_surface_of_revolution()
}

fn append_plane_lift(
    iss: &mut IntSS,
    s1: &dyn Surface,
    s2: &dyn Surface,
    mbspc: &MultiBSpCurve,
    plane_is_s1: bool,
    approx1: bool,
    approx2: bool,
) {
    let (uvs, plane) = if plane_is_s1 {
        (&mbspc.poles2d_s1, s1)
    } else {
        (&mbspc.poles2d_s2, s2)
    };
    if uvs.is_empty() {
        return;
    }
    let mut poles = Vec::with_capacity(uvs.len());
    for uv in uvs {
        poles.push(plane.d0(uv.x(), uv.y()));
    }
    if poles.len() == 2 && poles[0].square_distance(&poles[poles.len() - 1]) < 2.0 * f64::EPSILON {
        return;
    }
    let Some(bs) = bspline_from_mbspc(poles, mbspc) else {
        return;
    };
    let bs = fix_tangent_3d(bs);
    let mut c1 = if approx1 {
        if plane_is_s1 {
            bspline2d_from_mbspc(&mbspc.poles2d_s1, mbspc).map(|c| {
                Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>
            })
        } else {
            mbspc.curve2d_s1.clone()
        }
    } else {
        None
    };
    let mut c2 = if approx2 {
        if plane_is_s1 {
            mbspc.curve2d_s2.clone()
        } else {
            bspline2d_from_mbspc(&mbspc.poles2d_s2, mbspc).map(|c| {
                Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>
            })
        }
    } else {
        None
    };
    if let Some(c) = c1.as_mut() {
        adjust_u_periodic_curve2d(s1, c);
    }
    if let Some(c) = c2.as_mut() {
        adjust_u_periodic_curve2d(s2, c);
    }
    iss.append_line(Arc::new(bs), c1, c2);
}

fn append_walking_done(
    iss: &mut IntSS,
    s1: &dyn Surface,
    s2: &dyn Surface,
    mbspc: &MultiBSpCurve,
    approx1: bool,
    approx2: bool,
) {
    // Prefer rebuilding from poles/knots/mults/degree (`cxx:926-935`).
    let rebuilt = if !mbspc.poles3d.is_empty() {
        bspline_from_mbspc(mbspc.poles3d.clone(), mbspc)
    } else {
        mbspc
            .curve3d
            .as_ref()
            .and_then(|c| c.as_bspline_curve().map(|b| b.clone()))
    };
    let Some(mut bs) = rebuilt else {
        if let Some(c) = mbspc.curve3d.clone() {
            let mut c1 = if approx1 {
                mbspc.curve2d_s1.clone()
            } else {
                None
            };
            let mut c2 = if approx2 {
                mbspc.curve2d_s2.clone()
            } else {
                None
            };
            if let Some(pc) = c1.as_mut() {
                adjust_u_periodic_curve2d(s1, pc);
            }
            if let Some(pc) = c2.as_mut() {
                adjust_u_periodic_curve2d(s2, pc);
            }
            iss.append_line(c, c1, c2);
        }
        return;
    };

    // `cxx:937-955`: Check IsClosed / force Closed mid-pole.
    let a = bs.pole(0).clone();
    let b = bs.pole(bs.nb_poles() - 1).clone();
    let dist = a.coord.square_modulus().max(b.coord.square_modulus());
    let eps = f64::EPSILON * dist.max(1.0);
    if a.square_distance(&b) < 2.0 * eps {
        if mbspc.degree == 1 && mbspc.poles3d.len() == 2 {
            return;
        }
        if !bs.is_closed() && !bs.periodic() {
            let mid = GpPnt::new(
                0.5 * (a.x() + b.x()),
                0.5 * (a.y() + b.y()),
                0.5 * (a.z() + b.z()),
            );
            let n = bs.nb_poles();
            bs.set_pole(0, mid);
            bs.set_pole(n - 1, mid);
        }
    }
    let bs = fix_tangent_3d(bs);

    let mut c1 = if approx1 {
        if !mbspc.poles2d_s1.is_empty() {
            bspline2d_from_mbspc(&mbspc.poles2d_s1, mbspc)
                .map(|c| Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>)
        } else {
            mbspc.curve2d_s1.clone()
        }
    } else {
        None
    };
    let mut c2 = if approx2 {
        if !mbspc.poles2d_s2.is_empty() {
            bspline2d_from_mbspc(&mbspc.poles2d_s2, mbspc)
                .map(|c| Arc::new(fix_tangent_2d(c)) as Arc<dyn Curve2d>)
        } else {
            mbspc.curve2d_s2.clone()
        }
    } else {
        None
    };
    if let Some(c) = c1.as_mut() {
        adjust_u_periodic_curve2d(s1, c);
    }
    if let Some(c) = c2.as_mut() {
        adjust_u_periodic_curve2d(s2, c);
    }
    iss.append_line(Arc::new(bs), c1, c2);
}

fn make_restriction(
    iss: &mut IntSS,
    rl: &crate::geom_int::types::RLine,
    approx1: bool,
    approx2: bool,
) {
    let Some((s1, s2)) = surface_arcs(iss) else {
        return;
    };
    let (c3d, c2d1, c2d2, tol_reached) = treat_rline(rl, &s1, &s2);
    let Some(c3d) = c3d else {
        return;
    };
    iss.bump_tol_3d(tol_reached);
    let mut box1 = BndBox2d::new();
    let mut box2 = BndBox2d::new();
    let (u1f, u1l) = s1.u_range();
    let (v1f, v1l) = s1.v_range();
    let (u2f, u2l) = s2.u_range();
    let (v2f, v2l) = s2.v_range();
    box1.update_point(u1f, v1f);
    box1.update_point(u1l, v1l);
    box2.update_point(u2f, v2f);
    box2.update_point(u2l, v2l);
    let mut an_array = vec![c3d.first_parameter(), c3d.last_parameter()];
    trim_iline_on_surf_boundaries(
        c2d1.as_deref(),
        c2d2.as_deref(),
        &box1,
        &box2,
        &mut an_array,
    );
    let n = an_array.len().saturating_sub(1);
    for an_ind in 0..n {
        let par_f = an_array[an_ind];
        let par_l = an_array[an_ind + 1];
        if par_l - par_f <= PCONFUSION {
            continue;
        }
        let par = 0.5 * (par_f + par_l);
        let mut curv2d1 = None;
        let mut curv2d2 = None;
        if let Some(c) = &c2d1 {
            let pt = c.d0(par);
            if box1.is_out(&pt) {
                continue;
            }
            if approx1 {
                curv2d1 = Some(Arc::new(Geom2dTrimmedCurve::new(c.clone(), par_f, par_l))
                    as Arc<dyn Curve2d>);
            }
        }
        if let Some(c) = &c2d2 {
            let pt = c.d0(par);
            if box2.is_out(&pt) {
                continue;
            }
            if approx2 {
                curv2d2 = Some(Arc::new(Geom2dTrimmedCurve::new(c.clone(), par_f, par_l))
                    as Arc<dyn Curve2d>);
            }
        }
        let curv3d: Arc<dyn Curve> =
            Arc::new(GeomTrimmedCurve::new(c3d.clone(), par_f, par_l));
        iss.append_line(curv3d, curv2d1, curv2d2);
    }
}
