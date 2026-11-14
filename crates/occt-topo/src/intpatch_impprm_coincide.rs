//! ImpPrm restriction/walking coincidence filter.
//! Source: `IntPatch_ImpPrmIntersection.cxx:1817-1913`, `CheckSegmSegm` /
//! `IsCoincide` (`cxx:3737-3892`).

use occt_core::gp::{GpDir2d, GpPnt2d};
use occt_core::precision::ANGULAR;
use occt_geom::Surface;

use crate::geom_int::{GeomIntLine, RestrictionArc};
use crate::int_tools_wline::{u_resolution, v_resolution};
use super::surf_func::SurfFunction;

/// `CheckSegmSegm` (`cxx:3737-3753`).
fn check_segm_segm(ref_f: f64, ref_l: f64, par_f: f64, par_l: f64) -> bool {
    if par_f < ref_f || par_f > ref_l {
        return false;
    }
    if par_l < ref_f || par_l > ref_l {
        return false;
    }
    true
}

fn arc_dir(arc: &RestrictionArc) -> GpDir2d {
    let (p0, d) = arc.d1(arc.first);
    let _ = p0;
    GpDir2d::new(d.x(), d.y()).unwrap_or_else(|_| GpDir2d::new(1.0, 0.0).expect("x"))
}

fn arc_line_distance(a: &RestrictionArc, b: &RestrictionArc) -> f64 {
    // Isolines of the UV box: distance between parallel lines.
    let pa = a.value(a.first);
    let (_t, proj) = b.project_uv(pa);
    pa.distance(&proj)
}

fn lin2d_param(arc: &RestrictionArc, p: GpPnt2d) -> f64 {
    arc.project_uv(p).0
}

fn lin2d_value(arc: &RestrictionArc, t: f64) -> GpPnt2d {
    arc.value(t)
}

/// `IsCoincide` (`cxx:3763-3892`).
pub(crate) fn is_coincide(
    func: &mut SurfFunction<'_>,
    line: &GeomIntLine,
    the_arc: &RestrictionArc,
    is_surface1_using: bool,
    toler3d: f64,
    toler2d: f64,
    period: f64,
) -> bool {
    const COEFFS: [f64; 7] = [
        0.02447174185,
        0.09549150281,
        0.20610737385,
        0.34549150281,
        0.5,
        0.65450849719,
        0.79389262615,
    ];

    if let GeomIntLine::Restriction(rl) = line {
        let Some(an_arc) = rl.uv_arc.as_ref() else {
            // Non-isoline restriction: OCCT returns false when GetType != Line.
            return false;
        };
        let lin1 = arc_dir(the_arc);
        let lin2 = arc_dir(an_arc);
        if !lin1.is_parallel(&lin2, ANGULAR) {
            return false;
        }
        let a_dist = arc_line_distance(the_arc, an_arc);
        if a_dist < toler2d || (a_dist - period).abs() < toler2d {
            let a_rf = the_arc.first;
            let a_rl = the_arc.last;
            let a_parf = an_arc.first;
            let a_parl = an_arc.last;
            let a_p1 = lin2d_value(an_arc, a_parf);
            let a_p2 = lin2d_value(an_arc, a_parl);
            let a_param1 = lin2d_param(the_arc, a_p1);
            let a_param2 = lin2d_param(the_arc, a_p2);
            if check_segm_segm(a_rf, a_rl, a_param1, a_param2) {
                return true;
            }
            return check_segm_segm(a_param1, a_param2, a_rf, a_rl);
        }
        return false;
    }

    let points: &[crate::int_tools_wline::PntOn2S] = match line {
        GeomIntLine::Walking(w) => &w.points,
        GeomIntLine::Restriction(r) => &r.points,
        _ => return false,
    };
    let a_uaf = the_arc.first;
    let a_ual = the_arc.last;

    for a_pt in points {
        let (a_uf, a_vf) = if is_surface1_using {
            a_pt.parameters_on_s1()
        } else {
            a_pt.parameters_on_s2()
        };
        let a_ploc = GpPnt2d::new(a_uf, a_vf);
        let a_r_param = lin2d_param(the_arc, a_ploc);
        if a_r_param < a_uaf || a_r_param > a_ual {
            return false;
        }
        let a_pmin = lin2d_value(the_arc, a_r_param);
        let a_dist = a_ploc.distance(&a_pmin);
        if a_dist < toler2d || (a_dist - period).abs() < toler2d {
            continue;
        }
        let a_ul = a_pmin.x();
        let a_vl = a_pmin.y();
        let d_u = a_ul - a_uf;
        let d_v = a_vl - a_vf;
        for c in COEFFS {
            let a_u = a_uf + c * d_u;
            let a_v = a_vf + c * d_v;
            let _ = func.value(a_u, a_v);
            if func.root().abs() > toler3d {
                return false;
            }
        }
    }
    true
}

/// Perform tail coincide filter (`cxx:1817-1913`).
pub(crate) fn remove_coinciding_lines(
    slin: &mut Vec<GeomIntLine>,
    func: &mut SurfFunction<'_>,
    other_surf: &dyn Surface,
    tol_tang: f64,
) {
    let a_tol3d = func.tolerance().max(tol_tang);
    let mut i = 0usize;
    while i < slin.len() {
        let (an_arc, arc_on_s1) = match &slin[i] {
            GeomIntLine::Restriction(rl1) => match rl1.uv_arc {
                Some(a) => (a, rl1.arc_on_s1),
                None => break,
            },
            // Walking-Walking cases are not supported (`cxx:1822-1826`).
            _ => break,
        };
        // Restriction line must be isoline (`cxx:1830-1837`).
        let a_dir = arc_dir(&an_arc);
        let mut is_first_deleted = false;
        let mut j = i + 1;
        while j < slin.len() {
            let skip = match &slin[j] {
                GeomIntLine::Restriction(rl2) => rl2.uv_arc.is_none(),
                GeomIntLine::Walking(_) => false,
                _ => true,
            };
            if skip {
                j += 1;
                continue;
            }

            let mut a_tol2d = u_resolution(other_surf, a_tol3d);
            let mut a_period = if other_surf.is_v_periodic() {
                other_surf.v_period()
            } else {
                0.0
            };
            if a_dir.x().abs() < 0.5 {
                a_tol2d = v_resolution(other_surf, a_tol3d);
                a_period = if other_surf.is_u_periodic() {
                    other_surf.u_period()
                } else {
                    0.0
                };
            }

            let coincide = is_coincide(
                func,
                &slin[j],
                &an_arc,
                arc_on_s1,
                a_tol3d,
                a_tol2d,
                a_period,
            );
            if coincide {
                let delete_j = match &slin[j] {
                    GeomIntLine::Walking(_) => true,
                    GeomIntLine::Restriction(rl2) => {
                        if let Some(an_arc2) = rl2.uv_arc {
                            let a_range2 = an_arc2.last - an_arc2.first;
                            let a_range1 = an_arc.last - an_arc.first;
                            if a_range2 > a_range1 {
                                is_first_deleted = true;
                                false
                            } else {
                                true
                            }
                        } else {
                            false
                        }
                    }
                    _ => false,
                };
                if is_first_deleted {
                    break;
                }
                if delete_j {
                    slin.remove(j);
                    continue;
                }
            }
            j += 1;
        }
        if is_first_deleted {
            slin.remove(i);
            continue;
        }
        i += 1;
    }
}
