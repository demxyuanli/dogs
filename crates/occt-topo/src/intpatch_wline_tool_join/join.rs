//! `IntPatch_WLineTool::JoinWLines`.
//! Source: `IntPatch_WLineTool.cxx` ~1605-1838.

use occt_core::precision::{Precision, CONFUSION};
use occt_geom::Surface;

use crate::geom_int::GeomIntLine;
use crate::int_tools_wline::PatchPoint;
use crate::intpatch_vparams::compute_vertex_parameters_wline;

use super::helpers::{check_arguments_to_join, is_seam_or_bound};
/// `IntPatch_WLineTool::JoinWLines` (`cxx:1605-1838`).
pub fn join_wlines(
    slin: &mut Vec<GeomIntLine>,
    spnt: &mut Vec<PatchPoint>,
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol3d: f64,
) {
    if slin.is_empty() {
        return;
    }
    let (Some(c1), Some(c2)) = (s1.gp_cylinder(), s2.gp_cylinder()) else {
        // OCCT assumes cylinders at call site; keep no-op if not.
        return;
    };
    let min_rad = 1.0e-3 * c1.radius().min(c2.radius());
    let periods = [
        if s1.is_u_periodic() {
            s1.u_period()
        } else {
            0.0
        },
        if s1.is_v_periodic() {
            s1.v_period()
        } else {
            0.0
        },
        if s2.is_u_periodic() {
            s2.u_period()
        } else {
            0.0
        },
        if s2.is_v_periodic() {
            s2.v_period()
        } else {
            0.0
        },
    ];
    let (u1f, u1l) = s1.u_range();
    let (v1f, v1l) = s1.v_range();
    let (u2f, u2l) = s2.u_range();
    let (v2f, v2l) = s2.v_range();
    let f_bonds = [u1f, v1f, u2f, v2f];
    let l_bonds = [u1l, v1l, u2l, v2l];

    let mut n1 = 0usize;
    while n1 < slin.len() {
        let Some(wl1) = slin[n1].as_wline().cloned() else {
            n1 += 1;
            continue;
        };
        let nb1 = wl1.nb_pnts();
        if nb1 < 2 {
            n1 += 1;
            continue;
        }
        let pnt_f = *wl1.point(1);
        let pnt_l = *wl1.point(nb1);

        let mut pi = 0usize;
        while pi < spnt.len() {
            let cur = spnt[pi].pnt_on_2s();
            if cur.is_same(&pnt_f, CONFUSION, -1.0) || cur.is_same(&pnt_l, CONFUSION, -1.0) {
                spnt.remove(pi);
            } else {
                pi += 1;
            }
        }

        let mut list_fc: Vec<usize> = Vec::new();
        let mut list_lc: Vec<usize> = Vec::new();

        for n2 in 0..slin.len() {
            if n2 == n1 {
                continue;
            }
            let Some(wl2) = slin[n2].as_wline() else {
                continue;
            };
            let nb2 = wl2.nb_pnts();
            if nb2 < 2 {
                continue;
            }
            let pnt_f2 = *wl2.point(1);
            let pnt_l2 = *wl2.point(nb2);

            let mut is_first = false;
            let mut is_last = false;

            let mut sq_f = pnt_f.p.square_distance(&pnt_f2.p);
            let mut sq_l = pnt_f.p.square_distance(&pnt_l2.p);
            let sq_min_f = sq_f.min(sq_l);
            if sq_min_f < Precision::SQUARE_CONFUSION {
                let is_fm = sq_f < sq_l;
                let pt1 = *wl1.point(2);
                let pt2 = if is_fm {
                    *wl2.point(2)
                } else {
                    *wl2.point(nb2 - 1)
                };
                if !is_seam_or_bound(&pt1, &pt2, &pnt_f, &periods, &f_bonds, &l_bonds) {
                    is_first = true;
                }
            }

            sq_f = pnt_l.p.square_distance(&pnt_f2.p);
            sq_l = pnt_l.p.square_distance(&pnt_l2.p);
            let sq_min_l = sq_f.min(sq_l);
            if sq_min_l < Precision::SQUARE_CONFUSION {
                let is_fm = sq_f < sq_l;
                let pt1 = *wl1.point(nb1 - 1);
                let pt2 = if is_fm {
                    *wl2.point(2)
                } else {
                    *wl2.point(nb2 - 1)
                };
                if !is_seam_or_bound(&pt1, &pt2, &pnt_l, &periods, &f_bonds, &l_bonds) {
                    is_last = true;
                }
            }

            if is_first && is_last {
                if sq_min_f < sq_min_l {
                    list_fc.push(n2);
                } else {
                    list_lc.push(n2);
                }
            } else if is_first {
                list_fc.push(n2);
            } else if is_last {
                list_lc.push(n2);
            }
        }

        let is_first_conn = list_fc.len() == 1;
        let is_last_conn = list_lc.len() == 1;
        if !(is_first_conn || is_last_conn) {
            n1 += 1;
            continue;
        }

        let index_wl2 = if is_first_conn { list_fc[0] } else { list_lc[0] };
        let Some(wl2) = slin[index_wl2].as_wline().cloned() else {
            n1 += 1;
            continue;
        };
        let nb2 = wl2.nb_pnts();
        let pnt_f2 = *wl2.point(1);
        let pnt_l2 = *wl2.point(nb2);

        let Some(wl1_mut) = slin[n1].as_wline_mut() else {
            n1 += 1;
            continue;
        };

        if is_first_conn {
            let sq_f = pnt_f.p.square_distance(&pnt_f2.p);
            let sq_l = pnt_f.p.square_distance(&pnt_l2.p);
            let is_fm = sq_f < sq_l;
            let pt1 = *wl1_mut.point(2);
            let pt2 = if is_fm {
                *wl2.point(2)
            } else {
                *wl2.point(nb2 - 1)
            };
            if !check_arguments_to_join(s1, s2, &pnt_f, &pt1.p, &pnt_f.p, &pt2.p, min_rad) {
                n1 += 1;
                continue;
            }
            wl1_mut.clear_vertexes();
            if is_fm {
                for npt in 1..=nb2 {
                    wl1_mut.insert_before(1, *wl2.point(npt));
                }
            } else {
                for npt in (1..=nb2).rev() {
                    wl1_mut.insert_before(1, *wl2.point(npt));
                }
            }
        } else {
            let sq_f = pnt_l.p.square_distance(&pnt_f2.p);
            let sq_l = pnt_l.p.square_distance(&pnt_l2.p);
            let is_fm = sq_f < sq_l;
            let pt1 = *wl1_mut.point(nb1 - 1);
            let pt2 = if is_fm {
                *wl2.point(2)
            } else {
                *wl2.point(nb2 - 1)
            };
            if !check_arguments_to_join(s1, s2, &pnt_l, &pt1.p, &pnt_l.p, &pt2.p, min_rad) {
                n1 += 1;
                continue;
            }
            wl1_mut.clear_vertexes();
            if is_fm {
                for npt in 1..=nb2 {
                    wl1_mut.add(*wl2.point(npt));
                }
            } else {
                for npt in (1..=nb2).rev() {
                    wl1_mut.add(*wl2.point(npt));
                }
            }
        }
        compute_vertex_parameters_wline(wl1_mut, tol3d);
        slin.remove(index_wl2);
        // OCCT: aN1--; then for-loop ++ — stay on same index.
    }
}
