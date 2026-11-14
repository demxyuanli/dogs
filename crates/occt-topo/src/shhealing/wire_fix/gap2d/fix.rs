//! `ShapeFix_Wire::FixGap2d` main body (`ShapeFix_Wire_1.cxx:893-2005`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::gp::GpPnt2d;
use occt_core::intres2d::IntRes2dDomain;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::extrema2d::ExtremaExtCC2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::Orientation;
use crate::boptools_2d::replace_pcurve;
use crate::shape::{Edge, Face, Wire};
use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::wire_fix::{
    copy_replace_vertices_with, first_vertex, last_vertex, wire_edges_nb, wire_set_edge_composed,
    WireFixModes,
};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::is_same;

use super::super::gaps::{adjust_on_periodic2d, peel_curve2d, wire_is_seam};
use super::super::reorder_connected::wiredata_storage_index;
use super::clip_bounds::clip_to_surface_bounds;
use super::intersection::pick_intersection;
use super::pcurve_tools::{
    convert_pcurve_to_bsp, domain_for_pcurve, empty_copied_vertex_tol, keep_nm_vertices,
    set_pcurve_range,
};
use super::project::project_gap2d;
/// `ShapeFix_Wire::FixGap2d` (`cxx:893-2005`).
pub fn fix_gap2d(
    wire: &mut Wire,
    face: &Face,
    ctx: &mut SharedReShape,
    analyzer_precision: f64,
    num: usize,
    convert: bool,
    _modes: &WireFixModes,
) -> i32 {
    let mut last_status = SHAPEEXTEND_OK;
    let preci = PCONFUSION;
    let nb = wire_edges_nb(wire);
    if nb < 1 {
        return last_status;
    }
    let n2 = if num > 0 { num } else { nb };
    let n1 = if n2 > 1 { n2 - 1 } else { nb };
    let edges = crate::topo_tools::edges_of_wire(wire);
    if n1 == 0 || n2 == 0 || n1 > edges.len() || n2 > edges.len() {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    }

    let e1_raw = edges[n1 - 1].clone();
    let e2_raw = edges[n2 - 1].clone();
    let tmp1 = ctx.apply(&e1_raw.0);
    let tmp2 = ctx.apply(&e2_raw.0);
    let Some(e1) = Edge::wrap(tmp1) else {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    };
    let Some(e2) = Edge::wrap(tmp2) else {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    };

    let Some((pc1_full, cfirst1, clast1)) = ShapeAnalysisEdge::pcurve(&e1, face, true) else {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    };
    let Some((pc2_full, cfirst2, clast2)) = ShapeAnalysisEdge::pcurve(&e2, face, true) else {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    };
    if wire_is_seam(&edges, n1) || wire_is_seam(&edges, n2) {
        last_status |= SHAPEEXTEND_FAIL1;
        return last_status;
    }

    let cpnt1 = pc1_full.d0(clast1);
    let cpnt2 = pc2_full.d0(cfirst2);
    let gap = cpnt1.distance(&cpnt2);
    if gap <= preci {
        return last_status;
    }

    let reversed1 = e1.0.orientation() == Orientation::Reversed;
    let reversed2 = e2.0.orientation() == Orientation::Reversed;

    let (mut first1, mut last1) = if reversed1 {
        (clast1, cfirst1)
    } else {
        (cfirst1, clast1)
    };
    let (mut first2, mut last2) = if reversed2 {
        (clast2, cfirst2)
    } else {
        (cfirst2, clast2)
    };

    let (mut pc1, trimmed1, _o1) = peel_curve2d(pc1_full);
    let (mut pc2, trimmed2, _o2) = peel_curve2d(pc2_full);

    let mut done1 = false;
    let mut done2 = false;

    if convert {
        let nbcurv = if n1 == n2 { 1 } else { 2 };
        let mut bsp1: Option<Geom2dBSplineCurve> = None;
        let mut bsp2: Option<Geom2dBSplineCurve> = None;
        for j in 1..=nbcurv {
            let (pc, first, last) = if j == 1 {
                (pc1.as_ref(), first1, last1)
            } else {
                (pc2.as_ref(), first2, last2)
            };
            let bsp = convert_pcurve_to_bsp(pc, first, last, face, analyzer_precision);
            if j == 1 {
                bsp1 = bsp;
            } else {
                bsp2 = bsp;
            }
        }

        let mut mpnt = GpPnt2d::new(
            (cpnt1.x() + cpnt2.x()) * 0.5,
            (cpnt1.y() + cpnt2.y()) * 0.5,
        );
        if bsp1.is_none() {
            mpnt = cpnt1;
        } else if bsp2.is_none() {
            mpnt = cpnt2;
        }

        if let Some(mut bsp) = bsp1 {
            if bsp.degree() == 1 {
                let _ = bsp.increase_degree(2);
            }
            if n1 == n2 {
                bsp.set_pole(1, &mpnt);
                let np = bsp.nb_poles();
                bsp.set_pole(np, &mpnt);
            } else if reversed1 {
                bsp.set_pole(1, &mpnt);
            } else {
                let np = bsp.nb_poles();
                bsp.set_pole(np, &mpnt);
            }
            first1 = bsp.first_parameter();
            last1 = bsp.last_parameter();
            pc1 = Arc::new(bsp);
            done1 = true;
        }
        if let Some(mut bsp) = bsp2 {
            if bsp.degree() == 1 {
                let _ = bsp.increase_degree(2);
            }
            if reversed2 {
                let np = bsp.nb_poles();
                bsp.set_pole(np, &mpnt);
            } else {
                bsp.set_pole(1, &mpnt);
            }
            first2 = bsp.first_parameter();
            last2 = bsp.last_parameter();
            pc2 = Arc::new(bsp);
            done2 = true;
        }
    } else if n1 == n2 {
        if pc1.gp_circ2d().is_some() || pc1.gp_elips2d().is_some() {
            let diff = PI - (clast1 - cfirst2).abs() * 0.5;
            first1 -= diff;
            last1 += diff;
            done1 = true;
        }
    } else {
        let (domfirst1, domlast1) =
            domain_for_pcurve(pc1.as_ref(), first1, last1, reversed1);
        let (domfirst2, domlast2) =
            domain_for_pcurve(pc2.as_ref(), first2, last2, reversed2);

        let mut ipar1 = clast1;
        let mut ipar2 = cfirst2;
        let tolint = PCONFUSION;

        let mut inter = Geom2dIntGInter::new();
        let dom1 = IntRes2dDomain::bounded(
            &pc1.d0(domfirst1),
            domfirst1,
            tolint,
            &pc1.d0(domlast1),
            domlast1,
            tolint,
        );
        let dom2 = IntRes2dDomain::bounded(
            &pc2.d0(domfirst2),
            domfirst2,
            tolint,
            &pc2.d0(domlast2),
            domlast2,
            tolint,
        );
        inter.perform(pc1.as_ref(), &dom1, pc2.as_ref(), &dom2, tolint, tolint);
        if inter.is_done() && (inter.nb_points() > 0 || inter.nb_segments() > 0) {
            if let Some((u1, u2)) = pick_intersection(
                &inter,
                pc1.as_ref(),
                pc2.as_ref(),
                reversed1,
                reversed2,
                first1,
                last1,
                first2,
                last2,
                cfirst1,
                clast2,
                &cpnt1,
                &cpnt2,
                gap,
            ) {
                ipar1 = u1;
                ipar2 = u2;
                done1 = true;
                done2 = true;
            }
        }

        if !done1 {
            let extr = ExtremaExtCC2d::new_range(
                pc1.as_ref(),
                pc2.as_ref(),
                domfirst1,
                domlast1,
                domfirst2,
                domlast2,
            );
            if extr.nb_ext() > 0 {
                let mut best = 1usize;
                let mut best_d = extr.square_distance(1);
                for i in 2..=extr.nb_ext() {
                    let d = extr.square_distance(i);
                    if d < best_d {
                        best_d = d;
                        best = i;
                    }
                }
                let (mut u1, _, mut u2, _) = extr.points(best);
                u1 = adjust_on_periodic2d(pc1.as_ref(), reversed1, first1, last1, u1);
                u2 = adjust_on_periodic2d(pc2.as_ref(), !reversed2, first2, last2, u2);
                let p1 = pc1.d0(u1);
                let p2 = pc2.d0(u2);
                if p1.distance(&p2) <= gap
                    && (cfirst1 - u1).abs() > PCONFUSION
                    && (clast2 - u2).abs() > PCONFUSION
                    && (((u1 > first1) && (u1 < last1))
                        || ((u2 > first2) && (u2 < last2))
                        || (cpnt1.distance(&p1) <= gap)
                        || (cpnt2.distance(&p2) <= gap))
                {
                    ipar1 = u1;
                    ipar2 = u2;
                    done1 = true;
                    done2 = true;
                }
            }
        }

        if !done1 {
            if let Some((u1, u2)) = project_gap2d(
                pc1.as_ref(),
                pc2.as_ref(),
                &cpnt1,
                &cpnt2,
                domfirst1,
                domlast1,
                domfirst2,
                domlast2,
                reversed1,
                reversed2,
                first1,
                last1,
                first2,
                last2,
                cfirst1,
                clast1,
                cfirst2,
                clast2,
                ipar1,
                ipar2,
                gap,
            ) {
                ipar1 = u1;
                ipar2 = u2;
                done1 = true;
                done2 = true;
            }
        }

        if done1
            && (ipar1 < first1 || ipar1 > last1 || ipar2 < first2 || ipar2 > last2)
        {
            clip_to_surface_bounds(
                face,
                &mut inter,
                pc1.as_ref(),
                pc2.as_ref(),
                &mut ipar1,
                &mut ipar2,
                reversed1,
                reversed2,
                first1,
                last1,
                first2,
                last2,
                cfirst1,
                clast2,
                preci,
                tolint,
            );
        }

        if done1 {
            if (ipar1 - clast1).abs() <= f64::EPSILON {
                done1 = false;
            } else {
                if reversed1 {
                    first1 = ipar1;
                } else {
                    last1 = ipar1;
                }
                if trimmed1 {
                    pc1 = Arc::new(Geom2dTrimmedCurve::new(pc1, first1, last1));
                }
            }
        }
        if done2 {
            if (ipar2 - cfirst2).abs() <= f64::EPSILON {
                done2 = false;
            } else {
                if reversed2 {
                    last2 = ipar2;
                } else {
                    first2 = ipar2;
                }
                if trimmed2 {
                    pc2 = Arc::new(Geom2dTrimmedCurve::new(pc2, first2, last2));
                }
            }
        }
    }

    if done1 || done2 {
        let Some(v1) = last_vertex(&e1) else {
            return last_status;
        };
        let Some(v2) = first_vertex(&e2) else {
            return last_status;
        };
        let new_v2 = empty_copied_vertex_tol(&v2, CONFUSION);
        ctx.replace(&v2.0, &new_v2.0);
        let new_v1 = if is_same(&v1.0, &v2.0) {
            let mut v = new_v2.clone();
            v.0.set_orientation(Orientation::Reversed);
            v
        } else {
            let nv = empty_copied_vertex_tol(&v1, CONFUSION);
            ctx.replace(&v1.0, &nv.0);
            nv
        };

        if done1 {
            let new_e1 = copy_replace_vertices_with(&e1, None, Some(&new_v1));
            replace_pcurve(&new_e1, face, pc1);
            set_pcurve_range(&new_e1, face, first1, last1);
            GeometryRegistry::global().set_edge_tolerance(&new_e1.0, CONFUSION);
            GeometryRegistry::global().set_same_range(&new_e1.0, false);
            keep_nm_vertices(ctx, &e1, &new_e1);
            ctx.replace(&e1.0, &new_e1.0);
            let slot = wiredata_storage_index(wire, n1, nb);
            wire_set_edge_composed(wire, slot, &new_e1);
        }
        if done2 {
            let new_e2 = copy_replace_vertices_with(&e2, Some(&new_v2), None);
            replace_pcurve(&new_e2, face, pc2);
            set_pcurve_range(&new_e2, face, first2, last2);
            GeometryRegistry::global().set_edge_tolerance(&new_e2.0, CONFUSION);
            GeometryRegistry::global().set_same_range(&new_e2.0, false);
            keep_nm_vertices(ctx, &e2, &new_e2);
            ctx.replace(&e2.0, &new_e2.0);
            let slot = wiredata_storage_index(wire, n2, nb);
            wire_set_edge_composed(wire, slot, &new_e2);
        }
        last_status |= SHAPEEXTEND_DONE1;
    } else if convert {
        last_status |= SHAPEEXTEND_FAIL2;
    }

    last_status
}
