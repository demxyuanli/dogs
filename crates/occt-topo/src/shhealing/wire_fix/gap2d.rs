//! `ShapeFix_Wire::FixGap2d` (`ShapeFix_Wire_1.cxx:893-2005`).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::gp::{GpAx2d, GpDir2d, GpPnt2d};
use occt_core::intres2d::IntRes2dDomain;
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{CONFUSION, PCONFUSION, Precision};
use occt_geom::approx::ApproxCurve2d;
use occt_geom::approx_same_parameter::{u_resolution, v_resolution};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::extrema2d::ExtremaExtCC2d;
use occt_geom2d::geom2d_api_project_point_on_curve::ProjectPointOnCurve2d;
use occt_geom2d::geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use occt_geom2d::line::Geom2dLine;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::{Orientation, ShapeType};
use crate::boptools_2d::replace_pcurve;
use crate::brep_tool::BRepTool;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Face, Vertex, Wire};
use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::transfer_params::copy_nm_vertex_edge;
use crate::shhealing::wire_fix::{
    copy_replace_vertices_with, first_vertex, last_vertex, wire_edges_nb, wire_set_edge_composed,
    WireFixModes,
};
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::is_same;

use super::gaps::{adjust_on_periodic2d, peel_curve2d, wire_is_seam};
use super::reorder_connected::wiredata_storage_index;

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

fn empty_copied_vertex_tol(v: &Vertex, tol: f64) -> Vertex {
    let mut nv = Vertex::new();
    let p = BRepTool::vertex_point(v);
    nv.set_point(p);
    nv.set_tolerance(tol);
    nv.0.set_orientation(v.0.orientation());
    nv.0.set_location(v.0.location());
    let _ = VertexGeom {
        point: p,
        tolerance: tol,
    };
    nv
}

fn set_pcurve_range(edge: &Edge, face: &Face, first: f64, last: f64) {
    let key = GeometryRegistry::shape_key(&face.0);
    GeometryRegistry::global().set_pcurve_range(&edge.0, key, first, last);
}

fn keep_nm_vertices(ctx: &mut SharedReShape, old_e: &Edge, new_e: &Edge) {
    for child in cumulated_children(&old_e.0) {
        if child.shape_type() != ShapeType::Vertex {
            continue;
        }
        let ori = child.orientation();
        if ori != Orientation::Internal && ori != Orientation::External {
            continue;
        }
        let Some(old_v) = Vertex::wrap(child.clone()) else {
            continue;
        };
        if let Some(anew) = copy_nm_vertex_edge(&old_v, new_e, old_e) {
            ctx.replace(&old_v.0, &anew.0);
        }
    }
}

fn convert_pcurve_to_bsp(
    pc: &dyn Curve2d,
    first: f64,
    last: f64,
    face: &Face,
    analyzer_precision: f64,
) -> Option<Geom2dBSplineCurve> {
    if let Some(mut bsp) = pc.bspline_copy2d() {
        let mut fbsp = bsp.first_parameter();
        let mut lbsp = bsp.last_parameter();
        let mut segment = false;
        if first > fbsp {
            fbsp = first;
            segment = true;
        }
        if last < lbsp {
            lbsp = last;
            segment = true;
        }
        if segment {
            let _ = bsp.segment(fbsp, lbsp, PCONFUSION);
        }
        return Some(bsp);
    }
    if pc.gp_circ2d().is_some()
        || pc.gp_elips2d().is_some()
        || pc.gp_hypr2d().is_some()
        || pc.gp_parab2d().is_some()
    {
        let surf = BRepTool::face_surface(face)?;
        let tolu = u_resolution(surf.as_ref(), analyzer_precision);
        let tolv = v_resolution(surf.as_ref(), analyzer_precision);
        let c: Arc<dyn Curve2d> = Arc::from(pc.clone_dyn());
        let conv = ApproxCurve2d::new(c, first, last, tolu, tolv, Shape::C1, 9, 1000).ok()?;
        if conv.is_done() || conv.has_result() {
            return conv.curve().cloned();
        }
        return None;
    }
    let trimmed: Arc<dyn Curve2d> = if !pc.is_periodic() {
        let f = first.max(pc.first_parameter());
        let l = last.min(pc.last_parameter());
        Arc::new(Geom2dTrimmedCurve::new(Arc::from(pc.clone_dyn()), f, l))
    } else {
        Arc::new(Geom2dTrimmedCurve::new(
            Arc::from(pc.clone_dyn()),
            first,
            last,
        ))
    };
    curve_to_bspline_curve_bspl(trimmed.as_ref(), DEFAULT_PARAMETERISATION)
        .or_else(|| curve_to_bspline_curve_bspl(trimmed.as_ref(), ParameterisationType::TgtThetaOver2))
}

fn domain_for_pcurve(pc: &dyn Curve2d, first: f64, last: f64, reversed: bool) -> (f64, f64) {
    let mut domfirst = first;
    let mut domlast = last;
    if pc.bspline_poles2d().is_some() || pc.bezier_nb_poles().is_some() {
        domfirst = pc.first_parameter();
        domlast = pc.last_parameter();
    } else if pc.gp_lin2d().is_some() || pc.gp_parab2d().is_some() || pc.gp_hypr2d().is_some() {
        let diff = domlast - domfirst;
        if reversed {
            domfirst -= 10.0 * diff;
        } else {
            domlast += 10.0 * diff;
        }
    } else if pc.gp_circ2d().is_some() || pc.gp_elips2d().is_some() {
        domfirst = 0.0;
        domlast = TAU;
    }
    (domfirst, domlast)
}

#[allow(clippy::too_many_arguments)]
fn pick_intersection(
    inter: &Geom2dIntGInter,
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast2: f64,
    cpnt1: &GpPnt2d,
    cpnt2: &GpPnt2d,
    gap: f64,
) -> Option<(f64, f64)> {
    let mut index1 = 0i32;
    let mut index2 = 0i32;
    let mut flag1 = 0i32;
    let mut flag2 = 0i32;
    let mut pardist1 = -1.0_f64;
    let mut pardist2 = -1.0_f64;

    for i in 1..=inter.nb_points() {
        let ip = inter.point(i);
        let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
        let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
        let pardist = (cfirst1 - u1).abs();
        if pardist1 < 0.0 || pardist1 > pardist {
            index1 = i as i32;
            pardist1 = pardist;
            flag1 = 0;
        }
        let pardist = (clast2 - u2).abs();
        if pardist2 < 0.0 || pardist2 > pardist {
            index2 = i as i32;
            pardist2 = pardist;
            flag2 = 0;
        }
    }
    for i in 1..=inter.nb_segments() {
        let is = inter.segment(i);
        for j in 1..=2 {
            let has = if j == 1 {
                is.has_first_point()
            } else {
                is.has_last_point()
            };
            if !has {
                continue;
            }
            let ip = if j == 1 {
                *is.first_point()
            } else {
                *is.last_point()
            };
            let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
            let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
            let pardist = (cfirst1 - u1).abs();
            if pardist1 < 0.0 || pardist1 > pardist {
                flag1 = j;
                index1 = i as i32;
                pardist1 = pardist;
            }
            let pardist = (clast2 - u2).abs();
            if pardist2 < 0.0 || pardist2 > pardist {
                flag2 = j;
                index2 = i as i32;
                pardist2 = pardist;
            }
        }
    }
    if index1 == 0 && index2 == 0 {
        return None;
    }
    if index1 == 0 {
        index1 = index2;
        flag1 = flag2;
    }
    if index2 == 0 {
        index2 = index1;
        flag2 = flag1;
    }
    if index1 != index2 || flag1 != flag2 {
        let pt1 = point_from_inter(inter, index1, flag1);
        let pt2 = point_from_inter(inter, index2, flag2);
        let mpnt = GpPnt2d::new(
            (cpnt1.x() + cpnt2.x()) * 0.5,
            (cpnt1.y() + cpnt2.y()) * 0.5,
        );
        if pt2.distance(&mpnt) < pt1.distance(&mpnt) {
            index1 = index2;
            flag1 = flag2;
        }
    }
    let ip = point_ip_from_inter(inter, index1, flag1);
    let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
    let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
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
        Some((u1, u2))
    } else {
        None
    }
}

fn point_from_inter(inter: &Geom2dIntGInter, index: i32, flag: i32) -> GpPnt2d {
    *point_ip_from_inter(inter, index, flag).value()
}

fn point_ip_from_inter(
    inter: &Geom2dIntGInter,
    index: i32,
    flag: i32,
) -> occt_core::intres2d::IntRes2dIntersectionPoint {
    if flag == 0 {
        inter.point(index as usize)
    } else {
        let is = inter.segment(index as usize);
        if flag == 1 {
            *is.first_point()
        } else {
            *is.last_point()
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn project_gap2d(
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    cpnt1: &GpPnt2d,
    cpnt2: &GpPnt2d,
    domfirst1: f64,
    domlast1: f64,
    domfirst2: f64,
    domlast2: f64,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast1: f64,
    cfirst2: f64,
    clast2: f64,
    ipar1: f64,
    ipar2: f64,
    gap: f64,
) -> Option<(f64, f64)> {
    let c1: Arc<dyn Curve2d> = Arc::from(pc1.clone_dyn());
    let c2: Arc<dyn Curve2d> = Arc::from(pc2.clone_dyn());
    let mut u1 = ipar1;
    let mut u2 = ipar2;
    let mut ipnt1 = *cpnt1;
    let mut ipnt2 = *cpnt2;

    let proj1 = ProjectPointOnCurve2d::with_curve_range(cpnt2, &c1, domfirst1, domlast1);
    if proj1.nb_points() > 0 {
        let mut index = 1usize;
        let mut mindist = -1.0_f64;
        for i in 1..=proj1.nb_points() {
            let dist = cpnt2.distance(&proj1.point(i).unwrap_or(*cpnt2));
            if mindist < 0.0 || mindist > dist {
                index = i;
                mindist = dist;
            }
            if let Some(p) = proj1.point(index) {
                ipnt1 = p;
            }
            if let Some(u) = proj1.parameter(index) {
                u1 = u;
            }
        }
    }
    let proj2 = ProjectPointOnCurve2d::with_curve_range(cpnt1, &c2, domfirst2, domlast2);
    if proj2.nb_points() > 0 {
        let mut index = 1usize;
        let mut mindist = -1.0_f64;
        for i in 1..=proj2.nb_points() {
            let dist = cpnt1.distance(&proj2.point(i).unwrap_or(*cpnt1));
            if mindist < 0.0 || mindist > dist {
                index = i;
                mindist = dist;
            }
            if let Some(p) = proj2.point(index) {
                ipnt2 = p;
            }
            if let Some(u) = proj2.parameter(index) {
                u2 = u;
            }
        }
    }
    u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, u1);
    u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, u2);

    // cxx:1501-1504
    let special = (((reversed1 && u1 > clast1) || (!reversed1 && u1 < clast1))
        && ((reversed2 && u2 < cfirst2) || (!reversed2 && u2 > cfirst2)))
        || (((reversed1 && u1 < clast1) || (!reversed1 && u1 > clast1))
            && ((reversed2 && u2 > cfirst2) || (!reversed2 && u2 < cfirst2)));

    let (mut u1, mut u2) = if special {
        let mpnt = GpPnt2d::new(
            (cpnt1.x() + cpnt2.x()) * 0.5,
            (cpnt1.y() + cpnt2.y()) * 0.5,
        );
        let mut u1m = ipar1;
        let mut u2m = ipar2;
        let proj1 = ProjectPointOnCurve2d::with_curve_range(&mpnt, &c1, domfirst1, domlast1);
        if proj1.nb_points() > 0 {
            let mut index = 1usize;
            let mut mindist = -1.0_f64;
            for i in 1..=proj1.nb_points() {
                let dist = mpnt.distance(&proj1.point(i).unwrap_or(mpnt));
                if mindist < 0.0 || mindist > dist {
                    index = i;
                    mindist = dist;
                }
                if let Some(u) = proj1.parameter(index) {
                    u1m = u;
                }
            }
        }
        let proj2 = ProjectPointOnCurve2d::with_curve_range(&mpnt, &c2, domfirst2, domlast2);
        if proj2.nb_points() > 0 {
            let mut index = 1usize;
            let mut mindist = -1.0_f64;
            for i in 1..=proj2.nb_points() {
                let dist = mpnt.distance(&proj2.point(i).unwrap_or(mpnt));
                if mindist < 0.0 || mindist > dist {
                    index = i;
                    mindist = dist;
                }
                if let Some(u) = proj2.parameter(index) {
                    u2m = u;
                }
            }
        }
        (u1m, u2m)
    } else if cpnt1.distance(&ipnt2) < cpnt2.distance(&ipnt1) {
        (ipar1, u2)
    } else {
        (u1, ipar2)
    };

    u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, u1);
    u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, u2);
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
        Some((u1, u2))
    } else {
        None
    }
}


#[allow(clippy::too_many_arguments)]
fn clip_to_surface_bounds(
    face: &Face,
    inter: &mut Geom2dIntGInter,
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    ipar1: &mut f64,
    ipar2: &mut f64,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast2: f64,
    preci: f64,
    tolint: f64,
) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    let (mut umin, mut umax) = surf.u_range();
    let (mut vmin, mut vmax) = surf.v_range();
    if Precision::is_infinite(umin)
        || Precision::is_infinite(umax)
        || Precision::is_infinite(vmin)
        || Precision::is_infinite(vmax)
    {
        let (fumin, fumax, fvmin, fvmax) = BRepTool::uv_bounds(face);
        if Precision::is_infinite(umin) {
            umin = fumin - preci;
        }
        if Precision::is_infinite(umax) {
            umax = fumax + preci;
        }
        if Precision::is_infinite(vmin) {
            vmin = fvmin - preci;
        }
        if Precision::is_infinite(vmax) {
            vmax = fvmax + preci;
        }
    }

    for j in 1..=2 {
        if j == 1 && *ipar1 >= first1 && *ipar1 <= last1 {
            continue;
        }
        if j == 2 && *ipar2 >= first2 && *ipar2 <= last2 {
            continue;
        }
        let mut ipnt = if j == 1 {
            pc1.d0(*ipar1)
        } else {
            pc2.d0(*ipar2)
        };
        for k in 1..=2 {
            let u = ipnt.x();
            let v = ipnt.y();
            let mut out = true;
            let (p1, p2) = if k == 1 {
                if u < umin {
                    (GpPnt2d::new(umin, vmin), GpPnt2d::new(umin, vmax))
                } else if u > umax {
                    (GpPnt2d::new(umax, vmin), GpPnt2d::new(umax, vmax))
                } else {
                    out = false;
                    (GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.0, 0.0))
                }
            } else if v < vmin {
                (GpPnt2d::new(umin, vmin), GpPnt2d::new(umax, vmin))
            } else if v > vmax {
                (GpPnt2d::new(umin, vmax), GpPnt2d::new(umax, vmax))
            } else {
                out = false;
                (GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.0, 0.0))
            };
            if !out {
                continue;
            }
            let Ok(dir) = GpDir2d::new(p2.x() - p1.x(), p2.y() - p1.y()) else {
                continue;
            };
            let lin = Geom2dLine::new(GpAx2d::new(p1, dir));
            let dlin = IntRes2dDomain::bounded(&p1, 0.0, tolint, &p2, p1.distance(&p2), tolint);
            let (pc, fpar, lpar) = if j == 1 {
                if cfirst1 < *ipar1 {
                    (pc1, cfirst1, *ipar1)
                } else {
                    (pc1, *ipar1, cfirst1)
                }
            } else if clast2 < *ipar2 {
                (pc2, clast2, *ipar2)
            } else {
                (pc2, *ipar2, clast2)
            };
            let domc = IntRes2dDomain::bounded(
                &pc.d0(fpar),
                fpar,
                tolint,
                &pc.d0(lpar),
                lpar,
                tolint,
            );
            inter.perform(&lin, &dlin, pc, &domc, tolint, tolint);
            if inter.is_done() && (inter.nb_points() > 0 || inter.nb_segments() > 0) {
                let mut index = 1usize;
                let mut flag = 0i32;
                let mut mindist = -1.0_f64;
                for i in 1..=inter.nb_points() {
                    let uu = adjust_on_periodic2d(
                        pc,
                        if j == 1 { reversed1 } else { !reversed2 },
                        fpar,
                        lpar,
                        inter.point(i).param_on_second(),
                    );
                    let dist = if j == 1 {
                        (cfirst1 - uu).abs()
                    } else {
                        (clast2 - uu).abs()
                    };
                    if mindist < 0.0 || mindist > dist {
                        index = i;
                        mindist = dist;
                        flag = 0;
                    }
                }
                for i in 1..=inter.nb_segments() {
                    let is = inter.segment(i);
                    for jj in 1..=2 {
                        let has = if jj == 1 {
                            is.has_first_point()
                        } else {
                            is.has_last_point()
                        };
                        if !has {
                            continue;
                        }
                        let ip = if jj == 1 {
                            *is.first_point()
                        } else {
                            *is.last_point()
                        };
                        let uu = adjust_on_periodic2d(
                            pc,
                            if j == 1 { reversed1 } else { !reversed2 },
                            fpar,
                            lpar,
                            ip.param_on_second(),
                        );
                        let dist = if j == 1 {
                            (cfirst1 - uu).abs()
                        } else {
                            (clast2 - uu).abs()
                        };
                        if mindist < 0.0 || mindist > dist {
                            flag = jj;
                            index = i;
                            mindist = dist;
                        }

                    }
                }
                let ip = if flag == 0 {
                    inter.point(index)
                } else {
                    let is = inter.segment(index);
                    if flag == 1 {
                        *is.first_point()
                    } else {
                        *is.last_point()
                    }
                };
                let uu = adjust_on_periodic2d(
                    pc,
                    if j == 1 { reversed1 } else { !reversed2 },
                    fpar,
                    lpar,
                    ip.param_on_second(),
                );
                if j == 1 && (cfirst1 - uu).abs() > PCONFUSION {
                    *ipar1 = uu;
                    ipnt = *ip.value();
                }
                if j == 2 && (clast2 - uu).abs() > PCONFUSION {
                    *ipar2 = uu;
                    ipnt = *ip.value();
                }
            }
        }
        if j == 1 {
            if reversed1 {
                if *ipar1 > first1 {
                    *ipar1 = first1;
                }
            } else if *ipar1 < last1 {
                *ipar1 = last1;
            }
        } else if reversed2 {
            if *ipar2 < last2 {
                *ipar2 = last2;
            }
        } else if *ipar2 > first2 {
            *ipar2 = first2;
        }
    }
}
