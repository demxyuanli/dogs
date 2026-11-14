//! GLine / Circle / Ellipse branch of `GeomInt_LineConstructor`.

use std::f64::consts::PI;

use occt_core::elib::clib;
use occt_core::gp::{GpPnt, GpPnt2d};
use occt_core::precision::PCONFUSION;

use crate::fclass2d::FaceState;
use crate::geom_int::line_tool;
use crate::geom_int::quadric::{adjust_periodic_uv, surface_parameters};
use crate::geom_int::types::{GLineKind, GeomIntLine, IntPatchIType};
use crate::geom_int::LineConstructor;
use crate::int_tools_wline::PatchPoint;

const TWO_PI: f64 = PI + PI;

pub(crate) fn perform_gline(ctor: &mut LineConstructor, line: &GeomIntLine, tol: f64) {
    ctor.seqp_mut().clear();
    let typl = line.arc_type();
    if typl == IntPatchIType::Circle || typl == IntPatchIType::Ellipse {
        treat_circle(ctor, line, tol);
        ctor.set_done(true);
        return;
    }
    let nbvtx = line_tool::nb_vertex(line);
    let mut intrvtested = false;
    let Some(gline) = line.as_gline() else {
        ctor.set_done(true);
        return;
    };
    let Some((s1, s2)) = ctor.surface_arcs() else {
        ctor.set_done(false);
        return;
    };
    let Some((d1, d2)) = ctor.domain_clones() else {
        ctor.set_done(false);
        return;
    };
    let s1 = s1.as_ref();
    let s2 = s2.as_ref();
    for i in 1..nbvtx {
        let firstp = line_tool::vertex(line, i).parameter_on_line();
        let lastp = line_tool::vertex(line, i + 1).parameter_on_line();
        if (firstp - lastp).abs() > PCONFUSION {
            intrvtested = true;
            let pmid = (firstp + lastp) * 0.5;
            if let Some(p) = gline_point(typl, gline, pmid) {
                if let Some((mut u1, mut v1)) = surface_parameters(s1, &p) {
                    if let Some((mut u2, mut v2)) = surface_parameters(s2, &p) {
                        adjust_periodic_uv(s1, s2, &mut u1, &mut v1, &mut u2, &mut v2);
                        if d1.classify(GpPnt2d::new(u1, v1), tol) != FaceState::Out
                            && d2.classify(GpPnt2d::new(u2, v2), tol) != FaceState::Out
                        {
                            ctor.seqp_mut().push(firstp);
                            ctor.seqp_mut().push(lastp);
                        }
                    }
                }
            }
        }
    }
    if !intrvtested {
        ctor.seqp_mut().push(line_tool::line_tool_first_parameter(line));
        ctor.seqp_mut().push(line_tool::line_tool_last_parameter(line));
    }
    ctor.set_done(true);
}

fn treat_circle(ctor: &mut LineConstructor, line: &GeomIntLine, tol: f64) {
    let kind = line.arc_type();
    let Some(gline) = line.as_gline() else {
        return;
    };
    if reject_micro_circle(gline, kind, tol) {
        return;
    }
    let nb_vtx = gline.nb_vertex();
    if nb_vtx <= 0 {
        ctor.seqp_mut().push(line_tool::line_tool_first_parameter(line));
        ctor.seqp_mut().push(line_tool::line_tool_last_parameter(line));
        return;
    }
    // `GeomInt_Vertex::SetVertex` (`cxx:57-62`): fold ParameterOnLine into
    // `[0, TwoPI)` via `ElCLib::InPeriod` before sorting.
    let mut vtx: Vec<PatchPoint> = (1..=nb_vtx)
        .map(|i| {
            let mut v = gline.vertex(i).clone();
            v.param_on_line = clib::in_period(v.param_on_line, 0.0, TWO_PI);
            v
        })
        .collect();
    vtx.sort_by(|a, b| a.param_on_line.total_cmp(&b.param_on_line));
    let min_prm = vtx.first().map(|v| v.param_on_line + TWO_PI).unwrap_or(TWO_PI);
    vtx.push({
        let mut last = vtx[0].clone();
        last.param_on_line = min_prm;
        last
    });
    reject_duplicates(&mut vtx);
    vtx.sort_by(|a, b| a.param_on_line.total_cmp(&b.param_on_line));
    let Some((s1, s2)) = ctor.surface_arcs() else {
        return;
    };
    let Some((d1, d2)) = ctor.domain_clones() else {
        return;
    };
    let s1 = s1.as_ref();
    let s2 = s2.as_ref();
    for i in 0..vtx.len().saturating_sub(1) {
        let t1 = vtx[i].param_on_line;
        let t2 = vtx[i + 1].param_on_line;
        if t2 == f64::MAX {
            break;
        }
        let tmid = (t1 + t2) * 0.5;
        let Some(pmid) = gline_point(kind, gline, tmid) else {
            continue;
        };
        let Some((mut u1, mut v1)) = surface_parameters(s1, &pmid) else {
            continue;
        };
        let Some((mut u2, mut v2)) = surface_parameters(s2, &pmid) else {
            continue;
        };
        adjust_periodic_uv(s1, s2, &mut u1, &mut v1, &mut u2, &mut v2);
        if d1.classify(GpPnt2d::new(u1, v1), tol) != FaceState::Out
            && d2.classify(GpPnt2d::new(u2, v2), tol) != FaceState::Out
        {
            ctor.seqp_mut().push(t1);
            ctor.seqp_mut().push(t2);
        }
    }
}

pub(crate) fn gline_point(
    typl: IntPatchIType,
    gline: &crate::geom_int::types::GLine,
    t: f64,
) -> Option<GpPnt> {
    Some(match (&gline.kind, typl) {
        (GLineKind::Lin(l), IntPatchIType::Lin) => clib::line_value(l, t),
        (GLineKind::Circ(c), IntPatchIType::Circle) => clib::circle_value(c, t),
        (GLineKind::Elips(e), IntPatchIType::Ellipse) => clib::ellipse_value(e, t),
        (GLineKind::Hypr(h), IntPatchIType::Hyperbola) => clib::hyperbola_value(h, t),
        (GLineKind::Parab(p), IntPatchIType::Parabola) => clib::parabola_value(p, t),
        _ => return None,
    })
}

fn reject_micro_circle(
    gline: &crate::geom_int::types::GLine,
    kind_par: IntPatchIType,
    tol3d: f64,
) -> bool {
    match (kind_par, &gline.kind) {
        (IntPatchIType::Circle, GLineKind::Circ(c)) => c.radius() < tol3d,
        (IntPatchIType::Ellipse, GLineKind::Elips(e)) => e.major_radius() < tol3d,
        _ => false,
    }
}

fn reject_duplicates(vtx: &mut [PatchPoint]) {
    let tol_pc = 1000.0 * PCONFUSION;
    if vtx.len() < 2 {
        return;
    }
    let upper = vtx.len();
    for i in 0..upper.saturating_sub(2) {
        let prmi = vtx[i].param_on_line;
        if prmi == f64::MAX {
            continue;
        }
        for j in (i + 1)..(upper - 1) {
            let prmj = vtx[j].param_on_line;
            if prmj - prmi < tol_pc {
                vtx[j].param_on_line = f64::MAX;
            } else {
                break;
            }
        }
    }
    let max_prm = vtx[upper - 1].param_on_line;
    for i in (1..upper - 1).rev() {
        let prmi = vtx[i].param_on_line;
        if prmi == f64::MAX {
            continue;
        }
        if (max_prm - prmi) < tol_pc {
            vtx[i].param_on_line = f64::MAX;
        } else {
            break;
        }
    }
}
