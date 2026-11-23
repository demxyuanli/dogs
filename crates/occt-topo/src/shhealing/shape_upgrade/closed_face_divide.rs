//! `ShapeUpgrade_ClosedFaceDivide`
//! (`ShapeUpgrade_ClosedFaceDivide.cxx`, ~309 lines).

use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::GeomRectangularTrimmedSurface;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::iterator::ShapeIterator;
use crate::pcurve_full::{sa_is_u_closed, sa_is_v_closed};
use crate::shape::{Edge, Face, Wire};
use crate::shape_extend::{SHAPEEXTEND_DONE, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL2, SHAPEEXTEND_FAIL3};
use crate::shape_fix_compose_shell::{ComposeShell, ReShape};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shape_fix_compose_shell::shape_analysis_face_uv_bounds;
use crate::topo_tools::explorer_shapes;

use super::face_divide::{FaceDivide, FaceDivideKind, SplitSurfaceTool};

/// Build a ClosedFaceDivide tool (`cxx:46-58`).
pub fn new_closed_face_divide(nb_split: i32) -> FaceDivide {
    let mut f = FaceDivide::new();
    let n = if nb_split > 0 { nb_split } else { 1 };
    f.set_kind(FaceDivideKind::Closed { nb_split: n });
    f.clear_wire_divide_tool();
    f
}

/// `ShapeUpgrade_ClosedFaceDivide::SplitSurface` (`cxx:62-292`).
pub fn split_surface_closed(face_divide: &mut FaceDivide, nb_split: i32) -> bool {
    if matches!(face_divide.get_split_surface_tool(), SplitSurfaceTool::None) {
        return false;
    }

    let Some(result) = face_divide.result().cloned() else {
        return false;
    };
    if !result.is_face() {
        face_divide.or_status_bits(SHAPEEXTEND_FAIL3);
        return false;
    }
    let face = Face(result);
    let Some(my_face) = face_divide.face().cloned() else {
        return false;
    };

    let (uf, ul, vf, vl) = shape_analysis_face_uv_bounds(&my_face);
    if !uf.is_finite() || !ul.is_finite() || !vf.is_finite() || !vl.is_finite() {
        return false;
    }

    let Some(surf) = BRepTool::face_surface(&face) else {
        return false;
    };

    let mut is_u_split = false;
    let mut do_split = false;
    let mut split: Vec<f64> = Vec::new();

    for child in ShapeIterator::of_shape(&face.0) {
        if do_split {
            break;
        }
        if !child.is_wire() {
            continue;
        }
        let wire = Wire(child);
        let edges: Vec<Edge> = crate::topo_tools::edges_of(&wire.0);
        for edge in &edges {
            if !ShapeAnalysisEdge::is_seam(edge, &face) {
                continue;
            }
            do_split = true;
            let Some((c1, f1, l1)) = ShapeAnalysisEdge::pcurve(edge, &face, false) else {
                continue;
            };
            let mut erev = edge.clone();
            erev.0.reverse();
            let Some((c2, f2, l2)) = ShapeAnalysisEdge::pcurve(&erev, &face, false) else {
                continue;
            };
            if std::sync::Arc::ptr_eq(&c1, &c2) {
                continue;
            }
            let (x1min, y1min, x1max, y1max) = sample_box2d(c1.as_ref(), f1, l1);
            let (x2min, y2min, x2max, y2max) = sample_box2d(c2.as_ref(), f2, l2);
            let (xf, xl) = if x1min < x2min {
                (x1max, x2min)
            } else {
                (x2max, x1min)
            };
            let (yf, yl) = if y1min < y2min {
                (y1max, y2min)
            } else {
                (y2max, y1min)
            };
            let du = xl - xf;
            let dv = yl - yf;
            if du > dv {
                let step = du / (nb_split + 1) as f64;
                let mut val = xf + step;
                for _ in 0..nb_split {
                    split.push(val);
                    val += step;
                }
                is_u_split = true;
            } else {
                let step = dv / (nb_split + 1) as f64;
                let mut val = yf + step;
                for _ in 0..nb_split {
                    split.push(val);
                    val += step;
                }
                is_u_split = false;
            }
            break;
        }
    }

    if !do_split {
        let uclosed = sa_is_u_closed(surf.as_ref(), face_divide.tool().precision());
        let vclosed = sa_is_v_closed(surf.as_ref(), face_divide.tool().precision());
        let (u1, u2) = surf.u_range();
        let (v1, v2) = surf.v_range();
        if uclosed {
            let toler = surf
                .uv_resolution(face_divide.tool().precision())
                .map(|(u, _)| u)
                .unwrap_or(PCONFUSION);
            if (u2 - u1) - (ul - uf) < toler {
                if let Ok(rts) = GeomRectangularTrimmedSurface::one_param(
                    surf.clone(),
                    u1,
                    (u2 + u1) / 2.0,
                    true,
                ) {
                    if !sa_is_u_closed(&rts, face_divide.tool().precision()) {
                        do_split = true;
                        let step = (ul - uf) / (nb_split + 1) as f64;
                        let mut val = uf + step;
                        for _ in 0..nb_split {
                            split.push(val);
                            val += step;
                        }
                        is_u_split = true;
                    }
                }
            }
        }
        if vclosed && !do_split {
            let toler = surf
                .uv_resolution(face_divide.tool().precision())
                .map(|(_, v)| v)
                .unwrap_or(PCONFUSION);
            if (v2 - v1) - (vl - vf) < toler {
                if let Ok(rts) = GeomRectangularTrimmedSurface::one_param(
                    surf.clone(),
                    v1,
                    (v2 + v1) / 2.0,
                    false,
                ) {
                    if !sa_is_v_closed(&rts, face_divide.tool().precision()) {
                        do_split = true;
                        let step = (vl - vf) / (nb_split + 1) as f64;
                        let mut val = vf + step;
                        for _ in 0..nb_split {
                            split.push(val);
                            val += step;
                        }
                        is_u_split = false;
                    }
                }
            }
        }
        let _ = CONFUSION;
    }

    if !do_split {
        return false;
    }

    {
        let tool = face_divide.get_split_surface_tool_mut();
        if let Some(sp) = tool.as_split_mut() {
            sp.init(surf.clone());
            // Re-init with face UV bounds.
            sp.init_bounds(surf, uf, ul, vf, vl, 0.0);
            if is_u_split {
                sp.set_u_split_values(&split);
            } else {
                sp.set_v_split_values(&split);
            }
        }
    }
    let segment = face_divide.segment_mode();
    face_divide.get_split_surface_tool_mut().perform(segment);
    if !face_divide
        .get_split_surface_tool()
        .status(SHAPEEXTEND_DONE)
    {
        return false;
    }

    let grid = face_divide.get_split_surface_tool().res_surfaces();
    let mut comp = ComposeShell::new();
    let loc = face.0.location().clone();
    comp.init(grid, &loc, &face, face_divide.tool().precision());
    comp.set_max_tolerance(face_divide.tool().max_tolerance());
    comp.set_context(face_divide.tool().context().clone());
    comp.perform();
    if comp.status_of(crate::shape_extend::SHAPEEXTEND_FAIL) || !comp.status_of(SHAPEEXTEND_DONE)
    {
        face_divide.or_status_bits(SHAPEEXTEND_FAIL2);
    }

    let Some(res) = comp.result().cloned() else {
        return false;
    };
    face_divide.or_status_bits(SHAPEEXTEND_DONE2);

    for face_sh in explorer_shapes(&res, ShapeType::Face) {
        let tempf = {
            let mut ctx = face_divide.tool().context().clone();
            ctx.apply(&face_sh)
        };
        let f = Face(tempf);
        face_divide.set_result(f.0.clone());
        if face_divide.split_surface(0.0) {
            if let Some(r) = face_divide.result().cloned() {
                face_divide.tool_mut().context_mut().replace(&f.0, &r);
            }
        }
    }
    let applied = {
        let mut ctx = face_divide.tool().context().clone();
        ctx.apply(&res)
    };
    face_divide.set_result(applied);
    true
}

fn sample_box2d(c: &dyn occt_geom2d::curve::Curve2d, f: f64, l: f64) -> (f64, f64, f64, f64) {
    let n = 20;
    let step = (l - f) / (n as f64 - 1.0).max(1.0);
    let mut xmin = f64::INFINITY;
    let mut ymin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for i in 0..n {
        let p = c.value(f + step * i as f64);
        xmin = xmin.min(p.x());
        xmax = xmax.max(p.x());
        ymin = ymin.min(p.y());
        ymax = ymax.max(p.y());
    }
    (xmin, ymin, xmax, ymax)
}
