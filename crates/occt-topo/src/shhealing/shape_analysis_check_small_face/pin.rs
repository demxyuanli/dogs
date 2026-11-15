//! Pin-face / pin-edge checks for `ShapeAnalysis_CheckSmallFace`.

use crate::builder::TopoBuilder;
use crate::brep_tool::BRepTool;
use crate::meshing::wire_order::WireOrder;
use crate::shape::{Edge, Face, Wire};
use crate::shape_extend::{SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};
use crate::shhealing::shape_analysis_curve;
use crate::shhealing::shape_analysis_wire::ShapeAnalysisWire;
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::topo_tools::{edges_of, edges_of_wire, wires_of_face};

use super::helpers::{
    check_poles, is_elementary_surface, iso_stat, surface_poles,
};
use super::ShapeAnalysisCheckSmallFace;

impl ShapeAnalysisCheckSmallFace {
    /// `CheckPin` (`cxx:848-958`).
    pub fn check_pin(&mut self, face: &Face) -> Option<(i32, i32)> {
        let Some(surf) = BRepTool::face_surface(face) else {
            return None;
        };
        if is_elementary_surface(surf.as_ref()) {
            return None;
        }
        let mut toler = self.precision;
        if toler < 0.0 {
            toler = 1.0e-4;
        }
        let tolpin = 1.0e-9;
        let Some((nbu, nbv, grid)) = surface_poles(surf.as_ref()) else {
            return None;
        };
        if nbu == 0 || nbv == 0 {
            return None;
        }

        let mut sens = 0i32;
        let mut whatrow = 0i32;
        let mut stat = iso_stat(&grid, nbu, nbv, 1, 1, tolpin, toler);
        if stat != 0 {
            sens = 1;
            whatrow = nbu as i32;
        }
        stat = iso_stat(&grid, nbu, nbv, 1, nbu, tolpin, toler);
        if stat != 0 {
            sens = 1;
            whatrow = nbu as i32;
        }
        stat = iso_stat(&grid, nbu, nbv, 2, 1, tolpin, toler);
        if stat != 0 {
            sens = 2;
            whatrow = 1;
        }
        stat = iso_stat(&grid, nbu, nbv, 2, nbv, tolpin, toler);
        if stat != 0 {
            sens = 2;
            whatrow = nbv as i32;
        }
        if sens == 0 {
            return None;
        }
        match stat {
            1 => self.status_pin = SHAPEEXTEND_DONE1,
            2 => self.status_pin = SHAPEEXTEND_DONE2,
            _ => {}
        }
        if stat == 1
            && (check_poles(&grid, nbu, nbv, 2, nbv)
                || check_poles(&grid, nbu, nbv, 2, 1)
                || check_poles(&grid, nbu, nbv, 1, nbu)
                || check_poles(&grid, nbu, nbv, 1, 1))
        {
            self.status_pin = SHAPEEXTEND_DONE3;
        }
        Some((whatrow, sens))
    }
    /// `CheckPinEdges` (`cxx:1203-1341`).
    pub fn check_pin_edges(
        &self,
        first: &Edge,
        second: &Edge,
        coef1: f64,
        coef2: f64,
        toler: f64,
    ) -> bool {
        let Some(c1) = BRepTool::edge_curve(first) else {
            return false;
        };
        let Some(c2) = BRepTool::edge_curve(second) else {
            return false;
        };
        let (cf1, cl1) = BRepTool::edge_parameters(first);
        let (cf2, cl2) = BRepTool::edge_parameters(second);
        let d1 = (cf1 - cl1) / coef1;
        let d2 = (cf2 - cl2) / coef2;
        let p1 = c1.d0(cf1);
        let p2 = c1.d0(cl1);
        let pp1 = c2.d0(cf2);
        let pp2 = c2.d0(cl2);
        let Some(shared) = last_vertex(first) else {
            return false;
        };
        let tol = if (toler + 1.0).abs() < f64::EPSILON && toler < 0.0 {
            BRepTool::vertex_tolerance(&shared)
        } else if toler == -1.0 {
            BRepTool::vertex_tolerance(&shared)
        } else {
            toler
        };
        let pv = BRepTool::vertex_point(&shared);
        let mut paramc1 = 0.0;
        let mut paramc2 = 0.0;
        if pv.distance(&p1) <= tol {
            paramc1 = cf1;
        } else if pv.distance(&p2) <= tol {
            paramc1 = cl1;
        }
        if pv.distance(&pp1) <= tol {
            paramc2 = cf2;
        } else if pv.distance(&pp2) <= tol {
            paramc2 = cl2;
        }
        let (c3, proj, _coef) = if p1.distance(&p2) < pp1.distance(&pp2) {
            let proj = if (paramc1 - cf1).abs() < f64::EPSILON {
                c1.d0(paramc1 + (coef1 - 3.0) * d1)
            } else {
                c1.d0(paramc1 - 3.0 * d1)
            };
            (c1.clone(), proj, coef1)
        } else {
            let proj = if (paramc2 - cf2).abs() < f64::EPSILON {
                c2.d0(paramc2 + (coef2 - 3.0) * d2)
            } else {
                c2.d0(paramc2 - 3.0 * d2)
            };
            (c2.clone(), proj, coef2)
        };
        let f = c3.first_parameter();
        let l = c3.last_parameter();
        let dist = shape_analysis_curve::project_adaptor_bounds(c3.as_ref(), &proj, tol, f, l, true);
        if dist.param < f || dist.param > l {
            return false;
        }
        if dist.distance > tol {
            return false;
        }
        let (_tmp, v11, v21) = c1.d2(paramc1);
        let (_tmp2, v12, v22) = c2.d2(paramc2);
        let angle1 = v11.angle(&v12);
        let angle2 = v21.angle(&v22);
        (angle1 <= 0.001 && angle2 <= 0.01)
            || ((std::f64::consts::PI - angle2) <= 0.001
                && (std::f64::consts::PI - angle2) <= 0.01)
    }

    /// `CheckPinFace` (`cxx:1065-1197`).
    pub fn check_pin_face(
        &mut self,
        face: &Face,
        toler: f64,
    ) -> Option<(Edge, Edge)> {
        let wires = wires_of_face(face);
        if wires.is_empty() {
            return None;
        }
        // `cxx:1071-1095`: WireOrder rebuild of the first face wire into a
        // local `ShapeExtend_WireData`. OCCT then walks `TopExp_Explorer(F,
        // EDGE)` (`cxx:1101`), not `theCurWire`, so the rebuild is retained for
        // TRUE control flow and the edge walk stays on the face.
        let the_cur_wire = &wires[0];
        let mut wi = WireOrder::new();
        let mut sfw = ShapeAnalysisWire::new();
        sfw.load(the_cur_wire);
        // `CheckOrder(wi)` defaults: isClosed=true, mode3d=true, modeBoth=false.
        sfw.check_order_into(&mut wi, true, true, false);
        let sbwd = edges_of_wire(the_cur_wire);
        let nb = wi.nb_edges();
        let mut newedges: Vec<Edge> = Vec::with_capacity(nb);
        for i in 1..=nb {
            // `sbwd->Edge(wi.Ordered(i))` (`cxx:1086`): negative Ordered reverses.
            let signed = wi.ordered(i);
            let idx = signed.unsigned_abs() as usize;
            if idx == 0 || idx > sbwd.len() {
                continue;
            }
            let mut e = sbwd[idx - 1].clone();
            if signed < 0 {
                e.0.reverse();
            }
            newedges.push(e);
        }
        let builder = TopoBuilder::new();
        let mut rebuilt = Wire::new();
        for e in &newedges {
            builder.add_edge(&mut rebuilt, e);
        }
        let _the_cur_wire = rebuilt;

        let mut coef1 = 0.0;
        let mut the_first: Option<Edge> = None;
        let mut i = 1i32;
        for e in edges_of(&face.0) {
            let (Some(v1), Some(v2)) = (first_vertex(&e), last_vertex(&e)) else {
                continue;
            };
            let p1 = BRepTool::vertex_point(&v1);
            let p2 = BRepTool::vertex_point(&v2);
            if i == 1 {
                the_first = Some(e.clone());
                let mut tol = BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2));
                if toler > 0.0 {
                    tol = toler;
                }
                let d1 = p1.distance(&p2);
                if d1 == 0.0 {
                    return None;
                }
                if d1 / tol >= 1.0 {
                    coef1 = d1 / tol;
                } else {
                    continue;
                }
                if coef1 <= 3.0 {
                    continue;
                }
                i += 1;
                continue;
            }
            let the_second = e;
            let mut tol = if toler == -1.0 {
                BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2))
            } else {
                toler
            };
            let _ = &tol;
            if p1.distance(&p2) > tol {
                continue;
            }
            let d2 = p1.distance(&p2);
            if d2 == 0.0 {
                return None;
            }
            let coef2 = if d2 / tol >= 1.0 {
                d2 / tol
            } else {
                continue;
            };
            if coef2 <= 3.0 {
                continue;
            }
            if coef1 > coef2 * 10.0 {
                continue;
            }
            if coef2 > coef1 * 10.0 {
                the_first = Some(the_second);
                coef1 = coef2;
                continue;
            }
            let Some(first) = the_first.as_ref() else {
                continue;
            };
            if self.check_pin_edges(first, &the_second, coef1, coef2, toler) {
                self.status_pin_face = SHAPEEXTEND_DONE;
                return Some((first.clone(), the_second));
            }
            the_first = Some(the_second);
            coef1 = coef2;
        }
        None
    }
}
