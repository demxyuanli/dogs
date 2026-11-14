//! Twisted-face check for `ShapeAnalysis_CheckSmallFace`.

use crate::brep_tool::BRepTool;
use crate::shape::Face;
use crate::shape_extend::SHAPEEXTEND_DONE;

use super::helpers::{is_elementary_surface, twisted_norm};
use super::ShapeAnalysisCheckSmallFace;

impl ShapeAnalysisCheckSmallFace {
    /// `CheckTwisted` (`cxx:972-1059`).
    pub fn check_twisted(&mut self, face: &Face) -> Option<(f64, f64)> {
        let Some(surf) = BRepTool::face_surface(face) else {
            return None;
        };
        if is_elementary_surface(surf.as_ref()) {
            return None;
        }
        let nbint = 5;
        let (umin, umax) = surf.u_range();
        let (vmin, _vmax) = surf.v_range();
        let du = (umax - umin) / nbint as f64;
        // OCCT `cxx:1001`: `dv = (umax - umin) / nbint` (uses U span).
        let dv = (umax - umin) / nbint as f64;
        let mut nx = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut ny = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut nz = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut u = umin;
        for iu in 1..=nbint {
            let mut v = vmin;
            for iv in 1..=nbint {
                let (_p, v1, v2) = surf.d1(u, v);
                let vx = v1.crossed(&v2);
                let idx = iu * (nbint + 1) + iv;
                nx[idx] = vx.x();
                ny[idx] = vx.y();
                nz[idx] = vx.z();
                v += dv;
            }
            u += du;
        }
        for iu in 1..nbint {
            for iv in 1..nbint {
                let i = iu * (nbint + 1) + iv;
                let i_v = iu * (nbint + 1) + (iv + 1);
                let i_u = (iu + 1) * (nbint + 1) + iv;
                if twisted_norm(nx[i], ny[i], nz[i], nx[i_v], ny[i_v], nz[i_v]) < 0.0
                    || twisted_norm(nx[i], ny[i], nz[i], nx[i_u], ny[i_u], nz[i_u]) < 0.0
                {
                    self.status_twisted = SHAPEEXTEND_DONE;
                    let paramu = umin + du * iu as f64 - du / 2.0;
                    let paramv = vmin + dv * iv as f64 - dv / 2.0;
                    return Some((paramu, paramv));
                }
            }
        }
        None
    }
}