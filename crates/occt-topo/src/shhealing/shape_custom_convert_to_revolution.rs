//! `ShapeCustom_ConvertToRevolution` (`ShapeCustom_ConvertToRevolution.cxx`).

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_core::gp::{GpAx1, GpAx2, GpCirc, GpDir, GpLin, GpPnt, GpVec};
use occt_geom::circle::GeomCircle;
use occt_geom::line::GeomLine;
use occt_geom::offset_surface::GeomOffsetSurface;
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::surface_of_revolution::GeomSurfaceOfRevolution;
use occt_geom::trimmed::GeomTrimmedCurveBasis;
use occt_geom::{Curve, Surface};

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex};
use crate::tgeometry::GeometryRegistry;

/// `ShapeCustom_ConvertToRevolution`.
pub struct ShapeCustomConvertToRevolution;

impl Default for ShapeCustomConvertToRevolution {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomConvertToRevolution {
    pub fn new() -> Self {
        Self
    }

    /// `IsToConvert` (`cxx:49-75`): elementary sphere/torus/cylinder/cone.
    pub fn is_to_convert(&self, surf: &Arc<dyn Surface>) -> Option<Arc<dyn Surface>> {
        let mut es = surf.clone();
        if es.gp_sphere().is_none()
            && es.gp_torus().is_none()
            && es.gp_cylinder().is_none()
            && es.gp_cone().is_none()
        {
            if let Some(b) = es.rectangular_trimmed_basis() {
                es = b;
            } else if let Some(b) = es.offset_basis_surface() {
                es = b;
            } else {
                return None;
            }
        }
        if es.gp_sphere().is_some()
            || es.gp_torus().is_some()
            || es.gp_cylinder().is_some()
            || es.gp_cone().is_some()
        {
            Some(es)
        } else {
            None
        }
    }

    /// `NewSurface` (`ShapeCustom_ConvertToRevolution.cxx:79-191`).
    pub fn new_surface(
        &self,
        face: &Face,
        s: &mut Option<Arc<dyn Surface>>,
        tol: &mut f64,
        rev_wires: &mut bool,
        rev_face: &mut bool,
    ) -> bool {
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        let Some(es) = self.is_to_convert(&surf) else {
            return false;
        };

        let ax3 = if let Some(sp) = es.gp_sphere() {
            sp.position().clone()
        } else if let Some(to) = es.gp_torus() {
            to.position().clone()
        } else if let Some(cy) = es.gp_cylinder() {
            cy.position()
        } else if let Some(co) = es.gp_cone() {
            co.position()
        } else {
            return false;
        };
        let pos = ax3.location();
        let dir = ax3.direction();
        let x = *ax3.x_direction();

        let basis: Arc<dyn Curve> = if let Some(sp) = es.gp_sphere() {
            let Ok(z) = x.crossed(&dir) else {
                return false;
            };
            let Ok(ax2) = GpAx2::new(pos, z, x) else {
                return false;
            };
            let circ = GeomCircle::new(GpCirc::new(ax2, sp.radius()));
            Arc::new(GeomTrimmedCurveBasis::new(
                Arc::new(circ),
                -FRAC_PI_2,
                FRAC_PI_2,
            ))
        } else if let Some(to) = es.gp_torus() {
            let origin = GpPnt::new(
                pos.x() + x.x() * to.major_radius(),
                pos.y() + x.y() * to.major_radius(),
                pos.z() + x.z() * to.major_radius(),
            );
            let Ok(z) = x.crossed(&dir) else {
                return false;
            };
            let Ok(ax2) = GpAx2::new(origin, z, x) else {
                return false;
            };
            Arc::new(GeomCircle::new(GpCirc::new(ax2, to.minor_radius())))
        } else if let Some(cy) = es.gp_cylinder() {
            let origin = GpPnt::new(
                pos.x() + x.x() * cy.radius(),
                pos.y() + x.y() * cy.radius(),
                pos.z() + x.z() * cy.radius(),
            );
            Arc::new(GeomLine::new(GpLin::new(GpAx1::new(origin, dir))))
        } else if let Some(co) = es.gp_cone() {
            let tan_a = co.semi_angle().tan();
            let n_vec = GpVec::new(
                dir.x() + x.x() * tan_a,
                dir.y() + x.y() * tan_a,
                dir.z() + x.z() * tan_a,
            );
            let Ok(n) = GpDir::new(n_vec.x(), n_vec.y(), n_vec.z()) else {
                return false;
            };
            let origin = GpPnt::new(
                pos.x() + x.x() * co.radius(),
                pos.y() + x.y() * co.radius(),
                pos.z() + x.z() * co.radius(),
            );
            Arc::new(GeomLine::new(GpLin::new(GpAx1::new(origin, n))))
        } else {
            return false;
        };

        let mut axis = *ax3.axis();
        if !ax3.is_direct() {
            axis.reverse();
        }
        let rev_arc: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(basis, axis));

        // `cxx:161-184`: `ES == S` when the face surface is not a trim/offset wrapper.
        let es_is_s =
            surf.rectangular_trimmed_basis().is_none() && !surf.is_offset_surface();
        if es_is_s {
            *s = Some(rev_arc);
        } else if surf.rectangular_trimmed_basis().is_some() {
            let (u1, u2) = surf.u_range();
            let (v1, v2) = surf.v_range();
            match GeomRectangularTrimmedSurface::uv(rev_arc, u1, u2, v1, v2) {
                Ok(rts) => *s = Some(Arc::new(rts)),
                Err(_) => return false,
            }
        } else if surf.is_offset_surface() {
            let offset = surf.offset_distance().unwrap_or(0.0);
            *s = Some(Arc::new(GeomOffsetSurface::new(rev_arc, offset)));
        } else {
            *s = Some(rev_arc);
        }

        *tol = BRepTool::face_tolerance(face);
        *rev_wires = false;
        *rev_face = false;
        true
    }

    pub fn new_curve(
        &self,
        _edge: &Edge,
        _c: &mut Option<Arc<dyn Curve>>,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    pub fn new_point(
        &self,
        _vertex: &Vertex,
        _p: &mut occt_core::gp::GpPnt,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    pub fn new_curve2d(
        &self,
        _edge: &Edge,
        _face: &Face,
        _new_edge: &Edge,
        _new_face: &Face,
        _c: &mut Option<Arc<dyn occt_geom2d::curve::Curve2d>>,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    pub fn continuity(
        &self,
        edge: &Edge,
        face1: &Face,
        face2: &Face,
        _new_edge: &Edge,
        _new_face1: &Face,
        _new_face2: &Face,
    ) -> occt_core::kernel::geomabs::Shape {
        let _ = (edge, face1, face2, GeometryRegistry::global());
        occt_core::kernel::geomabs::Shape::C0
    }
}
