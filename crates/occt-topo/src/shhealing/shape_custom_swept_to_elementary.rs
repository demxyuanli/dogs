//! `ShapeCustom_SweptToElementary` (`ShapeCustom_SweptToElementary.cxx`).

use std::sync::Arc;

use occt_core::kernel::geomabs::SurfaceType;
use occt_geom::adaptor_surface_of_linear_extrusion::GeomAdaptorSurfaceOfLinearExtrusion;
use occt_geom::adaptor_surface_of_revolution::GeomAdaptorSurfaceOfRevolution;
use occt_geom::cone::GeomCone;
use occt_geom::cylinder::GeomCylinder;
use occt_geom::sphere::GeomSphere;
use occt_geom::torus::GeomTorus;
use occt_geom::Surface;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex};
use crate::tgeometry::GeometryRegistry;

/// `ShapeCustom_SweptToElementary`.
pub struct ShapeCustomSweptToElementary;

impl Default for ShapeCustomSweptToElementary {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomSweptToElementary {
    pub fn new() -> Self {
        Self
    }

    /// `IsToConvert` (`cxx:55-85`).
    pub fn is_to_convert(&self, surf: &Arc<dyn Surface>) -> Option<Arc<dyn Surface>> {
        if surf.is_surface_of_revolution() || surf.is_surface_of_linear_extrusion() {
            return Some(surf.clone());
        }
        let basis = if let Some(b) = surf.rectangular_trimmed_basis() {
            b
        } else if let Some(b) = surf.offset_basis_surface() {
            b
        } else {
            return None;
        };
        if basis.is_surface_of_revolution() || basis.is_surface_of_linear_extrusion() {
            Some(basis)
        } else {
            None
        }
    }

    /// `NewSurface` (`ShapeCustom_SweptToElementary.cxx:89-178`).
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
        let Some(ss) = self.is_to_convert(&surf) else {
            return false;
        };

        if ss.is_surface_of_revolution() {
            // `ShapeCustom_SweptToElementary.cxx:104-142`.
            let Some(bc) = ss.revolution_basis_curve() else {
                return false;
            };
            let Some(axis) = ss.revolution_axis() else {
                return false;
            };
            let Some(adaptor) = GeomAdaptorSurfaceOfRevolution::new(bc, axis) else {
                return false;
            };
            match adaptor.get_type() {
                SurfaceType::Cylinder => {
                    let Some(cy) = adaptor.cylinder() else {
                        return false;
                    };
                    *s = Some(Arc::new(GeomCylinder::new(cy)));
                }
                SurfaceType::Sphere => {
                    let Some(sp) = adaptor.sphere() else {
                        return false;
                    };
                    *s = Some(Arc::new(GeomSphere::new(sp)));
                }
                SurfaceType::Cone => {
                    let Some(co) = adaptor.cone() else {
                        return false;
                    };
                    *s = Some(Arc::new(GeomCone::new(co)));
                }
                SurfaceType::Torus => {
                    let Some(to) = adaptor.torus() else {
                        return false;
                    };
                    *s = Some(Arc::new(GeomTorus::new(to)));
                }
                // Plane branch intentionally disabled in OCCT (`cxx:114-118`).
                _ => return false,
            }
        } else if ss.is_surface_of_linear_extrusion() {
            let Some(bc) = ss.extrusion_basis_curve() else {
                return false;
            };
            let Some(dir) = ss.extrusion_direction() else {
                return false;
            };
            let adaptor = GeomAdaptorSurfaceOfLinearExtrusion::new(bc, dir);
            match adaptor.get_type() {
                SurfaceType::Cylinder => {
                    let Some(cy) = adaptor.cylinder() else {
                        return false;
                    };
                    *s = Some(Arc::new(GeomCylinder::new(cy)));
                }
                // Plane branch intentionally disabled in OCCT (`cxx:156-160`).
                _ => return false,
            }
        } else {
            return false;
        }

        *tol = BRepTool::face_tolerance(face);
        *rev_wires = false;
        *rev_face = false;
        true
    }

    pub fn new_curve(
        &self,
        _edge: &Edge,
        _c: &mut Option<Arc<dyn occt_geom::Curve>>,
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
