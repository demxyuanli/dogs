//! `ShapeAnalysis_CanonicalRecognition` public API
//! (`ShapeAnalysis_CanonicalRecognition.cxx:116-555`).

use occt_core::gp::{GpAx2, GpAx3, GpCirc, GpCone, GpCylinder, GpElips, GpLin, GpPln, GpSphere};
use occt_core::kernel::geomabs::{CurveType, SurfaceType};
use occt_core::precision::INFINITE;

use crate::abs::ShapeType;
use crate::brep_lib_find_surface::FindSurface;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, TopoShape, Wire};

use super::get_curve_ls::{get_curve, get_surface_by_ls};
use super::get_surface::get_surface_for_shape;
use super::helpers::{
    compare_conic_params, get_nb_pars_curve, get_nb_pars_surf, lin_from_ax2, set_conic_parameters,
    set_surf_params,
};

/// `ShapeAnalysis_CanonicalRecognition` (`ShapeAnalysis_CanonicalRecognition.hxx`).
pub struct ShapeAnalysisCanonicalRecognition {
    shape: Option<TopoShape>,
    s_type: ShapeType,
    gap: f64,
    status: i32,
}

impl Default for ShapeAnalysisCanonicalRecognition {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisCanonicalRecognition {
    /// Empty constructor (`cxx:116-121`).
    pub fn new() -> Self {
        Self {
            shape: None,
            s_type: ShapeType::Shape,
            gap: -1.0,
            status: -1,
        }
    }

    /// Constructor with shape (`cxx:123-129`).
    pub fn with_shape(shape: &TopoShape) -> Self {
        let mut s = Self::new();
        s.init(shape);
        s
    }

    /// `SetShape` (`cxx:131-134`).
    pub fn set_shape(&mut self, shape: &TopoShape) {
        self.init(shape);
    }

    /// `GetShape`.
    pub fn get_shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `GetGap`.
    pub fn get_gap(&self) -> f64 {
        self.gap
    }

    /// `GetStatus`.
    pub fn get_status(&self) -> i32 {
        self.status
    }

    /// `ClearStatus`.
    pub fn clear_status(&mut self) {
        self.status = 0;
    }

    /// `Init` (`cxx:138-155`).
    fn init(&mut self, shape: &TopoShape) {
        match shape.shape_type() {
            ShapeType::Shell | ShapeType::Face | ShapeType::Wire | ShapeType::Edge => {
                self.shape = Some(shape.clone());
                self.s_type = shape.shape_type();
                self.status = 0;
            }
            _ => {
                self.status = 1;
            }
        }
    }

    /// `IsElementarySurf` (`cxx:159-241`).
    fn is_elementary_surf(
        &mut self,
        target: SurfaceType,
        tol: f64,
        pos: &mut GpAx3,
        params: &mut [f64],
    ) -> bool {
        if self.status != 0 {
            return false;
        }
        let Some(shape) = self.shape.clone() else {
            return false;
        };
        let Some(an_elem) = get_surface_for_shape(
            &shape,
            tol,
            target,
            pos,
            params,
            &mut self.gap,
            &mut self.status,
        ) else {
            return false;
        };
        if !set_surf_params(target, an_elem.as_ref(), pos, params) {
            self.status = 1;
            return false;
        }
        true
    }

    /// `IsPlane` (`cxx:245-274`).
    pub fn is_plane(&mut self, tol: f64, pln: &mut GpPln) -> bool {
        let mut a_pos = pln.position().clone();
        let mut a_params = [0.0];
        let target = SurfaceType::Plane;
        if self.is_elementary_surf(target, tol, &mut a_pos, &mut a_params) {
            pln.set_position(&a_pos);
            return true;
        }
        if self.s_type == ShapeType::Edge || self.s_type == ShapeType::Wire {
            let Some(shape) = self.shape.as_ref() else {
                return false;
            };
            let a_fnd = FindSurface::new(shape, tol, true, false);
            if a_fnd.is_found() {
                if let Some(surf) = a_fnd.surface() {
                    if let Some(a_plane) = surf.gp_pln() {
                        *pln = a_plane;
                        self.gap = a_fnd.tolerance_reached();
                        self.status = 0;
                        return true;
                    }
                }
            } else {
                self.status = 1;
            }
        }
        false
    }

    /// `IsCylinder` (`cxx:278-320`).
    pub fn is_cylinder(&mut self, tol: f64, cyl: &mut GpCylinder) -> bool {
        let mut a_pos = cyl.position();
        let mut a_params = [cyl.radius()];
        let target = SurfaceType::Cylinder;
        if self.is_elementary_surf(target, tol, &mut a_pos, &mut a_params) {
            cyl.set_position(&a_pos);
            let _ = cyl.set_radius(a_params[0]);
            return true;
        }
        if a_params[0] > INFINITE {
            return false;
        }
        if matches!(self.s_type, ShapeType::Edge | ShapeType::Wire) {
            let Some(shape) = self.shape.clone() else {
                return false;
            };
            let a_wire = wire_from_edge_or_wire(&shape);
            if get_surface_by_ls(
                &a_wire,
                tol,
                target,
                &mut a_pos,
                &mut a_params,
                &mut self.gap,
                &mut self.status,
            ) {
                cyl.set_position(&a_pos);
                let _ = cyl.set_radius(a_params[0]);
                return true;
            }
        }
        false
    }

    /// `IsCone` (`cxx:324-369`).
    pub fn is_cone(&mut self, tol: f64, cone: &mut GpCone) -> bool {
        let mut a_pos = cone.position();
        let mut a_params = [cone.semi_angle(), cone.radius()];
        let target = SurfaceType::Cone;
        if self.is_elementary_surf(target, tol, &mut a_pos, &mut a_params) {
            cone.set_position(&a_pos);
            let _ = cone.set_semi_angle(a_params[0]);
            let _ = cone.set_radius(a_params[1]);
            return true;
        }
        if a_params[1] > INFINITE {
            return false;
        }
        if matches!(self.s_type, ShapeType::Edge | ShapeType::Wire) {
            let Some(shape) = self.shape.clone() else {
                return false;
            };
            let a_wire = wire_from_edge_or_wire(&shape);
            if get_surface_by_ls(
                &a_wire,
                tol,
                target,
                &mut a_pos,
                &mut a_params,
                &mut self.gap,
                &mut self.status,
            ) {
                cone.set_position(&a_pos);
                let _ = cone.set_semi_angle(a_params[0]);
                let _ = cone.set_radius(a_params[1]);
                return true;
            }
        }
        false
    }

    /// `IsSphere` (`cxx:373-415`).
    pub fn is_sphere(&mut self, tol: f64, sphere: &mut GpSphere) -> bool {
        let mut a_pos = sphere.position().clone();
        let mut a_params = [sphere.radius()];
        let target = SurfaceType::Sphere;
        if self.is_elementary_surf(target, tol, &mut a_pos, &mut a_params) {
            sphere.set_position(a_pos.clone());
            let _ = sphere.set_radius(a_params[0]);
            return true;
        }
        if a_params[0] > INFINITE {
            return false;
        }
        if matches!(self.s_type, ShapeType::Edge | ShapeType::Wire) {
            let Some(shape) = self.shape.clone() else {
                return false;
            };
            let a_wire = wire_from_edge_or_wire(&shape);
            if get_surface_by_ls(
                &a_wire,
                tol,
                target,
                &mut a_pos,
                &mut a_params,
                &mut self.gap,
                &mut self.status,
            ) {
                sphere.set_position(a_pos.clone());
                let _ = sphere.set_radius(a_params[0]);
                return true;
            }
        }
        false
    }

    /// `IsConic` (`cxx:419-504`).
    fn is_conic(
        &mut self,
        target: CurveType,
        tol: f64,
        pos: &mut GpAx2,
        params: &mut [f64],
    ) -> bool {
        if self.status != 0 {
            return false;
        }
        if self.s_type == ShapeType::Edge {
            let Some(shape) = self.shape.clone() else {
                return false;
            };
            let edge = Edge::wrap(shape).expect("edge");
            let Some(a_conic) = get_curve(&edge, tol, target, &mut self.gap, &mut self.status)
            else {
                return false;
            };
            if !set_conic_parameters(target, a_conic.as_ref(), pos, params) {
                self.status = 1;
                return false;
            }
            return true;
        } else if self.s_type == ShapeType::Wire {
            let Some(shape) = self.shape.clone() else {
                return false;
            };
            let edges = crate::topo_tools::edges_of_wire(&Wire::wrap(shape).expect("wire"));
            let Some(first) = edges.first() else {
                self.status = 1;
                return false;
            };
            let Some(a_conic) = get_curve(first, tol, target, &mut self.gap, &mut self.status)
            else {
                return false;
            };
            if !set_conic_parameters(target, a_conic.as_ref(), pos, params) {
                self.status = 1;
                return false;
            }
            let mut a_pos = GpAx2::default();
            let mut a_params = vec![0.0; params.len().max(1)];
            for edge in edges.iter().skip(1) {
                let Some(a_conic) = get_curve(edge, tol, target, &mut self.gap, &mut self.status)
                else {
                    return false;
                };
                let _ = set_conic_parameters(target, a_conic.as_ref(), &mut a_pos, &mut a_params);
                if !compare_conic_params(target, tol, pos, params, &a_pos, &a_params) {
                    return false;
                }
            }
            return true;
        }
        self.status = 1;
        false
    }

    /// `IsLine` (`cxx:508-520`).
    pub fn is_line(&mut self, tol: f64, lin: &mut GpLin) -> bool {
        let mut a_pos = GpAx2::default();
        let mut a_params = [0.0];
        let ok = self.is_conic(CurveType::Line, tol, &mut a_pos, &mut a_params);
        if ok {
            *lin = lin_from_ax2(&a_pos);
        }
        ok
    }

    /// `IsCircle` (`cxx:524-537`).
    pub fn is_circle(&mut self, tol: f64, circ: &mut GpCirc) -> bool {
        let mut a_pos = GpAx2::default();
        let mut a_params = [0.0];
        let ok = self.is_conic(CurveType::Circle, tol, &mut a_pos, &mut a_params);
        if ok {
            circ.set_position(&a_pos);
            let _ = circ.set_radius(a_params[0]);
        }
        ok
    }

    /// `IsEllipse` (`cxx:541-555`).
    pub fn is_ellipse(&mut self, tol: f64, elips: &mut GpElips) -> bool {
        let mut a_pos = GpAx2::default();
        let mut a_params = [0.0, 0.0];
        let ok = self.is_conic(CurveType::Ellipse, tol, &mut a_pos, &mut a_params);
        if ok {
            elips.set_position(a_pos);
            let _ = elips.set_major_radius(a_params[0]);
            let _ = elips.set_minor_radius(a_params[1]);
        }
        ok
    }
}

fn wire_from_edge_or_wire(shape: &TopoShape) -> Wire {
    if shape.shape_type() == ShapeType::Edge {
        let edge = Edge::wrap(shape.clone()).expect("edge");
        let b = TopoBuilder::new();
        let mut w = Wire::new();
        b.add_edge(&mut w, &edge);
        w
    } else {
        Wire::wrap(shape.clone()).expect("wire")
    }
}

/// Parameter buffer sizing for callers that mirror OCCT Array1 lengths.
pub fn nb_pars_for_curve(target: CurveType) -> usize {
    get_nb_pars_curve(target)
}

/// Parameter buffer sizing for surface targets.
pub fn nb_pars_for_surf(target: SurfaceType) -> usize {
    get_nb_pars_surf(target)
}
