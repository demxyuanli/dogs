//! Discriminated STEP geom handle stored on `ModelEntity`.

use std::sync::Arc;

use super::{
    Axis1Placement, Axis2Placement3d, BSplineCurveWithKnots, BSplineSurfaceWithKnots,
    CartesianPoint, CartesianTransformationOperator3d, Circle, ConicalSurface, CylindricalSurface,
    Direction, Ellipse, Plane, SphericalSurface, ToroidalSurface, Vector,
};

/// Non-typed residual: file id + type name for Resolver / graph arms.
#[derive(Debug, Clone)]
pub struct StepRecordRef {
    pub file_id: usize,
    pub type_name: String,
}

/// Typed or residual STEP entity payload (`Interface_InterfaceModel::Value`).
#[derive(Debug, Clone)]
pub enum StepGeomHandle {
    CartesianPoint(Arc<CartesianPoint>),
    Direction(Arc<Direction>),
    Vector(Arc<Vector>),
    Axis1Placement(Arc<Axis1Placement>),
    Axis2Placement3d(Arc<Axis2Placement3d>),
    CartesianTransformationOperator3d(Arc<CartesianTransformationOperator3d>),
    Circle(Arc<Circle>),
    Ellipse(Arc<Ellipse>),
    Plane(Arc<Plane>),
    CylindricalSurface(Arc<CylindricalSurface>),
    ConicalSurface(Arc<ConicalSurface>),
    SphericalSurface(Arc<SphericalSurface>),
    ToroidalSurface(Arc<ToroidalSurface>),
    BSplineCurveWithKnots(Arc<BSplineCurveWithKnots>),
    BSplineSurfaceWithKnots(Arc<BSplineSurfaceWithKnots>),
    Record(StepRecordRef),
}

impl StepGeomHandle {
    pub fn type_name(&self) -> &str {
        match self {
            Self::CartesianPoint(_) => "CARTESIAN_POINT",
            Self::Direction(_) => "DIRECTION",
            Self::Vector(_) => "VECTOR",
            Self::Axis1Placement(_) => "AXIS1_PLACEMENT",
            Self::Axis2Placement3d(_) => "AXIS2_PLACEMENT_3D",
            Self::CartesianTransformationOperator3d(_) => "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
            Self::Circle(_) => "CIRCLE",
            Self::Ellipse(_) => "ELLIPSE",
            Self::Plane(_) => "PLANE",
            Self::CylindricalSurface(_) => "CYLINDRICAL_SURFACE",
            Self::ConicalSurface(_) => "CONICAL_SURFACE",
            Self::SphericalSurface(_) => "SPHERICAL_SURFACE",
            Self::ToroidalSurface(_) => "TOROIDAL_SURFACE",
            Self::BSplineCurveWithKnots(_) => "B_SPLINE_CURVE_WITH_KNOTS",
            Self::BSplineSurfaceWithKnots(_) => "B_SPLINE_SURFACE_WITH_KNOTS",
            Self::Record(r) => r.type_name.as_str(),
        }
    }

    pub fn file_id(&self) -> Option<usize> {
        match self {
            Self::Record(r) => Some(r.file_id),
            _ => None,
        }
    }

    pub fn as_cartesian_point(&self) -> Option<&Arc<CartesianPoint>> {
        match self {
            Self::CartesianPoint(p) => Some(p),
            _ => None,
        }
    }

    pub fn as_direction(&self) -> Option<&Arc<Direction>> {
        match self {
            Self::Direction(d) => Some(d),
            _ => None,
        }
    }

    pub fn as_axis2_placement3d(&self) -> Option<&Arc<Axis2Placement3d>> {
        match self {
            Self::Axis2Placement3d(a) => Some(a),
            _ => None,
        }
    }

    pub fn as_cartesian_transformation_operator3d(
        &self,
    ) -> Option<&Arc<CartesianTransformationOperator3d>> {
        match self {
            Self::CartesianTransformationOperator3d(t) => Some(t),
            _ => None,
        }
    }

    pub fn as_axis1_placement(&self) -> Option<&Arc<Axis1Placement>> {
        match self {
            Self::Axis1Placement(a) => Some(a),
            _ => None,
        }
    }

    pub fn as_vector(&self) -> Option<&Arc<Vector>> {
        match self {
            Self::Vector(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_circle(&self) -> Option<&Arc<Circle>> {
        match self {
            Self::Circle(c) => Some(c),
            _ => None,
        }
    }

    pub fn as_ellipse(&self) -> Option<&Arc<Ellipse>> {
        match self {
            Self::Ellipse(e) => Some(e),
            _ => None,
        }
    }

    pub fn as_plane(&self) -> Option<&Arc<Plane>> {
        match self {
            Self::Plane(p) => Some(p),
            _ => None,
        }
    }

    pub fn as_cylindrical_surface(&self) -> Option<&Arc<CylindricalSurface>> {
        match self {
            Self::CylindricalSurface(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_conical_surface(&self) -> Option<&Arc<ConicalSurface>> {
        match self {
            Self::ConicalSurface(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_spherical_surface(&self) -> Option<&Arc<SphericalSurface>> {
        match self {
            Self::SphericalSurface(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_toroidal_surface(&self) -> Option<&Arc<ToroidalSurface>> {
        match self {
            Self::ToroidalSurface(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_bspline_curve_with_knots(&self) -> Option<&Arc<BSplineCurveWithKnots>> {
        match self {
            Self::BSplineCurveWithKnots(c) => Some(c),
            _ => None,
        }
    }

    pub fn as_bspline_surface_with_knots(&self) -> Option<&Arc<BSplineSurfaceWithKnots>> {
        match self {
            Self::BSplineSurfaceWithKnots(s) => Some(s),
            _ => None,
        }
    }
}
