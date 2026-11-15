//! Discriminated STEP geom handle stored on `ModelEntity`.

use std::sync::Arc;

use super::{
    Axis1Placement, Axis2Placement3d, CartesianPoint, CartesianTransformationOperator3d, Direction,
    Vector,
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
}
