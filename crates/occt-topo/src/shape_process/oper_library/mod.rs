//! `ShapeProcess_OperLibrary` (`ShapeProcess_OperLibrary.cxx`, ~873 lines).
//!
//! Operator registration (`Init`) and the static operator bodies that
//! `ShapeProcess::RegisterOperator` installs. Each operator reads parameters
//! from [`super::ShapeProcessShapeContext`] and updates its result.

mod prelude {
    pub(crate) use std::collections::HashMap;
    pub(crate) use std::sync::{Mutex, OnceLock};

    pub(crate) use occt_core::kernel::geomabs::Shape as GeomAbsShape;
    pub(crate) use occt_core::precision::CONFUSION;
    pub(crate) use occt_core::toploc::TopLocLocation;

    pub(crate) use crate::abs::{Orientation, ShapeType};
    pub(crate) use crate::brep_tools_modifier::{Modification, Modifier, NewParameterInfo};
    pub(crate) use crate::builder::TopoBuilder;
    pub(crate) use crate::shape::TopoShape;
    pub(crate) use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
    pub(crate) use crate::shape_extend::SHAPEEXTEND_FAIL;
    pub(crate) use crate::shhealing::{
        shape_fix_same_parameter, ShapeConvertToBezier, ShapeCustomBSplineRestriction,
        ShapeCustomConvertToBSpline, ShapeCustomConvertToRevolution, ShapeCustomDirectModification,
        ShapeCustomRestrictionParameters, ShapeCustomSweptToElementary, ShapeDivideAngle,
        ShapeDivideClosed, ShapeDivideClosedEdges, ShapeDivideContinuity, ShapeFixFixSmallFace,
        ShapeFixFixSmallSolid, ShapeFixParameters, ShapeFixShape, ShapeFixShapeTolerance,
        ShapeFixSplitCommonVertex, ShapeFixWireframe,
    };
    pub(crate) use crate::topo_tools::{children_keep_orientation, is_same, shape_map_key, ShapeMapKey};

    pub(crate) use super::super::ShapeProcessShapeContext;
}

mod adapters;
mod apply_modifier;
mod operators_convert;
mod operators_fix;
mod registry;

pub use apply_modifier::apply_modifier;
pub use registry::{
    init, operator_names, run_operator, ShapeProcessOperator,
};
