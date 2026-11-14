//! `IGESSolid_Protocol` (`IGESSolid_Protocol.cxx`) — CSG CN table subset.
#![allow(dead_code)]

use super::entities::{
    CN_BLOCK, CN_BOOLEAN_TREE, CN_CONE_FRUSTUM, CN_CYLINDER, CN_ELLIPSOID, CN_RIGHT_ANGULAR_WEDGE,
    CN_SELECTED_COMPONENT, CN_SOLID_ASSEMBLY, CN_SOLID_INSTANCE, CN_SOLID_OF_LINEAR_EXTRUSION,
    CN_SOLID_OF_REVOLUTION, CN_SPHERE, CN_TORUS,
};

/// `IGESSolid_Protocol::NbResources` (`cxx:48-51`) — resource is IGESGeom.
pub(super) const NB_RESOURCES: i32 = 1;

/// Resource protocol name tag (`cxx:53-57`).
pub(super) fn resource_protocol_name() -> &'static str {
    "IGESGeom"
}

/// `IGESSolid_Protocol::TypeNumber` for the CSG subset (`cxx:59-157`).
pub(super) fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESSolid_Block" => CN_BLOCK,
        "IGESSolid_BooleanTree" => CN_BOOLEAN_TREE,
        "IGESSolid_ConeFrustum" => CN_CONE_FRUSTUM,
        "IGESSolid_Cylinder" => CN_CYLINDER,
        "IGESSolid_Ellipsoid" => CN_ELLIPSOID,
        "IGESSolid_RightAngularWedge" => CN_RIGHT_ANGULAR_WEDGE,
        "IGESSolid_SelectedComponent" => CN_SELECTED_COMPONENT,
        "IGESSolid_SolidAssembly" => CN_SOLID_ASSEMBLY,
        "IGESSolid_SolidInstance" => CN_SOLID_INSTANCE,
        "IGESSolid_SolidOfLinearExtrusion" => CN_SOLID_OF_LINEAR_EXTRUSION,
        "IGESSolid_SolidOfRevolution" => CN_SOLID_OF_REVOLUTION,
        "IGESSolid_Sphere" => CN_SPHERE,
        "IGESSolid_Torus" => CN_TORUS,
        _ => 0,
    }
}
