//! `IGESSolid_ReadWriteModule` (`IGESSolid_ReadWriteModule.cxx`) — CSG subset.
//!
//! CaseIGES only claims constructive-solid type numbers. Analytic surfaces
//! (190-198) and B-rep (186, 502-514) remain on the existing parse arms.

use super::entities::SolidCsgEntity;
use super::{tools_assembly, tools_boolean, tools_primitives, tools_swept};
use crate::iges_read::iges_data_param_reader::ParamReader;

/// `IGESSolid_ReadWriteModule::CaseIGES` for the CSG subset (`cxx:74-129`).
pub(in crate::iges_read) fn case_iges(typenum: i32, _formnum: i32) -> i32 {
    match typenum {
        150 => 1,  // Block
        152 => 13, // RightAngularWedge
        154 => 5,  // Cylinder
        156 => 3,  // ConeFrustum
        158 => 20, // Sphere
        160 => 23, // Torus
        162 => 19, // SolidOfRevolution
        164 => 18, // SolidOfLinearExtrusion
        168 => 8,  // Ellipsoid
        180 => 2,  // BooleanTree
        182 => 14, // SelectedComponent
        184 => 16, // SolidAssembly
        430 => 17, // SolidInstance
        _ => 0,
    }
}

/// `IGESSolid_ReadWriteModule::ReadOwnParams` CSG arms (`cxx:132-382`).
pub(super) fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    match cn {
        1 => tools_primitives::read_block(pr),
        2 => tools_boolean::read_boolean_tree(pr),
        3 => tools_primitives::read_cone_frustum(pr),
        5 => tools_primitives::read_cylinder(pr),
        8 => tools_primitives::read_ellipsoid(pr),
        13 => tools_primitives::read_right_angular_wedge(pr),
        14 => tools_boolean::read_selected_component(pr),
        16 => tools_assembly::read_solid_assembly(pr),
        17 => tools_assembly::read_solid_instance(pr),
        18 => tools_swept::read_solid_of_linear_extrusion(pr),
        19 => tools_swept::read_solid_of_revolution(pr),
        20 => tools_primitives::read_sphere(pr),
        23 => tools_primitives::read_torus(pr),
        _ => Err(format!("IGESSolid_ReadWriteModule CSG unknown CN {cn}")),
    }
}

/// `WriteOwnParams` CN map retained for a later write pass.
#[allow(dead_code)]
pub(super) fn write_own_params_cn_supported(cn: i32) -> bool {
    matches!(cn, 1 | 2 | 3 | 5 | 8 | 13 | 14 | 16 | 17 | 18 | 19 | 20 | 23)
}
