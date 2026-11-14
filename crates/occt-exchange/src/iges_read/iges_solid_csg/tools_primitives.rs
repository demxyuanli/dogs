//! Primitive CSG Tools: Block / Cylinder / Torus / ConeFrustum / Ellipsoid /
//! Sphere / RightAngularWedge (`IGESSolid_Tool*.cxx` ReadOwnParams).

use super::entities::SolidCsgEntity;
use crate::iges_read::iges_data_param_reader::ParamReader;

/// Optional real with `DefinedElseSkip` default (`IGESSolid_ToolBlock.cxx` etc.).
fn opt_real(pr: &mut ParamReader<'_>, default: f64) -> f64 {
    if pr.defined_else_skip() {
        pr.read_real().unwrap_or(default)
    } else {
        default
    }
}

fn opt_xyz(pr: &mut ParamReader<'_>, defaults: [f64; 3]) -> [f64; 3] {
    [
        opt_real(pr, defaults[0]),
        opt_real(pr, defaults[1]),
        opt_real(pr, defaults[2]),
    ]
}

/// CN 1. `IGESSolid_ToolBlock::ReadOwnParams` (`cxx:39-188`).
pub(super) fn read_block(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let size = pr.read_xyz()?;
    let corner = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let x_axis = opt_xyz(pr, [1.0, 0.0, 0.0]);
    let z_axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::Block {
        size,
        corner,
        x_axis,
        z_axis,
    })
}

/// CN 5. `IGESSolid_ToolCylinder::ReadOwnParams` (`cxx:38-141`).
pub(super) fn read_cylinder(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let height = pr.read_real()?;
    let radius = pr.read_real()?;
    let center = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::Cylinder {
        height,
        radius,
        center,
        axis,
    })
}

/// CN 23. `IGESSolid_ToolTorus::ReadOwnParams` (`cxx:39-142`).
pub(super) fn read_torus(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let major_radius = pr.read_real()?;
    let disc_radius = pr.read_real()?;
    let center = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::Torus {
        major_radius,
        disc_radius,
        center,
        axis,
    })
}

/// CN 3. `IGESSolid_ToolConeFrustum::ReadOwnParams` (`cxx:39-153`).
pub(super) fn read_cone_frustum(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let height = pr.read_real()?;
    let larger_radius = pr.read_real()?;
    let smaller_radius = opt_real(pr, 0.0);
    let center = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::ConeFrustum {
        height,
        larger_radius,
        smaller_radius,
        center,
        axis,
    })
}

/// CN 8. `IGESSolid_ToolEllipsoid::ReadOwnParams` (`cxx:39-178`).
pub(super) fn read_ellipsoid(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let size = pr.read_xyz()?;
    let center = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let x_axis = opt_xyz(pr, [1.0, 0.0, 0.0]);
    let z_axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::Ellipsoid {
        size,
        center,
        x_axis,
        z_axis,
    })
}

/// CN 13. `IGESSolid_ToolRightAngularWedge::ReadOwnParams` (`cxx:39-192`).
pub(super) fn read_right_angular_wedge(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let size = pr.read_xyz()?;
    let low_x = pr.read_real()?;
    let corner = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let x_axis = opt_xyz(pr, [1.0, 0.0, 0.0]);
    let z_axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::RightAngularWedge {
        size,
        low_x,
        corner,
        x_axis,
        z_axis,
    })
}

/// CN 20. `IGESSolid_ToolSphere::ReadOwnParams` (`cxx:38-89`).
pub(super) fn read_sphere(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let radius = pr.read_real()?;
    let center = opt_xyz(pr, [0.0, 0.0, 0.0]);
    Ok(SolidCsgEntity::Sphere { radius, center })
}
