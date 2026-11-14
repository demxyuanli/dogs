//! Swept solid Tools: SolidOfRevolution / SolidOfLinearExtrusion.

use super::entities::SolidCsgEntity;
use crate::iges_read::iges_data_param_reader::ParamReader;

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

/// CN 19. `IGESSolid_ToolSolidOfRevolution::ReadOwnParams` (`cxx:40-152`).
pub(super) fn read_solid_of_revolution(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let curve = pr.read_entity(true)?;
    let fraction = opt_real(pr, 1.0);
    let axis_point = opt_xyz(pr, [0.0, 0.0, 0.0]);
    let axis = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::SolidOfRevolution {
        curve,
        fraction,
        axis_point,
        axis,
    })
}

/// CN 18. `IGESSolid_ToolSolidOfLinearExtrusion::ReadOwnParams` (`cxx:38-104`).
pub(super) fn read_solid_of_linear_extrusion(
    pr: &mut ParamReader<'_>,
) -> Result<SolidCsgEntity, String> {
    let curve = pr.read_entity(true)?;
    let length = pr.read_real()?;
    let direction = opt_xyz(pr, [0.0, 0.0, 1.0]);
    Ok(SolidCsgEntity::SolidOfLinearExtrusion {
        curve,
        length,
        direction,
    })
}
