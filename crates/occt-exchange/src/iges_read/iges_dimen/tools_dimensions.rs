//! Dimension entity Tools: Angular / Curve / Diameter / Linear / Ordinate /
//! Point / Radius (`IGESDimen_Tool*Dimension*.cxx` ReadOwnParams).

use super::entities::DimenEntity;
use crate::iges_read::iges_data_param_reader::ParamReader;

/// CN 1. `IGESDimen_ToolAngularDimension::ReadOwnParams` (`cxx:42-91`).
pub(super) fn read_angular_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let first_witness = pr.read_entity(true)?;
    let second_witness = pr.read_entity(true)?;
    let vertex = pr.read_xy()?;
    let radius = pr.read_real()?;
    let first_leader = pr.read_entity(false)?;
    let second_leader = pr.read_entity(false)?;
    Ok(DimenEntity::AngularDimension {
        note,
        first_witness,
        second_witness,
        vertex,
        radius,
        first_leader,
        second_leader,
    })
}

/// CN 4. `IGESDimen_ToolCurveDimension::ReadOwnParams` (`cxx:38-91`).
pub(super) fn read_curve_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let first_curve = pr.read_entity(false)?;
    let second_curve = pr.read_entity(true)?;
    let first_leader = pr.read_entity(false)?;
    let second_leader = pr.read_entity(false)?;
    let first_witness = pr.read_entity(true)?;
    let second_witness = pr.read_entity(true)?;
    Ok(DimenEntity::CurveDimension {
        note,
        first_curve,
        second_curve,
        first_leader,
        second_leader,
        first_witness,
        second_witness,
    })
}

/// CN 5. `IGESDimen_ToolDiameterDimension::ReadOwnParams`.
pub(super) fn read_diameter_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let first_leader = pr.read_entity(false)?;
    let second_leader = pr.read_entity(true)?;
    let center = pr.read_xy()?;
    Ok(DimenEntity::DiameterDimension {
        note,
        first_leader,
        second_leader,
        center,
    })
}

/// CN 15. `IGESDimen_ToolLinearDimension::ReadOwnParams`.
pub(super) fn read_linear_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let first_leader = pr.read_entity(false)?;
    let second_leader = pr.read_entity(false)?;
    let first_witness = pr.read_entity(true)?;
    let second_witness = pr.read_entity(true)?;
    Ok(DimenEntity::LinearDimension {
        note,
        first_leader,
        second_leader,
        first_witness,
        second_witness,
    })
}

/// CN 18. `IGESDimen_ToolOrdinateDimension::ReadOwnParams` (`cxx:37-78`).
pub(super) fn read_ordinate_dimension(
    pr: &mut ParamReader<'_>,
    form: i32,
) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let (is_line, witness, leader) = if form == 0 {
        // `IsKind(WitnessLine|LeaderArrow)` needs the model; keep the pointer in
        // `witness` and mark `is_line` true as the form-0 single-slot path
        // (`cxx:49-68`). Transfer does not consume this package yet.
        let line_or_leader = pr.read_entity(true)?;
        (true, line_or_leader, None)
    } else {
        let witness = pr.read_entity(true)?;
        let leader = pr.read_entity(true)?;
        (false, witness, leader)
    };
    Ok(DimenEntity::OrdinateDimension {
        note,
        form,
        is_line,
        witness,
        leader,
    })
}

/// CN 19. `IGESDimen_ToolPointDimension::ReadOwnParams` (`cxx:38-70`).
pub(super) fn read_point_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let leader = pr.read_entity(false)?;
    let geom = if pr.is_param_entity() {
        pr.read_entity(true)?
    } else {
        None
    };
    Ok(DimenEntity::PointDimension {
        note,
        leader,
        geom,
    })
}

/// CN 20. `IGESDimen_ToolRadiusDimension::ReadOwnParams`.
pub(super) fn read_radius_dimension(
    pr: &mut ParamReader<'_>,
    form: i32,
) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let leader = pr.read_entity(false)?;
    let arc_center = pr.read_xy()?;
    let leader2 = if form == 1 {
        pr.read_entity(true)?
    } else {
        None
    };
    Ok(DimenEntity::RadiusDimension {
        note,
        leader,
        arc_center,
        leader2,
    })
}
