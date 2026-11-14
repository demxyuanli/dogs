//! Line / arrow / hatch Tools: CenterLine, Section, WitnessLine, LeaderArrow,
//! SectionedArea.

use super::entities::DimenEntity;
use crate::iges_read::iges_data_param_reader::ParamReader;

fn read_xy_point_list(pr: &mut ParamReader<'_>) -> Result<(i32, f64, Vec<[f64; 2]>), String> {
    // Shared layout of CenterLine / Section / WitnessLine (`ToolCenterLine.cxx:47-78`).
    let datatype = pr.read_integer()?;
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("IGESDimen point count is not positive".into());
    }
    let z_displacement = pr.read_real()?;
    let mut points = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        // A failed XY leaves a zero slot in OCCT; the port aborts the entity.
        points.push(pr.read_xy()?);
    }
    Ok((datatype, z_displacement, points))
}

/// CN 3. `IGESDimen_ToolCenterLine::ReadOwnParams` (`cxx:41-79`).
pub(super) fn read_center_line(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let (datatype, z_displacement, points) = read_xy_point_list(pr)?;
    Ok(DimenEntity::CenterLine {
        datatype,
        z_displacement,
        points,
    })
}

/// CN 21. `IGESDimen_ToolSection::ReadOwnParams`.
pub(super) fn read_section(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let (datatype, z_displacement, points) = read_xy_point_list(pr)?;
    Ok(DimenEntity::Section {
        datatype,
        z_displacement,
        points,
    })
}

/// CN 23. `IGESDimen_ToolWitnessLine::ReadOwnParams`.
pub(super) fn read_witness_line(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let (datatype, z_displacement, points) = read_xy_point_list(pr)?;
    Ok(DimenEntity::WitnessLine {
        datatype,
        z_displacement,
        points,
    })
}

/// CN 14. `IGESDimen_ToolLeaderArrow::ReadOwnParams` (`cxx:39-83`).
pub(super) fn read_leader_arrow(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("IGESDimen_LeaderArrow segment count is not positive".into());
    }
    let arrow_head_height = pr.read_real()?;
    let arrow_head_width = pr.read_real()?;
    let z_depth = pr.read_real()?;
    let arrow_head = pr.read_xy()?;
    let mut segment_tails = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        segment_tails.push(pr.read_xy()?);
    }
    Ok(DimenEntity::LeaderArrow {
        arrow_head_height,
        arrow_head_width,
        z_depth,
        arrow_head,
        segment_tails,
    })
}

/// CN 22. `IGESDimen_ToolSectionedArea::ReadOwnParams` (`cxx:38-82`).
pub(super) fn read_sectioned_area(
    pr: &mut ParamReader<'_>,
    form: i32,
) -> Result<DimenEntity, String> {
    let exterior = pr.read_entity(form == 1)?;
    let pattern = pr.read_integer()?;
    let passing_point = pr.read_xyz()?;
    let distance = pr.read_real()?;
    let angle = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        std::f64::consts::FRAC_PI_4
    };
    let nbislands = pr.read_integer().unwrap_or(0);
    let mut islands = Vec::new();
    if nbislands > 0 {
        islands.reserve(nbislands as usize);
        for _ in 0..nbislands {
            islands.push(pr.read_entity(true)?);
        }
    }
    Ok(DimenEntity::SectionedArea {
        exterior,
        pattern,
        passing_point,
        distance,
        angle,
        islands,
    })
}
