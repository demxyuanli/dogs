//! Property / associativity Tools: BasicDimension, DimensionDisplayData,
//! DimensionTolerance, DimensionUnits, DimensionedGeometry,
//! NewDimensionedGeometry.

use super::entities::{DimenEntity, DisplayNoteTriple, NewDimGeomItem};
use crate::iges_read::iges_data_param_reader::ParamReader;

/// CN 2. `IGESDimen_ToolBasicDimension::ReadOwnParams` (`cxx:40-`).
pub(super) fn read_basic_dimension(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nb_prop_val = pr.read_integer()?;
    let lower_left = pr.read_xy()?;
    let lower_right = pr.read_xy()?;
    let upper_right = pr.read_xy()?;
    let upper_left = pr.read_xy()?;
    Ok(DimenEntity::BasicDimension {
        nb_prop_val,
        lower_left,
        lower_right,
        upper_right,
        upper_left,
    })
}

/// CN 6. `IGESDimen_ToolDimensionDisplayData::ReadOwnParams` (`cxx:39-146`).
pub(super) fn read_dimension_display_data(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nb_props = pr.read_integer()?;
    let dim_type = pr.read_integer()?;
    let label_pos = pr.read_integer()?;
    let char_set = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        1
    };
    let l_string = pr.read_text()?;
    let deci_symb = pr.read_integer()?;
    let wit_line_ang = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        std::f64::consts::FRAC_PI_2
    };
    let text_align = pr.read_integer()?;
    let text_level = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let text_place = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let arr_head_orient = pr.read_integer()?;
    let init_val = pr.read_real()?;
    let tempnbval = pr.read_integer().unwrap_or(0);
    let mut notes = Vec::new();
    if tempnbval > 0 {
        notes.reserve(tempnbval as usize);
        for _ in 0..tempnbval {
            let note = pr.read_integer().unwrap_or(0);
            let start_index = pr.read_integer().unwrap_or(0);
            let end_index = pr.read_integer().unwrap_or(0);
            notes.push(DisplayNoteTriple {
                note,
                start_index,
                end_index,
            });
        }
    }
    Ok(DimenEntity::DimensionDisplayData {
        nb_props,
        dim_type,
        label_pos,
        char_set,
        l_string,
        deci_symb,
        wit_line_ang,
        text_align,
        text_level,
        text_place,
        arr_head_orient,
        init_val,
        notes,
    })
}

/// CN 7. `IGESDimen_ToolDimensionTolerance::ReadOwnParams` (`cxx:33-85`).
pub(super) fn read_dimension_tolerance(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nb_props = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        8
    };
    let second_tol_flag = pr.read_integer()?;
    let tol_type = pr.read_integer()?;
    let tol_place_flag = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        2
    };
    let upper_tol = pr.read_real()?;
    let lower_tol = pr.read_real()?;
    let sign_sup_flag = pr.read_boolean()?;
    let frac_flag = pr.read_integer()?;
    let precision = pr.read_integer()?;
    Ok(DimenEntity::DimensionTolerance {
        nb_props,
        second_tol_flag,
        tol_type,
        tol_place_flag,
        upper_tol,
        lower_tol,
        sign_sup_flag,
        frac_flag,
        precision,
    })
}

/// CN 8. `IGESDimen_ToolDimensionUnits::ReadOwnParams` (`cxx:36-80`).
pub(super) fn read_dimension_units(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nb_props = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        6
    };
    let second_dimen_pos = pr.read_integer()?;
    let units_indic = pr.read_integer()?;
    let char_set = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        1
    };
    let format_string = pr.read_text()?;
    let frac_flag = pr.read_integer()?;
    let precision = pr.read_integer()?;
    Ok(DimenEntity::DimensionUnits {
        nb_props,
        second_dimen_pos,
        units_indic,
        char_set,
        format_string,
        frac_flag,
        precision,
    })
}

/// CN 9. `IGESDimen_ToolDimensionedGeometry::ReadOwnParams` (`cxx:35-74`).
pub(super) fn read_dimensioned_geometry(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nb_dimen = pr.read_integer()?;
    let nbgeom = pr.read_integer()?;
    let dimension = pr.read_entity(false)?;
    let mut geometries = Vec::new();
    if nbgeom > 0 {
        geometries.reserve(nbgeom as usize);
        for _ in 0..nbgeom {
            geometries.push(pr.read_entity(true)?);
        }
    }
    Ok(DimenEntity::DimensionedGeometry {
        nb_dimen,
        dimension,
        geometries,
    })
}

/// CN 16. `IGESDimen_ToolNewDimensionedGeometry::ReadOwnParams` (`cxx:43-115`).
pub(super) fn read_new_dimensioned_geometry(
    pr: &mut ParamReader<'_>,
) -> Result<DimenEntity, String> {
    let nb_dimens = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        1
    };
    let num = pr.read_integer()?;
    if num <= 0 {
        return Err("IGESDimen_NewDimensionedGeometry geometry count is not positive".into());
    }
    let dimension = pr.read_entity(false)?;
    let dim_orient_flag = pr.read_integer()?;
    let angle = pr.read_real()?;
    let mut items = Vec::with_capacity(num as usize);
    for i in 1..=num {
        // Last geometry may be null (`cxx:93`).
        let geometry = pr.read_entity(i == num)?;
        let location_flag = pr.read_integer()?;
        let point = pr.read_xyz()?;
        items.push(NewDimGeomItem {
            geometry,
            location_flag,
            point,
        });
    }
    Ok(DimenEntity::NewDimensionedGeometry {
        nb_dimens,
        dimension,
        dim_orient_flag,
        angle,
        items,
    })
}
