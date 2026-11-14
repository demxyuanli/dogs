//! `IGESDimen_ReadWriteModule` (`IGESDimen_ReadWriteModule.cxx`).
//!
//! `CaseIGES` selects the CN; `ReadOwnParams` dispatches to the matching Tool.

use super::entities::DimenEntity;
use super::{
    tools_dimensions, tools_lines, tools_notes, tools_properties,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

/// `IGESDimen_ReadWriteModule::CaseIGES` (`cxx:74-150`).
pub(in crate::iges_read) fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        106 => {
            if formnum == 20 || formnum == 21 {
                3
            } else if (31..40).contains(&formnum) {
                21
            } else if formnum == 40 {
                23
            } else {
                0
            }
        }
        202 => 1,
        204 => 4,
        206 => 5,
        208 => 10,
        210 => 11,
        212 => 12,
        213 => 17,
        214 => 14,
        216 => 15,
        218 => 18,
        220 => 19,
        222 => 20,
        228 => 13,
        230 => 22,
        402 => match formnum {
            13 => 9,
            21 => 16,
            _ => 0,
        },
        406 => match formnum {
            28 => 8,
            29 => 7,
            30 => 6,
            31 => 2,
            _ => 0,
        },
        _ => 0,
    }
}

/// `IGESDimen_ReadWriteModule::ReadOwnParams` (`cxx:152-392`).
pub(super) fn read_own_params(
    cn: i32,
    form: i32,
    pr: &mut ParamReader<'_>,
) -> Result<DimenEntity, String> {
    match cn {
        1 => tools_dimensions::read_angular_dimension(pr),
        2 => tools_properties::read_basic_dimension(pr),
        3 => tools_lines::read_center_line(pr),
        4 => tools_dimensions::read_curve_dimension(pr),
        5 => tools_dimensions::read_diameter_dimension(pr),
        6 => tools_properties::read_dimension_display_data(pr),
        7 => tools_properties::read_dimension_tolerance(pr),
        8 => tools_properties::read_dimension_units(pr),
        9 => tools_properties::read_dimensioned_geometry(pr),
        10 => tools_notes::read_flag_note(pr),
        11 => tools_notes::read_general_label(pr),
        12 => tools_notes::read_general_note(pr),
        13 => tools_notes::read_general_symbol(pr, form),
        14 => tools_lines::read_leader_arrow(pr),
        15 => tools_dimensions::read_linear_dimension(pr),
        16 => tools_properties::read_new_dimensioned_geometry(pr),
        17 => tools_notes::read_new_general_note(pr),
        18 => tools_dimensions::read_ordinate_dimension(pr, form),
        19 => tools_dimensions::read_point_dimension(pr),
        20 => tools_dimensions::read_radius_dimension(pr, form),
        21 => tools_lines::read_section(pr),
        22 => tools_lines::read_sectioned_area(pr, form),
        23 => tools_lines::read_witness_line(pr),
        _ => Err(format!("IGESDimen_ReadWriteModule unknown CN {cn}")),
    }
}

/// `IGESDimen_ReadWriteModule::WriteOwnParams` — not wired to the IGES writer
/// yet; retained as the CN map for a later write pass.
#[allow(dead_code)]
pub(super) fn write_own_params_cn_supported(cn: i32) -> bool {
    (1..=23).contains(&cn)
}
