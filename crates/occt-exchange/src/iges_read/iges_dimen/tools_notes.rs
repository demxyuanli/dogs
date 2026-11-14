//! Note / label / symbol Tools: GeneralNote, NewGeneralNote, GeneralLabel,
//! FlagNote, GeneralSymbol.

use super::entities::{DimenEntity, GeneralNoteString, NewGeneralNoteString};
use crate::iges_read::iges_data_param_reader::ParamReader;

/// CN 12. `IGESDimen_ToolGeneralNote::ReadOwnParams` (`cxx:46-216`).
pub(super) fn read_general_note(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("IGESDimen_GeneralNote string count is not positive".into());
    }
    let mut strings = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let nb_chars = pr.read_integer().unwrap_or(0);
        let box_width = pr.read_real().unwrap_or(0.0);
        let box_height = pr.read_real().unwrap_or(0.0);
        let (font_code, font_entity) = if pr.defined_else_skip() {
            let code = pr.read_integer()?;
            if code < 0 {
                let ent = ParamReader::entity_from_negative_de(code)?;
                (-1, ent)
            } else {
                (code, None)
            }
        } else {
            (1, None)
        };
        let slant_angle = if pr.defined_else_skip() {
            pr.read_real().unwrap_or(std::f64::consts::FRAC_PI_2)
        } else {
            std::f64::consts::FRAC_PI_2
        };
        let rotation_angle = pr.read_real().unwrap_or(0.0);
        let mirror_flag = pr.read_integer().unwrap_or(0);
        let rotate_flag = pr.read_integer().unwrap_or(0);
        let start_point = pr.read_xyz().unwrap_or([0.0, 0.0, 0.0]);
        let text = pr.read_text().unwrap_or_default();
        strings.push(GeneralNoteString {
            nb_chars,
            box_width,
            box_height,
            font_code,
            font_entity,
            slant_angle,
            rotation_angle,
            mirror_flag,
            rotate_flag,
            start_point,
            text,
        });
    }
    Ok(DimenEntity::GeneralNote { strings })
}

/// CN 17. `IGESDimen_ToolNewGeneralNote::ReadOwnParams` (`cxx:43-293`).
pub(super) fn read_new_general_note(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let width = pr.read_real()?;
    let height = pr.read_real()?;
    let justify_code = pr.read_integer()?;
    let area_loc = pr.read_xyz()?;
    let area_rotation_angle = pr.read_real()?;
    let base_line_pos = pr.read_xyz()?;
    let normal_interline_space = pr.read_real()?;
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("IGESDimen_NewGeneralNote string count is not positive".into());
    }
    let mut strings = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let char_display = pr.read_integer().unwrap_or(0);
        let char_width = pr.read_real().unwrap_or(0.0);
        let char_height = pr.read_real().unwrap_or(0.0);
        let inter_char_space = pr.read_real().unwrap_or(0.0);
        let interline_space = pr.read_real().unwrap_or(0.0);
        let font_style = pr.read_integer().unwrap_or(0);
        let char_angle = pr.read_real().unwrap_or(0.0);
        let control_code = pr.read_text().unwrap_or_default();
        let nb_chars = pr.read_integer().unwrap_or(0);
        let box_width = pr.read_real().unwrap_or(0.0);
        let box_height = pr.read_real().unwrap_or(0.0);
        let (char_set_code, char_set_entity) = if pr.defined_else_skip() {
            let code = pr.read_integer()?;
            if code < 0 {
                let ent = ParamReader::entity_from_negative_de(code)?;
                (-1, ent)
            } else {
                (code, None)
            }
        } else {
            (1, None)
        };
        let slant_angle = if pr.defined_else_skip() {
            pr.read_real().unwrap_or(std::f64::consts::FRAC_PI_2)
        } else {
            std::f64::consts::FRAC_PI_2
        };
        let rotation_angle = pr.read_real().unwrap_or(0.0);
        let mirror_flag = pr.read_integer().unwrap_or(0);
        let rotate_flag = pr.read_integer().unwrap_or(0);
        let start_point = pr.read_xyz().unwrap_or([0.0, 0.0, 0.0]);
        let text = pr.read_text().unwrap_or_default();
        strings.push(NewGeneralNoteString {
            char_display,
            char_width,
            char_height,
            inter_char_space,
            interline_space,
            font_style,
            char_angle,
            control_code,
            nb_chars,
            box_width,
            box_height,
            char_set_code,
            char_set_entity,
            slant_angle,
            rotation_angle,
            mirror_flag,
            rotate_flag,
            start_point,
            text,
        });
    }
    Ok(DimenEntity::NewGeneralNote {
        width,
        height,
        justify_code,
        area_loc,
        area_rotation_angle,
        base_line_pos,
        normal_interline_space,
        strings,
    })
}

/// CN 11. `IGESDimen_ToolGeneralLabel::ReadOwnParams` (`cxx:42-`).
pub(super) fn read_general_label(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let note = pr.read_entity(false)?;
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("IGESDimen_GeneralLabel leader count is not positive".into());
    }
    let mut leaders = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        leaders.push(pr.read_entity(true)?);
    }
    Ok(DimenEntity::GeneralLabel { note, leaders })
}

/// CN 10. `IGESDimen_ToolFlagNote::ReadOwnParams` (`cxx:41-92`).
pub(super) fn read_flag_note(pr: &mut ParamReader<'_>) -> Result<DimenEntity, String> {
    let lower_left = pr.read_xyz()?;
    let angle = pr.read_real()?;
    let note = pr.read_entity(false)?;
    let nbval = pr.read_integer().unwrap_or(0);
    if nbval < 0 {
        return Err("IGESDimen_FlagNote leader count is negative".into());
    }
    let mut leaders = Vec::new();
    if nbval > 0 {
        leaders.reserve(nbval as usize);
        for _ in 0..nbval {
            leaders.push(pr.read_entity(true)?);
        }
    }
    Ok(DimenEntity::FlagNote {
        lower_left,
        angle,
        note,
        leaders,
    })
}

/// CN 13. `IGESDimen_ToolGeneralSymbol::ReadOwnParams` (`cxx:40-116`).
pub(super) fn read_general_symbol(
    pr: &mut ParamReader<'_>,
    form: i32,
) -> Result<DimenEntity, String> {
    let note = if form == 0 && !pr.is_param_entity() {
        // `cxx:50-53`: skip the absent note slot.
        pr.skip(1);
        None
    } else {
        pr.read_entity(true)?
    };
    let num = pr.read_integer()?;
    if num <= 0 {
        return Err("IGESDimen_GeneralSymbol geometry count is not positive".into());
    }
    let mut geoms = Vec::with_capacity(num as usize);
    for _ in 0..num {
        geoms.push(pr.read_entity(true)?);
    }
    let nlead = pr.read_integer().unwrap_or(0);
    if nlead < 0 {
        return Err("IGESDimen_GeneralSymbol leader count is negative".into());
    }
    let mut leaders = Vec::new();
    if nlead > 0 {
        leaders.reserve(nlead as usize);
        for _ in 0..nlead {
            leaders.push(pr.read_entity(true)?);
        }
    }
    Ok(DimenEntity::GeneralSymbol {
        note,
        geoms,
        leaders,
    })
}
