//! `IGESGraph_ToolTextDisplayTemplate` / `ToolTextFontDef`.

use super::super::entities::{TextDisplayTemplate, TextFontChar, TextFontDef};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_xyz, push_opt};

/// `IGESGraph_ToolTextDisplayTemplate::ReadOwnParams` (`cxx:41-`).
pub fn read_text_display_template(pr: &mut ParamReader<'_>) -> Result<TextDisplayTemplate, String> {
    let box_width = pr.read_real()?;
    let box_height = pr.read_real()?;
    let mut font_code = 1;
    let mut font_entity = None;
    if pr.defined_else_skip() {
        font_code = pr.read_integer()?;
        if font_code < 0 {
            font_entity = ParamReader::entity_from_negative_de(font_code)?;
        }
    }
    let slant_angle = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        std::f64::consts::FRAC_PI_2
    };
    let rotation_angle = pr.read_real()?;
    let mirror_flag = pr.read_integer()?;
    let rotate_flag = pr.read_integer()?;
    let corner = pr.read_xyz()?;
    Ok(TextDisplayTemplate {
        box_width,
        box_height,
        font_code,
        font_entity,
        slant_angle,
        rotation_angle,
        mirror_flag,
        rotate_flag,
        corner,
    })
}

pub fn write_text_display_template(e: &TextDisplayTemplate) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_real(&mut params, e.box_width);
    emit_real(&mut params, e.box_height);
    if let Some(ent) = e.font_entity {
        // Negative DE placeholder when font is an entity reference.
        let k = refs.len();
        refs.push(ent);
        if !params.is_empty() {
            params.push(',');
        }
        params.push_str(&format!("-#{k}"));
    } else {
        emit_int(&mut params, e.font_code);
    }
    emit_real(&mut params, e.slant_angle);
    emit_real(&mut params, e.rotation_angle);
    emit_int(&mut params, e.mirror_flag);
    emit_int(&mut params, e.rotate_flag);
    emit_xyz(&mut params, e.corner);
    (params, refs)
}

pub fn own_shared_text_display_template(e: &TextDisplayTemplate) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.font_entity);
    v
}

/// `IGESGraph_ToolTextFontDef::ReadOwnParams` (`cxx:41-`).
pub fn read_text_font_def(pr: &mut ParamReader<'_>) -> Result<TextFontDef, String> {
    let font_code = pr.read_integer()?;
    let font_name = pr.read_text().unwrap_or_default();
    let (superseded_font, superseded_entity) = if pr.is_param_entity() {
        (-1, pr.read_entity(true)?)
    } else {
        (pr.read_integer()?, None)
    };
    let scale = pr.read_integer()?;
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("Count of characters in this defn : Not Positive".into());
    }
    let mut characters = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let ascii_code = pr.read_integer()?;
        let next_char_x = pr.read_integer()?;
        let next_char_y = pr.read_integer()?;
        let temp_motion = pr.read_integer()?;
        if temp_motion <= 0 {
            return Err("Count of Pen motions : Not Positive".into());
        }
        let mut pen_flags = Vec::with_capacity(temp_motion as usize);
        let mut move_pen_x = Vec::with_capacity(temp_motion as usize);
        let mut move_pen_y = Vec::with_capacity(temp_motion as usize);
        for _ in 0..temp_motion {
            let flag = if pr.defined_else_skip() {
                pr.read_integer()?
            } else {
                0
            };
            pen_flags.push(flag);
            move_pen_x.push(pr.read_integer()?);
            move_pen_y.push(pr.read_integer()?);
        }
        characters.push(TextFontChar {
            ascii_code,
            next_char_x,
            next_char_y,
            pen_flags,
            move_pen_x,
            move_pen_y,
        });
    }
    Ok(TextFontDef {
        font_code,
        font_name,
        superseded_font,
        superseded_entity,
        scale,
        characters,
    })
}

pub fn write_text_font_def(e: &TextFontDef) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.font_code);
    emit_text(&mut params, &e.font_name);
    if e.superseded_entity.is_some() {
        emit_ptr(&mut refs, &mut params, e.superseded_entity);
    } else {
        emit_int(&mut params, e.superseded_font);
    }
    emit_int(&mut params, e.scale);
    emit_int(&mut params, e.characters.len() as i32);
    for ch in &e.characters {
        emit_int(&mut params, ch.ascii_code);
        emit_int(&mut params, ch.next_char_x);
        emit_int(&mut params, ch.next_char_y);
        emit_int(&mut params, ch.pen_flags.len() as i32);
        for i in 0..ch.pen_flags.len() {
            emit_int(&mut params, ch.pen_flags[i]);
            emit_int(&mut params, ch.move_pen_x[i]);
            emit_int(&mut params, ch.move_pen_y[i]);
        }
    }
    (params, refs)
}

pub fn own_shared_text_font_def(e: &TextFontDef) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.superseded_entity);
    v
}
