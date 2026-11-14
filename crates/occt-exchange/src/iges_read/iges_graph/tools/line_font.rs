//! `IGESGraph_ToolLineFontDefPattern` / `ToolLineFontDefTemplate` / `ToolLineFontPredefined`.

use super::super::entities::{LineFontDefPattern, LineFontDefTemplate, LineFontPredefined};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, push_opt};

/// `IGESGraph_ToolLineFontDefPattern::ReadOwnParams` (`cxx:41-`).
pub fn read_line_font_def_pattern(pr: &mut ParamReader<'_>) -> Result<LineFontDefPattern, String> {
    let temp_nb_seg = pr.read_integer()?;
    let mut segment_lengths = Vec::new();
    if temp_nb_seg <= 0 {
        return Err("Number of Visible-Blank Segments : Not Positive".into());
    }
    segment_lengths.reserve(temp_nb_seg as usize);
    for _ in 0..temp_nb_seg {
        segment_lengths.push(pr.read_real()?);
    }
    let display_pattern = pr.read_text().unwrap_or_default();
    Ok(LineFontDefPattern {
        segment_lengths,
        display_pattern,
    })
}

pub fn write_line_font_def_pattern(e: &LineFontDefPattern) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.segment_lengths.len() as i32);
    for len in &e.segment_lengths {
        emit_real(&mut params, *len);
    }
    emit_text(&mut params, &e.display_pattern);
    (params, Vec::new())
}

/// `IGESGraph_ToolLineFontDefTemplate::ReadOwnParams` (`cxx:41-`).
pub fn read_line_font_def_template(pr: &mut ParamReader<'_>) -> Result<LineFontDefTemplate, String> {
    let orientation = pr.read_integer()?;
    let template_entity = pr.read_entity(true)?;
    let distance = pr.read_real()?;
    let scale = pr.read_real()?;
    Ok(LineFontDefTemplate {
        orientation,
        template_entity,
        distance,
        scale,
    })
}

pub fn write_line_font_def_template(e: &LineFontDefTemplate) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.orientation);
    emit_ptr(&mut refs, &mut params, e.template_entity);
    emit_real(&mut params, e.distance);
    emit_real(&mut params, e.scale);
    (params, refs)
}

pub fn own_shared_line_font_def_template(e: &LineFontDefTemplate) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.template_entity);
    v
}

/// `IGESGraph_ToolLineFontPredefined::ReadOwnParams` (`cxx:41-`).
pub fn read_line_font_predefined(pr: &mut ParamReader<'_>) -> Result<LineFontPredefined, String> {
    let nb_property_values = pr.read_integer()?;
    let line_font_pattern_code = pr.read_integer()?;
    Ok(LineFontPredefined {
        nb_property_values,
        line_font_pattern_code,
    })
}

pub fn write_line_font_predefined(e: &LineFontPredefined) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.line_font_pattern_code);
    (params, Vec::new())
}

pub fn own_check_line_font_predefined(e: &LineFontPredefined) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 1 {
        msgs.push("No. of Property values : Value != 1");
    }
    msgs
}
