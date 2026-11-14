//! `IGESGraph_Tool*` — ReadOwnParams / WriteOwnParams / OwnShared / OwnCheck / OwnDump.
#![allow(dead_code)]

mod color;
mod line_font;
mod properties;
mod text;

pub use color::*;
pub use line_font::*;
pub use properties::*;
pub use text::*;

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::GraphEntity;

/// Dispatch `ReadOwnParams` by protocol case number
/// (`IGESGraph_ReadWriteModule::ReadOwnParams`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<GraphEntity, String> {
    match cn {
        1 => Ok(GraphEntity::Color(read_color(pr)?)),
        2 => Ok(GraphEntity::DefinitionLevel(read_definition_level(pr)?)),
        3 => Ok(GraphEntity::DrawingSize(read_drawing_size(pr)?)),
        4 => Ok(GraphEntity::DrawingUnits(read_drawing_units(pr)?)),
        5 => Ok(GraphEntity::HighLight(read_high_light(pr)?)),
        6 => Ok(GraphEntity::IntercharacterSpacing(read_intercharacter_spacing(
            pr,
        )?)),
        7 => Ok(GraphEntity::LineFontDefPattern(read_line_font_def_pattern(
            pr,
        )?)),
        8 => Ok(GraphEntity::LineFontPredefined(read_line_font_predefined(
            pr,
        )?)),
        9 => Ok(GraphEntity::LineFontDefTemplate(read_line_font_def_template(
            pr,
        )?)),
        10 => Ok(GraphEntity::NominalSize(read_nominal_size(pr)?)),
        11 => Ok(GraphEntity::Pick(read_pick(pr)?)),
        12 => Ok(GraphEntity::TextDisplayTemplate(read_text_display_template(
            pr,
        )?)),
        13 => Ok(GraphEntity::TextFontDef(read_text_font_def(pr)?)),
        14 => Ok(GraphEntity::UniformRectGrid(read_uniform_rect_grid(pr)?)),
        _ => Err(format!("IGESGraph unknown case number {cn}")),
    }
}

/// `OwnShared` pointer list for shared-graph marking.
pub fn own_shared(ent: &GraphEntity) -> Vec<usize> {
    match ent {
        GraphEntity::LineFontDefTemplate(e) => own_shared_line_font_def_template(e),
        GraphEntity::TextDisplayTemplate(e) => own_shared_text_display_template(e),
        GraphEntity::TextFontDef(e) => own_shared_text_font_def(e),
        _ => Vec::new(),
    }
}

/// Parameter text for `WriteOwnParams` (DE placeholders as `#k` indices into refs).
pub fn write_own_params(ent: &GraphEntity) -> (String, Vec<usize>) {
    match ent {
        GraphEntity::Color(e) => write_color(e),
        GraphEntity::DefinitionLevel(e) => write_definition_level(e),
        GraphEntity::DrawingSize(e) => write_drawing_size(e),
        GraphEntity::DrawingUnits(e) => write_drawing_units(e),
        GraphEntity::HighLight(e) => write_high_light(e),
        GraphEntity::IntercharacterSpacing(e) => write_intercharacter_spacing(e),
        GraphEntity::LineFontDefPattern(e) => write_line_font_def_pattern(e),
        GraphEntity::LineFontPredefined(e) => write_line_font_predefined(e),
        GraphEntity::LineFontDefTemplate(e) => write_line_font_def_template(e),
        GraphEntity::NominalSize(e) => write_nominal_size(e),
        GraphEntity::Pick(e) => write_pick(e),
        GraphEntity::TextDisplayTemplate(e) => write_text_display_template(e),
        GraphEntity::TextFontDef(e) => write_text_font_def(e),
        GraphEntity::UniformRectGrid(e) => write_uniform_rect_grid(e),
    }
}

pub fn own_check(ent: &GraphEntity) -> Vec<&'static str> {
    match ent {
        GraphEntity::DrawingSize(e) => own_check_drawing_size(e),
        GraphEntity::DrawingUnits(e) => own_check_drawing_units(e),
        GraphEntity::HighLight(e) => own_check_high_light(e),
        GraphEntity::IntercharacterSpacing(e) => own_check_intercharacter_spacing(e),
        GraphEntity::LineFontPredefined(e) => own_check_line_font_predefined(e),
        GraphEntity::NominalSize(e) => own_check_nominal_size(e),
        GraphEntity::Pick(e) => own_check_pick(e),
        GraphEntity::UniformRectGrid(e) => own_check_uniform_rect_grid(e),
        _ => Vec::new(),
    }
}

pub fn own_dump(ent: &GraphEntity) -> String {
    match ent {
        GraphEntity::Color(e) => format!(
            "IGESGraph_Color rgb=({},{},{})",
            e.red, e.green, e.blue
        ),
        GraphEntity::DefinitionLevel(e) => {
            format!("IGESGraph_DefinitionLevel levels={}", e.level_numbers.len())
        }
        GraphEntity::DrawingSize(e) => {
            format!("IGESGraph_DrawingSize x={} y={}", e.x_size, e.y_size)
        }
        GraphEntity::DrawingUnits(e) => {
            format!("IGESGraph_DrawingUnits flag={} unit={}", e.flag, e.unit)
        }
        GraphEntity::HighLight(e) => {
            format!("IGESGraph_HighLight status={}", e.high_light_status)
        }
        GraphEntity::IntercharacterSpacing(e) => {
            format!("IGESGraph_IntercharacterSpacing iSpace={}", e.i_space)
        }
        GraphEntity::LineFontDefPattern(e) => format!(
            "IGESGraph_LineFontDefPattern segs={}",
            e.segment_lengths.len()
        ),
        GraphEntity::LineFontPredefined(e) => format!(
            "IGESGraph_LineFontPredefined code={}",
            e.line_font_pattern_code
        ),
        GraphEntity::LineFontDefTemplate(e) => format!(
            "IGESGraph_LineFontDefTemplate orientation={}",
            e.orientation
        ),
        GraphEntity::NominalSize(e) => {
            format!("IGESGraph_NominalSize value={}", e.nominal_size_value)
        }
        GraphEntity::Pick(e) => format!("IGESGraph_Pick status={}", e.pick_status),
        GraphEntity::TextDisplayTemplate(e) => {
            format!("IGESGraph_TextDisplayTemplate fontCode={}", e.font_code)
        }
        GraphEntity::TextFontDef(e) => format!(
            "IGESGraph_TextFontDef code={} chars={}",
            e.font_code,
            e.characters.len()
        ),
        GraphEntity::UniformRectGrid(e) => format!(
            "IGESGraph_UniformRectGrid finite={} line={}",
            e.finite, e.line
        ),
    }
}

pub(super) fn push_opt(v: &mut Vec<usize>, p: Option<usize>) {
    if let Some(i) = p {
        v.push(i);
    }
}

/// Format a DE pointer placeholder and record the ref.
pub(super) fn emit_ptr(refs: &mut Vec<usize>, params: &mut String, p: Option<usize>) {
    match p {
        Some(i) => {
            let k = refs.len();
            refs.push(i);
            if !params.is_empty() {
                params.push(',');
            }
            params.push_str(&format!("#{k}"));
        }
        None => {
            if !params.is_empty() {
                params.push(',');
            }
            params.push('0');
        }
    }
}

pub(super) fn emit_int(params: &mut String, n: i32) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&n.to_string());
}

pub(super) fn emit_real(params: &mut String, r: f64) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{r}"));
}

pub(super) fn emit_xy(params: &mut String, p: [f64; 2]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
}

pub(super) fn emit_xyz(params: &mut String, p: [f64; 3]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
    emit_real(params, p[2]);
}

pub(super) fn emit_text(params: &mut String, s: &str) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{}H{s}", s.len()));
}
