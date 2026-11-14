//! `IGESGraph_ToolColor`.

use super::super::entities::Color;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_real, emit_text};

/// `IGESGraph_ToolColor::ReadOwnParams` (`cxx:41-58`).
pub fn read_color(pr: &mut ParamReader<'_>) -> Result<Color, String> {
    let red = pr.read_real()?;
    let green = pr.read_real()?;
    let blue = pr.read_real()?;
    let color_name = if pr.remaining() > 0 && pr.is_param_text() {
        Some(pr.read_text()?)
    } else {
        None
    };
    Ok(Color {
        red,
        green,
        blue,
        color_name,
    })
}

pub fn write_color(e: &Color) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_real(&mut params, e.red);
    emit_real(&mut params, e.green);
    emit_real(&mut params, e.blue);
    if let Some(name) = &e.color_name {
        emit_text(&mut params, name);
    }
    (params, Vec::new())
}
