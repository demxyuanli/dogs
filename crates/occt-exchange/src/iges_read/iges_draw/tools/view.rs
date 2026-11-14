//! `IGESDraw_ToolView`.

use super::super::entities::View;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, push_opt};

/// `IGESDraw_ToolView::ReadOwnParams` (`cxx:36-84`).
pub fn read_view(pr: &mut ParamReader<'_>) -> Result<View, String> {
    let view_number = pr.read_integer()?;
    let scale_factor = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        1.0
    };
    let left_plane = pr.read_entity(true)?;
    let top_plane = pr.read_entity(true)?;
    let right_plane = pr.read_entity(true)?;
    let bottom_plane = pr.read_entity(true)?;
    let back_plane = pr.read_entity(true)?;
    let front_plane = pr.read_entity(true)?;
    Ok(View {
        view_number,
        scale_factor,
        left_plane,
        top_plane,
        right_plane,
        bottom_plane,
        back_plane,
        front_plane,
    })
}

pub fn write_view(e: &View) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.view_number);
    emit_real(&mut params, e.scale_factor);
    emit_ptr(&mut refs, &mut params, e.left_plane);
    emit_ptr(&mut refs, &mut params, e.top_plane);
    emit_ptr(&mut refs, &mut params, e.right_plane);
    emit_ptr(&mut refs, &mut params, e.bottom_plane);
    emit_ptr(&mut refs, &mut params, e.back_plane);
    emit_ptr(&mut refs, &mut params, e.front_plane);
    (params, refs)
}

pub fn own_shared_view(e: &View) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.left_plane);
    push_opt(&mut v, e.top_plane);
    push_opt(&mut v, e.right_plane);
    push_opt(&mut v, e.bottom_plane);
    push_opt(&mut v, e.back_plane);
    push_opt(&mut v, e.front_plane);
    v
}
