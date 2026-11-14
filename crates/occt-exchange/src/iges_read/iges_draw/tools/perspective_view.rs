//! `IGESDraw_ToolPerspectiveView`.

use super::super::entities::PerspectiveView;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_real, emit_xyz};

/// `IGESDraw_ToolPerspectiveView::ReadOwnParams` (`cxx:41-110`).
pub fn read_perspective_view(pr: &mut ParamReader<'_>) -> Result<PerspectiveView, String> {
    let view_number = pr.read_integer()?;
    let scale_factor = pr.read_real()?;
    let view_normal = pr.read_xyz()?;
    let view_reference = pr.read_xyz()?;
    let center_of_projection = pr.read_xyz()?;
    let view_up = pr.read_xyz()?;
    let view_plane_distance = pr.read_real()?;
    let mut top_left = [0.0, 0.0];
    let mut bottom_right = [0.0, 0.0];
    if let Ok(left) = pr.read_real() {
        top_left[0] = left;
    }
    if let Ok(right) = pr.read_real() {
        bottom_right[0] = right;
    }
    if let Ok(bottom) = pr.read_real() {
        bottom_right[1] = bottom;
    }
    if let Ok(top) = pr.read_real() {
        top_left[1] = top;
    }
    let depth_clip = pr.read_integer()?;
    let back_plane_distance = pr.read_real()?;
    let front_plane_distance = pr.read_real()?;
    Ok(PerspectiveView {
        view_number,
        scale_factor,
        view_normal,
        view_reference,
        center_of_projection,
        view_up,
        view_plane_distance,
        top_left,
        bottom_right,
        depth_clip,
        back_plane_distance,
        front_plane_distance,
    })
}

pub fn write_perspective_view(e: &PerspectiveView) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.view_number);
    emit_real(&mut params, e.scale_factor);
    emit_xyz(&mut params, e.view_normal);
    emit_xyz(&mut params, e.view_reference);
    emit_xyz(&mut params, e.center_of_projection);
    emit_xyz(&mut params, e.view_up);
    emit_real(&mut params, e.view_plane_distance);
    // File order: left, right, bottom, top (`cxx:64-90`).
    emit_real(&mut params, e.top_left[0]);
    emit_real(&mut params, e.bottom_right[0]);
    emit_real(&mut params, e.bottom_right[1]);
    emit_real(&mut params, e.top_left[1]);
    emit_int(&mut params, e.depth_clip);
    emit_real(&mut params, e.back_plane_distance);
    emit_real(&mut params, e.front_plane_distance);
    (params, Vec::new())
}
