//! `IGESDraw_Tool*` — ReadOwnParams / WriteOwnParams / OwnShared / OwnCheck / OwnDump.
//!
//! Write/Check/Dump are ported for module fidelity; the current IGES writer does
//! not yet emit Draw entities, so those arms are pending wiring (not dead).
#![allow(dead_code)]

mod array_subfigure;
mod connect_point;
mod drawing;
mod label_display;
mod network;
mod perspective_view;
mod planar;
mod segmented_views;
mod view;
mod views_visible;

pub use array_subfigure::*;
pub use connect_point::*;
pub use drawing::*;
pub use label_display::*;
pub use network::*;
pub use perspective_view::*;
pub use planar::*;
pub use segmented_views::*;
pub use view::*;
pub use views_visible::*;

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::DrawEntity;

/// Dispatch `ReadOwnParams` by protocol case number
/// (`IGESDraw_ReadWriteModule::ReadOwnParams`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<DrawEntity, String> {
    match cn {
        1 => Ok(DrawEntity::CircArraySubfigure(read_circ_array_subfigure(pr)?)),
        2 => Ok(DrawEntity::ConnectPoint(read_connect_point(pr)?)),
        3 => Ok(DrawEntity::Drawing(read_drawing(pr)?)),
        4 => Ok(DrawEntity::DrawingWithRotation(read_drawing_with_rotation(pr)?)),
        5 => Ok(DrawEntity::LabelDisplay(read_label_display(pr)?)),
        6 => Ok(DrawEntity::NetworkSubfigure(read_network_subfigure(pr)?)),
        7 => Ok(DrawEntity::NetworkSubfigureDef(read_network_subfigure_def(pr)?)),
        8 => Ok(DrawEntity::PerspectiveView(read_perspective_view(pr)?)),
        9 => Ok(DrawEntity::Planar(read_planar(pr)?)),
        10 => Ok(DrawEntity::RectArraySubfigure(read_rect_array_subfigure(pr)?)),
        11 => Ok(DrawEntity::SegmentedViewsVisible(read_segmented_views_visible(pr)?)),
        12 => Ok(DrawEntity::View(read_view(pr)?)),
        13 => Ok(DrawEntity::ViewsVisible(read_views_visible(pr)?)),
        14 => Ok(DrawEntity::ViewsVisibleWithAttr(read_views_visible_with_attr(pr)?)),
        _ => Err(format!("IGESDraw unknown case number {cn}")),
    }
}

/// `OwnShared` pointer list for shared-graph marking.
pub fn own_shared(ent: &DrawEntity) -> Vec<usize> {
    match ent {
        DrawEntity::CircArraySubfigure(e) => own_shared_circ_array_subfigure(e),
        DrawEntity::ConnectPoint(e) => own_shared_connect_point(e),
        DrawEntity::Drawing(e) => own_shared_drawing(e),
        DrawEntity::DrawingWithRotation(e) => own_shared_drawing_with_rotation(e),
        DrawEntity::LabelDisplay(e) => own_shared_label_display(e),
        DrawEntity::NetworkSubfigure(e) => own_shared_network_subfigure(e),
        DrawEntity::NetworkSubfigureDef(e) => own_shared_network_subfigure_def(e),
        DrawEntity::PerspectiveView(_) => Vec::new(),
        DrawEntity::Planar(e) => own_shared_planar(e),
        DrawEntity::RectArraySubfigure(e) => own_shared_rect_array_subfigure(e),
        DrawEntity::SegmentedViewsVisible(e) => own_shared_segmented_views_visible(e),
        DrawEntity::View(e) => own_shared_view(e),
        DrawEntity::ViewsVisible(e) => own_shared_views_visible(e),
        DrawEntity::ViewsVisibleWithAttr(e) => own_shared_views_visible_with_attr(e),
    }
}

/// Parameter text for `WriteOwnParams` (DE placeholders as `#k` indices into refs).
pub fn write_own_params(ent: &DrawEntity) -> (String, Vec<usize>) {
    match ent {
        DrawEntity::CircArraySubfigure(e) => write_circ_array_subfigure(e),
        DrawEntity::ConnectPoint(e) => write_connect_point(e),
        DrawEntity::Drawing(e) => write_drawing(e),
        DrawEntity::DrawingWithRotation(e) => write_drawing_with_rotation(e),
        DrawEntity::LabelDisplay(e) => write_label_display(e),
        DrawEntity::NetworkSubfigure(e) => write_network_subfigure(e),
        DrawEntity::NetworkSubfigureDef(e) => write_network_subfigure_def(e),
        DrawEntity::PerspectiveView(e) => write_perspective_view(e),
        DrawEntity::Planar(e) => write_planar(e),
        DrawEntity::RectArraySubfigure(e) => write_rect_array_subfigure(e),
        DrawEntity::SegmentedViewsVisible(e) => write_segmented_views_visible(e),
        DrawEntity::View(e) => write_view(e),
        DrawEntity::ViewsVisible(e) => write_views_visible(e),
        DrawEntity::ViewsVisibleWithAttr(e) => write_views_visible_with_attr(e),
    }
}

pub fn own_check(ent: &DrawEntity) -> Vec<&'static str> {
    match ent {
        DrawEntity::Planar(e) => own_check_planar(e),
        DrawEntity::ViewsVisible(e) => own_check_views_visible(e),
        DrawEntity::ViewsVisibleWithAttr(e) => own_check_views_visible_with_attr(e),
        _ => Vec::new(),
    }
}

pub fn own_dump(ent: &DrawEntity) -> String {
    match ent {
        DrawEntity::CircArraySubfigure(e) => format!(
            "IGESDraw_CircArraySubfigure nbLocs={} radius={}",
            e.nb_locations, e.radius
        ),
        DrawEntity::ConnectPoint(e) => format!(
            "IGESDraw_ConnectPoint typeFlag={} functionFlag={}",
            e.type_flag, e.function_flag
        ),
        DrawEntity::Drawing(e) => format!("IGESDraw_Drawing views={}", e.views.len()),
        DrawEntity::DrawingWithRotation(e) => {
            format!("IGESDraw_DrawingWithRotation views={}", e.views.len())
        }
        DrawEntity::LabelDisplay(e) => {
            format!("IGESDraw_LabelDisplay placements={}", e.views.len())
        }
        DrawEntity::NetworkSubfigure(e) => {
            format!("IGESDraw_NetworkSubfigure typeFlag={}", e.type_flag)
        }
        DrawEntity::NetworkSubfigureDef(e) => {
            format!("IGESDraw_NetworkSubfigureDef depth={} name={}", e.depth, e.name)
        }
        DrawEntity::PerspectiveView(e) => {
            format!("IGESDraw_PerspectiveView viewNumber={}", e.view_number)
        }
        DrawEntity::Planar(e) => format!(
            "IGESDraw_Planar nbMatrices={} entities={}",
            e.nb_matrices,
            e.entities.len()
        ),
        DrawEntity::RectArraySubfigure(e) => format!(
            "IGESDraw_RectArraySubfigure cols={} rows={}",
            e.nb_columns, e.nb_rows
        ),
        DrawEntity::SegmentedViewsVisible(e) => {
            format!("IGESDraw_SegmentedViewsVisible blocks={}", e.views.len())
        }
        DrawEntity::View(e) => format!("IGESDraw_View viewNumber={}", e.view_number),
        DrawEntity::ViewsVisible(e) => format!(
            "IGESDraw_ViewsVisible views={} displayed={}",
            e.views.len(),
            e.displayed.len()
        ),
        DrawEntity::ViewsVisibleWithAttr(e) => format!(
            "IGESDraw_ViewsVisibleWithAttr views={} displayed={}",
            e.views.len(),
            e.displayed.len()
        ),
    }
}

pub(super) fn push_opt(v: &mut Vec<usize>, p: Option<usize>) {
    if let Some(i) = p {
        v.push(i);
    }
}

pub(super) fn push_opts(v: &mut Vec<usize>, items: &[Option<usize>]) {
    for p in items.iter().flatten() {
        v.push(*p);
    }
}

/// Read `nb` entity pointers (`PR.ReadEnts`).
pub(super) fn read_ents(
    pr: &mut ParamReader<'_>,
    nb: i32,
) -> Result<Vec<Option<usize>>, String> {
    if nb <= 0 {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        out.push(pr.read_entity(true)?);
    }
    Ok(out)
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

pub(super) fn emit_xyz(params: &mut String, p: [f64; 3]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
    emit_real(params, p[2]);
}

pub(super) fn emit_xy(params: &mut String, p: [f64; 2]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
}

pub(super) fn emit_text(params: &mut String, s: &str) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{}H{s}", s.len()));
}
