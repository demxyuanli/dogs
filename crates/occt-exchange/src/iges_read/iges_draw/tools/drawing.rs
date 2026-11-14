//! `IGESDraw_ToolDrawing` / `IGESDraw_ToolDrawingWithRotation`.

use super::super::entities::{Drawing, DrawingWithRotation};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_xy, push_opts, read_ents};

/// `IGESDraw_ToolDrawing::ReadOwnParams` (`cxx:43-126`).
pub fn read_drawing(pr: &mut ParamReader<'_>) -> Result<Drawing, String> {
    let mut views = Vec::new();
    let mut view_origins = Vec::new();
    let nb_views = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nb_views < 0 {
        return Err("Count of view entities : Less than zero".into());
    }
    if nb_views > 0 {
        views.reserve(nb_views as usize);
        view_origins.reserve(nb_views as usize);
        for _ in 0..nb_views {
            let view = pr.read_entity(true).unwrap_or(None);
            views.push(view);
            let origin = pr.read_xy().unwrap_or([0.0, 0.0]);
            view_origins.push(origin);
        }
    }
    let annotations = match pr.read_integer() {
        Ok(n) if n > 0 => read_ents(pr, n)?,
        Ok(n) if n < 0 => {
            return Err("Count of Annotation entities : Less than zero".into());
        }
        _ => Vec::new(),
    };
    Ok(Drawing {
        views,
        view_origins,
        annotations,
    })
}

pub fn write_drawing(e: &Drawing) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    for (i, view) in e.views.iter().enumerate() {
        emit_ptr(&mut refs, &mut params, *view);
        let origin = e.view_origins.get(i).copied().unwrap_or([0.0, 0.0]);
        emit_xy(&mut params, origin);
    }
    emit_int(&mut params, e.annotations.len() as i32);
    for a in &e.annotations {
        emit_ptr(&mut refs, &mut params, *a);
    }
    (params, refs)
}

pub fn own_shared_drawing(e: &Drawing) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    push_opts(&mut v, &e.annotations);
    v
}

/// `IGESDraw_ToolDrawingWithRotation::ReadOwnParams` (`cxx:43-145`).
pub fn read_drawing_with_rotation(
    pr: &mut ParamReader<'_>,
) -> Result<DrawingWithRotation, String> {
    let mut views = Vec::new();
    let mut view_origins = Vec::new();
    let mut orientation_angles = Vec::new();
    let nb_views = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nb_views <= 0 {
        return Err("Count of view entities : Not Positive".into());
    }
    views.reserve(nb_views as usize);
    view_origins.reserve(nb_views as usize);
    orientation_angles.reserve(nb_views as usize);
    for _ in 0..nb_views {
        let view = pr.read_entity(true).unwrap_or(None);
        views.push(view);
        let origin = pr.read_xy().unwrap_or([0.0, 0.0]);
        view_origins.push(origin);
        let angle = if pr.defined_else_skip() {
            pr.read_real().unwrap_or(0.0)
        } else {
            0.0
        };
        orientation_angles.push(angle);
    }
    let annotations = match pr.read_integer() {
        Ok(n) if n > 0 => read_ents(pr, n)?,
        Ok(n) if n < 0 => {
            return Err("Count of Annotation entities : Less than zero".into());
        }
        _ => Vec::new(),
    };
    Ok(DrawingWithRotation {
        views,
        view_origins,
        orientation_angles,
        annotations,
    })
}

pub fn write_drawing_with_rotation(e: &DrawingWithRotation) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    for (i, view) in e.views.iter().enumerate() {
        emit_ptr(&mut refs, &mut params, *view);
        let origin = e.view_origins.get(i).copied().unwrap_or([0.0, 0.0]);
        emit_xy(&mut params, origin);
        let angle = e.orientation_angles.get(i).copied().unwrap_or(0.0);
        emit_real(&mut params, angle);
    }
    emit_int(&mut params, e.annotations.len() as i32);
    for a in &e.annotations {
        emit_ptr(&mut refs, &mut params, *a);
    }
    (params, refs)
}

pub fn own_shared_drawing_with_rotation(e: &DrawingWithRotation) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    push_opts(&mut v, &e.annotations);
    v
}
