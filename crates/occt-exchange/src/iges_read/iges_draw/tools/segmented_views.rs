//! `IGESDraw_ToolSegmentedViewsVisible`.

use super::super::entities::SegmentedViewsVisible;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, push_opt, push_opts};

/// `IGESDraw_ToolSegmentedViewsVisible::ReadOwnParams` (`cxx:39-175`).
pub fn read_segmented_views_visible(
    pr: &mut ParamReader<'_>,
) -> Result<SegmentedViewsVisible, String> {
    let nbval = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nbval <= 0 {
        return Err("No. of View/segment blocks : Not Positive".into());
    }
    let mut views = Vec::with_capacity(nbval as usize);
    let mut breakpoint_parameters = Vec::with_capacity(nbval as usize);
    let mut display_flags = Vec::with_capacity(nbval as usize);
    let mut color_values = Vec::with_capacity(nbval as usize);
    let mut color_definitions = Vec::with_capacity(nbval as usize);
    let mut line_font_values = Vec::with_capacity(nbval as usize);
    let mut line_font_definitions = Vec::with_capacity(nbval as usize);
    let mut line_weights = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        views.push(pr.read_entity(false).unwrap_or(None));
        breakpoint_parameters.push(pr.read_real().unwrap_or(0.0));
        display_flags.push(pr.read_integer().unwrap_or(0));
        let color_value = pr.read_integer().unwrap_or(0);
        if color_value < 0 {
            color_values.push(-1);
            color_definitions.push(ParamReader::entity_from_negative_de(color_value)?);
        } else {
            color_values.push(color_value);
            color_definitions.push(None);
        }
        let font_value = pr.read_integer().unwrap_or(0);
        if font_value < 0 {
            line_font_values.push(-1);
            line_font_definitions.push(ParamReader::entity_from_negative_de(font_value)?);
        } else {
            line_font_values.push(font_value);
            line_font_definitions.push(None);
        }
        line_weights.push(pr.read_integer().unwrap_or(0));
    }
    Ok(SegmentedViewsVisible {
        views,
        breakpoint_parameters,
        display_flags,
        color_values,
        color_definitions,
        line_font_values,
        line_font_definitions,
        line_weights,
    })
}

pub fn write_segmented_views_visible(e: &SegmentedViewsVisible) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    for i in 0..e.views.len() {
        emit_ptr(&mut refs, &mut params, e.views[i]);
        emit_real(
            &mut params,
            e.breakpoint_parameters.get(i).copied().unwrap_or(0.0),
        );
        emit_int(&mut params, e.display_flags.get(i).copied().unwrap_or(0));
        let cv = e.color_values.get(i).copied().unwrap_or(0);
        if cv < 0 {
            emit_ptr(
                &mut refs,
                &mut params,
                e.color_definitions.get(i).copied().flatten(),
            );
        } else {
            emit_int(&mut params, cv);
        }
        let fv = e.line_font_values.get(i).copied().unwrap_or(0);
        if fv < 0 {
            emit_ptr(
                &mut refs,
                &mut params,
                e.line_font_definitions.get(i).copied().flatten(),
            );
        } else {
            emit_int(&mut params, fv);
        }
        emit_int(&mut params, e.line_weights.get(i).copied().unwrap_or(0));
    }
    (params, refs)
}

pub fn own_shared_segmented_views_visible(e: &SegmentedViewsVisible) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    for d in &e.color_definitions {
        push_opt(&mut v, *d);
    }
    for d in &e.line_font_definitions {
        push_opt(&mut v, *d);
    }
    v
}
