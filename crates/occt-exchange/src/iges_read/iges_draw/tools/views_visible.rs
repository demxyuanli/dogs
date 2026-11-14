//! `IGESDraw_ToolViewsVisible` / `IGESDraw_ToolViewsVisibleWithAttr`.

use super::super::entities::{ViewsVisible, ViewsVisibleWithAttr};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, push_opt, push_opts, read_ents};

/// `IGESDraw_ToolViewsVisible::ReadOwnParams` (`cxx:37-124`).
pub fn read_views_visible(pr: &mut ParamReader<'_>) -> Result<ViewsVisible, String> {
    let nb_views = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nb_views <= 0 {
        return Err("Number Of Views Visible : Not Positive".into());
    }
    let nb_displayed = if pr.defined_else_skip() {
        pr.read_integer().unwrap_or(0)
    } else {
        0
    };
    if nb_displayed < 0 {
        return Err("Number Of Entities Displayed : Less than Zero".into());
    }
    let mut views = Vec::with_capacity(nb_views as usize);
    for _ in 0..nb_views {
        views.push(pr.read_entity(false).unwrap_or(None));
    }
    let displayed = if nb_displayed > 0 {
        read_ents(pr, nb_displayed)?
    } else {
        Vec::new()
    };
    Ok(ViewsVisible { views, displayed })
}

pub fn write_views_visible(e: &ViewsVisible) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    emit_int(&mut params, e.displayed.len() as i32);
    for v in &e.views {
        emit_ptr(&mut refs, &mut params, *v);
    }
    for d in &e.displayed {
        emit_ptr(&mut refs, &mut params, *d);
    }
    (params, refs)
}

/// OwnShared lists views only; displayed are Implied (`cxx:145-155`).
pub fn own_shared_views_visible(e: &ViewsVisible) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    v
}

pub fn own_implied_views_visible(e: &ViewsVisible) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.displayed);
    v
}

pub fn own_check_views_visible(_e: &ViewsVisible) -> Vec<&'static str> {
    Vec::new()
}

/// `IGESDraw_ToolViewsVisibleWithAttr::ReadOwnParams` (`cxx:44-210`).
pub fn read_views_visible_with_attr(
    pr: &mut ParamReader<'_>,
) -> Result<ViewsVisibleWithAttr, String> {
    let nb_blocks = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nb_blocks <= 0 {
        return Err("Number Of Blocks : Not Positive".into());
    }
    let nb_displayed = if pr.defined_else_skip() {
        pr.read_integer().unwrap_or(0)
    } else {
        0
    };
    if nb_displayed < 0 {
        return Err("Number Of Entities Displayed : Less than Zero".into());
    }
    let mut views = Vec::with_capacity(nb_blocks as usize);
    let mut line_fonts = Vec::with_capacity(nb_blocks as usize);
    let mut line_definitions = Vec::with_capacity(nb_blocks as usize);
    let mut color_values = Vec::with_capacity(nb_blocks as usize);
    let mut color_definitions = Vec::with_capacity(nb_blocks as usize);
    let mut line_weights = Vec::with_capacity(nb_blocks as usize);
    for _ in 0..nb_blocks {
        views.push(pr.read_entity(false).unwrap_or(None));
        let line_font = pr.read_integer().unwrap_or(0);
        line_fonts.push(line_font);
        // When line font value is 0, a definition entity may follow (`cxx:135-144`).
        let line_def = if line_font == 0 {
            pr.read_entity(true).unwrap_or(None)
        } else {
            None
        };
        line_definitions.push(line_def);
        let color_value = if pr.defined_else_skip() {
            pr.read_integer().unwrap_or(0)
        } else {
            0
        };
        if color_value < 0 {
            color_values.push(-1);
            color_definitions.push(ParamReader::entity_from_negative_de(color_value)?);
        } else {
            color_values.push(color_value);
            color_definitions.push(None);
        }
        line_weights.push(pr.read_integer().unwrap_or(0));
    }
    let displayed = if nb_displayed > 0 {
        read_ents(pr, nb_displayed)?
    } else {
        Vec::new()
    };
    Ok(ViewsVisibleWithAttr {
        views,
        line_fonts,
        line_definitions,
        color_values,
        color_definitions,
        line_weights,
        displayed,
    })
}

pub fn write_views_visible_with_attr(e: &ViewsVisibleWithAttr) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    emit_int(&mut params, e.displayed.len() as i32);
    for i in 0..e.views.len() {
        emit_ptr(&mut refs, &mut params, e.views[i]);
        let fv = e.line_fonts.get(i).copied().unwrap_or(0);
        emit_int(&mut params, fv);
        if fv == 0 {
            emit_ptr(
                &mut refs,
                &mut params,
                e.line_definitions.get(i).copied().flatten(),
            );
        }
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
        emit_int(&mut params, e.line_weights.get(i).copied().unwrap_or(0));
    }
    for d in &e.displayed {
        emit_ptr(&mut refs, &mut params, *d);
    }
    (params, refs)
}

pub fn own_shared_views_visible_with_attr(e: &ViewsVisibleWithAttr) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    for d in &e.line_definitions {
        push_opt(&mut v, *d);
    }
    for d in &e.color_definitions {
        push_opt(&mut v, *d);
    }
    v
}

pub fn own_check_views_visible_with_attr(_e: &ViewsVisibleWithAttr) -> Vec<&'static str> {
    Vec::new()
}
