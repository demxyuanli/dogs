//! `IGESDraw_ToolLabelDisplay` — leaders are IGESDimen_LeaderArrow pointers.

use super::super::entities::LabelDisplay;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_xyz, push_opts};

/// `IGESDraw_ToolLabelDisplay::ReadOwnParams` (`cxx:42-129`).
pub fn read_label_display(pr: &mut ParamReader<'_>) -> Result<LabelDisplay, String> {
    let nbval = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if nbval <= 0 {
        return Err("No. of Label placements : Not Positive".into());
    }
    let mut views = Vec::with_capacity(nbval as usize);
    let mut text_locations = Vec::with_capacity(nbval as usize);
    let mut leaders = Vec::with_capacity(nbval as usize);
    let mut label_levels = Vec::with_capacity(nbval as usize);
    let mut displayed = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        views.push(pr.read_entity(false).unwrap_or(None));
        text_locations.push(pr.read_xyz().unwrap_or([0.0, 0.0, 0.0]));
        // IGESDimen_LeaderArrow — store as entity pointer (Part A owns the type).
        leaders.push(pr.read_entity(false).unwrap_or(None));
        label_levels.push(pr.read_integer().unwrap_or(0));
        displayed.push(pr.read_entity(false).unwrap_or(None));
    }
    Ok(LabelDisplay {
        views,
        text_locations,
        leaders,
        label_levels,
        displayed,
    })
}

pub fn write_label_display(e: &LabelDisplay) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.views.len() as i32);
    for i in 0..e.views.len() {
        emit_ptr(&mut refs, &mut params, e.views[i]);
        let loc = e.text_locations.get(i).copied().unwrap_or([0.0, 0.0, 0.0]);
        emit_xyz(&mut params, loc);
        emit_ptr(&mut refs, &mut params, e.leaders.get(i).copied().flatten());
        emit_int(&mut params, e.label_levels.get(i).copied().unwrap_or(0));
        emit_ptr(&mut refs, &mut params, e.displayed.get(i).copied().flatten());
    }
    (params, refs)
}

pub fn own_shared_label_display(e: &LabelDisplay) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.views);
    push_opts(&mut v, &e.leaders);
    push_opts(&mut v, &e.displayed);
    v
}
