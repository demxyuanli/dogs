//! `IGESDraw_ToolCircArraySubfigure` / `IGESDraw_ToolRectArraySubfigure`.

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_xyz, push_opt};
use super::super::entities::{CircArraySubfigure, RectArraySubfigure};

/// `IGESDraw_ToolCircArraySubfigure::ReadOwnParams` (`cxx:40-103`).
pub fn read_circ_array_subfigure(pr: &mut ParamReader<'_>) -> Result<CircArraySubfigure, String> {
    let base = pr.read_entity(false)?;
    let nb_locations = pr.read_integer()?;
    let center = pr.read_xyz()?;
    let radius = pr.read_real()?;
    let start_angle = pr.read_real()?;
    let delta_angle = pr.read_real()?;
    let mut positions = Vec::new();
    let list_count = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if list_count < 0 {
        return Err("DO-DONT List Count : Less than Zero".into());
    }
    let flag = pr.read_integer()?;
    if list_count > 0 {
        positions.reserve(list_count as usize);
        for _ in 0..list_count {
            if let Ok(pos) = pr.read_integer() {
                positions.push(pos);
            }
        }
    }
    Ok(CircArraySubfigure {
        base,
        nb_locations,
        center,
        radius,
        start_angle,
        delta_angle,
        do_dont_flag: flag != 0,
        positions,
    })
}

pub fn write_circ_array_subfigure(e: &CircArraySubfigure) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, e.base);
    emit_int(&mut params, e.nb_locations);
    emit_xyz(&mut params, e.center);
    emit_real(&mut params, e.radius);
    emit_real(&mut params, e.start_angle);
    emit_real(&mut params, e.delta_angle);
    emit_int(&mut params, e.positions.len() as i32);
    emit_int(&mut params, i32::from(e.do_dont_flag));
    for p in &e.positions {
        emit_int(&mut params, *p);
    }
    (params, refs)
}

pub fn own_shared_circ_array_subfigure(e: &CircArraySubfigure) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.base);
    v
}

/// `IGESDraw_ToolRectArraySubfigure::ReadOwnParams` (`cxx:42-122`).
pub fn read_rect_array_subfigure(pr: &mut ParamReader<'_>) -> Result<RectArraySubfigure, String> {
    let base = pr.read_entity(false)?;
    let scale_factor = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        1.0
    };
    let lower_left = pr.read_xyz()?;
    let nb_columns = pr.read_integer()?;
    let nb_rows = pr.read_integer()?;
    let column_separation = pr.read_real()?;
    let row_separation = pr.read_real()?;
    let rotation_angle = pr.read_real()?;
    let mut positions = Vec::new();
    let list_count = match pr.read_integer() {
        Ok(n) => n,
        Err(_) => 0,
    };
    if list_count < 0 {
        return Err("DO-DONT List Count : Less than Zero".into());
    }
    let flag = pr.read_integer()?;
    if list_count > 0 {
        positions.reserve(list_count as usize);
        for _ in 0..list_count {
            if let Ok(pos) = pr.read_integer() {
                positions.push(pos);
            }
        }
    }
    Ok(RectArraySubfigure {
        base,
        scale_factor,
        lower_left,
        nb_columns,
        nb_rows,
        column_separation,
        row_separation,
        rotation_angle,
        do_dont_flag: flag != 0,
        positions,
    })
}

pub fn write_rect_array_subfigure(e: &RectArraySubfigure) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, e.base);
    emit_real(&mut params, e.scale_factor);
    emit_xyz(&mut params, e.lower_left);
    emit_int(&mut params, e.nb_columns);
    emit_int(&mut params, e.nb_rows);
    emit_real(&mut params, e.column_separation);
    emit_real(&mut params, e.row_separation);
    emit_real(&mut params, e.rotation_angle);
    emit_int(&mut params, e.positions.len() as i32);
    emit_int(&mut params, i32::from(e.do_dont_flag));
    for p in &e.positions {
        emit_int(&mut params, *p);
    }
    (params, refs)
}

pub fn own_shared_rect_array_subfigure(e: &RectArraySubfigure) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.base);
    v
}
