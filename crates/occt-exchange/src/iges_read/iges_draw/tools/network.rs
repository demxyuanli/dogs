//! `IGESDraw_ToolNetworkSubfigure` / `IGESDraw_ToolNetworkSubfigureDef`.

use super::super::entities::{NetworkSubfigure, NetworkSubfigureDef};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_xyz, push_opt, push_opts, read_ents};

/// `IGESDraw_ToolNetworkSubfigure::ReadOwnParams` (`cxx:41-169`).
pub fn read_network_subfigure(pr: &mut ParamReader<'_>) -> Result<NetworkSubfigure, String> {
    let definition = pr.read_entity(false)?;
    let translation = pr.read_xyz()?;
    let scale_x = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        1.0
    };
    let scale_y = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        scale_x
    };
    let scale_z = if pr.defined_else_skip() {
        pr.read_real()?
    } else {
        scale_x
    };
    let type_flag = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let designator = if pr.defined_else_skip() {
        pr.read_text().unwrap_or_default()
    } else {
        String::new()
    };
    let designator_template = pr.read_entity(true)?;
    let mut connect_ok = true;
    let nbval = if pr.defined_else_skip() {
        match pr.read_integer() {
            Ok(n) => n,
            Err(_) => {
                connect_ok = false;
                0
            }
        }
    } else {
        0
    };
    let mut connect_points = Vec::new();
    if connect_ok && nbval > 0 {
        connect_points.reserve(nbval as usize);
        for _ in 0..nbval {
            connect_points.push(pr.read_entity(true).unwrap_or(None));
        }
    } else if nbval < 0 {
        return Err("Count of Connect point entities : Less than Zero".into());
    }
    Ok(NetworkSubfigure {
        definition,
        translation,
        scale_factor: [scale_x, scale_y, scale_z],
        type_flag,
        designator,
        designator_template,
        connect_points,
    })
}

pub fn write_network_subfigure(e: &NetworkSubfigure) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, e.definition);
    emit_xyz(&mut params, e.translation);
    emit_real(&mut params, e.scale_factor[0]);
    emit_real(&mut params, e.scale_factor[1]);
    emit_real(&mut params, e.scale_factor[2]);
    emit_int(&mut params, e.type_flag);
    emit_text(&mut params, &e.designator);
    emit_ptr(&mut refs, &mut params, e.designator_template);
    emit_int(&mut params, e.connect_points.len() as i32);
    for c in &e.connect_points {
        emit_ptr(&mut refs, &mut params, *c);
    }
    (params, refs)
}

pub fn own_shared_network_subfigure(e: &NetworkSubfigure) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.definition);
    push_opt(&mut v, e.designator_template);
    push_opts(&mut v, &e.connect_points);
    v
}

/// `IGESDraw_ToolNetworkSubfigureDef::ReadOwnParams` (`cxx:38-157`).
pub fn read_network_subfigure_def(
    pr: &mut ParamReader<'_>,
) -> Result<NetworkSubfigureDef, String> {
    let depth = pr.read_integer()?;
    let name = pr.read_text().unwrap_or_default();
    let entities = match pr.read_integer() {
        Ok(n) if n < 0 => {
            return Err("Number Of Child Entities : Not Positive".into());
        }
        Ok(n) if n > 0 => read_ents(pr, n)?,
        _ => Vec::new(),
    };
    let type_flag = pr.read_integer()?;
    let designator = if pr.defined_else_skip() {
        pr.read_text().unwrap_or_default()
    } else {
        String::new()
    };
    let designator_template = pr.read_entity(true)?;
    let mut pts_ok = true;
    let nb_pts = if pr.defined_else_skip() {
        match pr.read_integer() {
            Ok(n) => n,
            Err(_) => {
                pts_ok = false;
                0
            }
        }
    } else {
        0
    };
    let mut connect_points = Vec::new();
    if pts_ok {
        if nb_pts < 0 {
            return Err("Number Of Connect Points : Less Than Zero".into());
        }
        if nb_pts > 0 {
            connect_points.reserve(nb_pts as usize);
            for _ in 0..nb_pts {
                connect_points.push(pr.read_entity(true).unwrap_or(None));
            }
        }
    }
    Ok(NetworkSubfigureDef {
        depth,
        name,
        entities,
        type_flag,
        designator,
        designator_template,
        connect_points,
    })
}

pub fn write_network_subfigure_def(e: &NetworkSubfigureDef) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.depth);
    emit_text(&mut params, &e.name);
    emit_int(&mut params, e.entities.len() as i32);
    for ent in &e.entities {
        emit_ptr(&mut refs, &mut params, *ent);
    }
    emit_int(&mut params, e.type_flag);
    emit_text(&mut params, &e.designator);
    emit_ptr(&mut refs, &mut params, e.designator_template);
    emit_int(&mut params, e.connect_points.len() as i32);
    for c in &e.connect_points {
        emit_ptr(&mut refs, &mut params, *c);
    }
    (params, refs)
}

pub fn own_shared_network_subfigure_def(e: &NetworkSubfigureDef) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.entities);
    push_opt(&mut v, e.designator_template);
    push_opts(&mut v, &e.connect_points);
    v
}
