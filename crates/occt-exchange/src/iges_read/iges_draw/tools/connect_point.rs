//! `IGESDraw_ToolConnectPoint`.

use super::super::entities::ConnectPoint;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_text, emit_xyz, push_opt};

/// `IGESDraw_ToolConnectPoint::ReadOwnParams` (`cxx:41-126`).
pub fn read_connect_point(pr: &mut ParamReader<'_>) -> Result<ConnectPoint, String> {
    let point = pr.read_xyz()?;
    let display_symbol = pr.read_entity(true)?;
    let type_flag = pr.read_integer()?;
    let function_flag = pr.read_integer()?;
    let function_identifier = pr.read_text().unwrap_or_default();
    let identifier_template = pr.read_entity(true)?;
    let function_name = pr.read_text().unwrap_or_default();
    let function_template = pr.read_entity(true)?;
    let point_identifier = pr.read_integer()?;
    let function_code = pr.read_integer()?;
    let swap_flag = if pr.defined_else_skip() {
        pr.read_integer()? != 0
    } else {
        false
    };
    let owner_subfigure = pr.read_entity(true)?;
    Ok(ConnectPoint {
        point,
        display_symbol,
        type_flag,
        function_flag,
        function_identifier,
        identifier_template,
        function_name,
        function_template,
        point_identifier,
        function_code,
        swap_flag,
        owner_subfigure,
    })
}

pub fn write_connect_point(e: &ConnectPoint) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_xyz(&mut params, e.point);
    emit_ptr(&mut refs, &mut params, e.display_symbol);
    emit_int(&mut params, e.type_flag);
    emit_int(&mut params, e.function_flag);
    emit_text(&mut params, &e.function_identifier);
    emit_ptr(&mut refs, &mut params, e.identifier_template);
    emit_text(&mut params, &e.function_name);
    emit_ptr(&mut refs, &mut params, e.function_template);
    emit_int(&mut params, e.point_identifier);
    emit_int(&mut params, e.function_code);
    emit_int(&mut params, i32::from(e.swap_flag));
    emit_ptr(&mut refs, &mut params, e.owner_subfigure);
    (params, refs)
}

pub fn own_shared_connect_point(e: &ConnectPoint) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.display_symbol);
    push_opt(&mut v, e.identifier_template);
    push_opt(&mut v, e.function_template);
    push_opt(&mut v, e.owner_subfigure);
    v
}
