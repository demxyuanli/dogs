//! Flow / PipingFlow IGESAppli Tools (402 forms 18 / 20).

use super::super::entities::{AppliEntity, Flow, PipingFlow};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_text, push_opts};

fn read_ents(pr: &mut ParamReader<'_>, nb: i32) -> Result<Vec<Option<usize>>, String> {
    if nb <= 0 {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        out.push(pr.read_entity(true)?);
    }
    Ok(out)
}

fn read_texts(pr: &mut ParamReader<'_>, nb: i32) -> Result<Vec<String>, String> {
    if nb <= 0 {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        out.push(pr.read_text().unwrap_or_default());
    }
    Ok(out)
}

/// CN 4. `IGESAppli_ToolFlow::ReadOwnParams` (`cxx:41-238`).
pub fn read_flow(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_context_flags = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        2
    };
    let nf = pr.read_integer().unwrap_or(0);
    let nc = pr.read_integer().unwrap_or(0);
    let nj = pr.read_integer().unwrap_or(0);
    let nn = pr.read_integer().unwrap_or(0);
    let nt = pr.read_integer().unwrap_or(0);
    let np = pr.read_integer().unwrap_or(0);
    let type_of_flow = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let function_flag = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let flow_assocs = read_ents(pr, nf)?;
    let connect_points = read_ents(pr, nc)?;
    let joins = read_ents(pr, nj)?;
    let flow_names = read_texts(pr, nn)?;
    let text_display_templates = read_ents(pr, nt)?;
    let cont_flow_assocs = read_ents(pr, np)?;
    Ok(AppliEntity::Flow(Flow {
        nb_context_flags,
        type_of_flow,
        function_flag,
        flow_assocs,
        connect_points,
        joins,
        flow_names,
        text_display_templates,
        cont_flow_assocs,
    }))
}

pub fn own_shared_flow(e: &Flow) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.flow_assocs);
    push_opts(&mut v, &e.connect_points);
    push_opts(&mut v, &e.joins);
    push_opts(&mut v, &e.text_display_templates);
    push_opts(&mut v, &e.cont_flow_assocs);
    v
}

pub fn write_flow(e: &Flow) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.nb_context_flags);
    emit_int(&mut params, e.flow_assocs.len() as i32);
    emit_int(&mut params, e.connect_points.len() as i32);
    emit_int(&mut params, e.joins.len() as i32);
    emit_int(&mut params, e.flow_names.len() as i32);
    emit_int(&mut params, e.text_display_templates.len() as i32);
    emit_int(&mut params, e.cont_flow_assocs.len() as i32);
    emit_int(&mut params, e.type_of_flow);
    emit_int(&mut params, e.function_flag);
    for p in &e.flow_assocs {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.connect_points {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.joins {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for s in &e.flow_names {
        emit_text(&mut params, s);
    }
    for p in &e.text_display_templates {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.cont_flow_assocs {
        emit_ptr(&mut refs, &mut params, *p);
    }
    (params, refs)
}

/// CN 17. `IGESAppli_ToolPipingFlow::ReadOwnParams` (`cxx:41-`).
pub fn read_piping_flow(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_context_flags = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        1
    };
    let nf = pr.read_integer().unwrap_or(0);
    let nc = pr.read_integer().unwrap_or(0);
    let nj = pr.read_integer().unwrap_or(0);
    let nn = pr.read_integer().unwrap_or(0);
    let nt = pr.read_integer().unwrap_or(0);
    let np = pr.read_integer().unwrap_or(0);
    let type_of_flow = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let flow_assocs = read_ents(pr, nf)?;
    let connect_points = read_ents(pr, nc)?;
    let joins = read_ents(pr, nj)?;
    let flow_names = read_texts(pr, nn)?;
    let text_display_templates = read_ents(pr, nt)?;
    let cont_flow_assocs = read_ents(pr, np)?;
    Ok(AppliEntity::PipingFlow(PipingFlow {
        nb_context_flags,
        type_of_flow,
        flow_assocs,
        connect_points,
        joins,
        flow_names,
        text_display_templates,
        cont_flow_assocs,
    }))
}

pub fn own_shared_piping_flow(e: &PipingFlow) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.flow_assocs);
    push_opts(&mut v, &e.connect_points);
    push_opts(&mut v, &e.joins);
    push_opts(&mut v, &e.text_display_templates);
    push_opts(&mut v, &e.cont_flow_assocs);
    v
}

pub fn write_piping_flow(e: &PipingFlow) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.nb_context_flags);
    emit_int(&mut params, e.flow_assocs.len() as i32);
    emit_int(&mut params, e.connect_points.len() as i32);
    emit_int(&mut params, e.joins.len() as i32);
    emit_int(&mut params, e.flow_names.len() as i32);
    emit_int(&mut params, e.text_display_templates.len() as i32);
    emit_int(&mut params, e.cont_flow_assocs.len() as i32);
    emit_int(&mut params, e.type_of_flow);
    for p in &e.flow_assocs {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.connect_points {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.joins {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for s in &e.flow_names {
        emit_text(&mut params, s);
    }
    for p in &e.text_display_templates {
        emit_ptr(&mut refs, &mut params, *p);
    }
    for p in &e.cont_flow_assocs {
        emit_ptr(&mut refs, &mut params, *p);
    }
    (params, refs)
}
