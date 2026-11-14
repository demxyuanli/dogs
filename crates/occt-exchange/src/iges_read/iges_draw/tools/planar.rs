//! `IGESDraw_ToolPlanar`.

use super::super::entities::Planar;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, push_opt, push_opts, read_ents};

/// `IGESDraw_ToolPlanar::ReadOwnParams` (`cxx:37-93`).
pub fn read_planar(pr: &mut ParamReader<'_>) -> Result<Planar, String> {
    let nb_matrices = pr.read_integer().unwrap_or(0);
    let nbval = pr.read_integer().unwrap_or(0);
    let transform_matrix = pr.read_entity(true)?;
    let entities = if nbval > 0 {
        read_ents(pr, nbval)?
    } else {
        Vec::new()
    };
    Ok(Planar {
        nb_matrices,
        transform_matrix,
        entities,
    })
}

pub fn write_planar(e: &Planar) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.nb_matrices);
    emit_int(&mut params, e.entities.len() as i32);
    emit_ptr(&mut refs, &mut params, e.transform_matrix);
    for ent in &e.entities {
        emit_ptr(&mut refs, &mut params, *ent);
    }
    (params, refs)
}

pub fn own_shared_planar(e: &Planar) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.transform_matrix);
    push_opts(&mut v, &e.entities);
    v
}

/// `OwnCorrect` forces `nb_matrices` to 1 (`cxx:145-161`).
pub fn own_correct_planar(e: &mut Planar) -> bool {
    if e.nb_matrices == 1 {
        return false;
    }
    e.nb_matrices = 1;
    true
}

pub fn own_check_planar(e: &Planar) -> Vec<&'static str> {
    if e.nb_matrices != 1 {
        vec!["No. of Transformation matrices : Value != 1"]
    } else {
        Vec::new()
    }
}
