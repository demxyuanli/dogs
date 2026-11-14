//! `IGESBasic_ToolSubfigureDef` / `ToolSingularSubfigure` — HIT transfer types.

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_xyz};

/// `IGESBasic_ToolSubfigureDef::ReadOwnParams` (`cxx:42-79`).
pub fn read_subfigure_def(pr: &mut ParamReader<'_>) -> Result<EntityData, String> {
    let depth = pr.read_integer()?;
    let name = pr.read_text()?;
    let nb = pr.read_integer()?;
    if nb < 0 {
        return Err("XSTEP_210: IGESBasic_ToolSubfigureDef.cxx:75".into());
    }
    let mut entities = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        entities.push(pr.read_entity(true)?);
    }
    Ok(EntityData::SubfigureDef {
        depth,
        name,
        entities,
    })
}

pub fn write_subfigure_def(
    depth: i32,
    name: &str,
    entities: &[Option<usize>],
) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, depth);
    emit_text(&mut params, name);
    emit_int(&mut params, entities.len() as i32);
    for e in entities {
        emit_ptr(&mut refs, &mut params, *e);
    }
    (params, refs)
}

/// `IGESBasic_ToolSingularSubfigure::ReadOwnParams` (`cxx:40-112`).
pub fn read_singular_subfigure(pr: &mut ParamReader<'_>) -> Result<EntityData, String> {
    let subfigure = pr
        .read_entity(false)?
        .ok_or_else(|| "XSTEP_212: IGESBasic_ToolSingularSubfigure.cxx:63".to_string())?;
    let translation = pr.read_xyz()?;
    let (has_scale, scale) = if pr.defined_else_skip() {
        (true, pr.read_real()?)
    } else {
        (false, 1.0)
    };
    Ok(EntityData::SingularSubfigure {
        subfigure,
        translation,
        has_scale,
        scale,
    })
}

pub fn write_singular_subfigure(
    subfigure: usize,
    translation: [f64; 3],
    has_scale: bool,
    scale: f64,
) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, Some(subfigure));
    emit_xyz(&mut params, translation);
    if has_scale {
        emit_real(&mut params, scale);
    }
    (params, refs)
}
