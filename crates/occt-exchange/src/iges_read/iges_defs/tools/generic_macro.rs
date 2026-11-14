//! `IGESDefs_ToolGenericData` / `ToolMacroDef`.

use super::super::entities::{AttrValue, GenericData, GenericDataPair, MacroDef};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_void, push_opt};

/// `IGESDefs_ToolGenericData::ReadOwnParams` (`cxx:41-147`).
pub fn read_generic_data(pr: &mut ParamReader<'_>) -> Result<GenericData, String> {
    let nb_property_values = pr.read_integer()?;
    let name = pr.read_text().unwrap_or_default();
    let num = pr.read_integer()?;
    if num <= 0 {
        return Err("Number of TYPE/VALUEs: Not Positive".into());
    }
    let mut pairs = Vec::with_capacity(num as usize);
    for _ in 0..num {
        let typ = pr.read_integer().unwrap_or(0);
        let value = match typ {
            0 | 5 => {
                pr.skip(1);
                AttrValue::None
            }
            1 => AttrValue::Integer(vec![pr.read_integer().unwrap_or(0)]),
            2 => AttrValue::Real(vec![pr.read_real().unwrap_or(0.0)]),
            3 => AttrValue::String(vec![pr.read_text().unwrap_or_default()]),
            4 => AttrValue::Entity(vec![pr.read_entity(true).unwrap_or(None)]),
            6 => AttrValue::Logical(vec![pr.read_boolean().unwrap_or(false)]),
            _ => AttrValue::None,
        };
        pairs.push(GenericDataPair { typ, value });
    }
    Ok(GenericData {
        nb_property_values,
        name,
        pairs,
    })
}

pub fn write_generic_data(e: &GenericData) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.name);
    emit_int(&mut params, e.pairs.len() as i32);
    for p in &e.pairs {
        emit_int(&mut params, p.typ);
        match &p.value {
            AttrValue::None => emit_void(&mut params),
            AttrValue::Integer(xs) => emit_int(&mut params, xs.first().copied().unwrap_or(0)),
            AttrValue::Real(xs) => emit_real(&mut params, xs.first().copied().unwrap_or(0.0)),
            AttrValue::String(xs) => {
                emit_text(&mut params, xs.first().map(String::as_str).unwrap_or(""))
            }
            AttrValue::Entity(xs) => {
                emit_ptr(&mut refs, &mut params, xs.first().copied().flatten())
            }
            AttrValue::Logical(xs) => {
                emit_int(
                    &mut params,
                    if xs.first().copied().unwrap_or(false) {
                        1
                    } else {
                        0
                    },
                )
            }
        }
    }
    (params, refs)
}

pub fn own_shared_generic_data(e: &GenericData) -> Vec<usize> {
    let mut out = Vec::new();
    for p in &e.pairs {
        if p.typ == 4 {
            if let AttrValue::Entity(xs) = &p.value {
                for x in xs {
                    push_opt(&mut out, *x);
                }
            }
        }
    }
    out
}

/// `IGESDefs_ToolMacroDef::ReadOwnParams` (`cxx:38-92`).
pub fn read_macro_def(pr: &mut ParamReader<'_>) -> Result<MacroDef, String> {
    let macro_name = pr.read_text().unwrap_or_default();
    let entity_type_id = pr.read_integer().unwrap_or(0);
    // Count remaining params leaving the last for ENDMACRO (`cxx:55-64`).
    let rem = pr.remaining();
    if rem == 0 {
        return Err("Number of Lang. Stats. : Not Positive".into());
    }
    let nbval = rem - 1;
    if nbval == 0 {
        return Err("Number of Lang. Stats. : Not Positive".into());
    }
    let mut language_statements = Vec::with_capacity(nbval);
    for _ in 0..nbval {
        language_statements.push(pr.read_text().unwrap_or_default());
    }
    let end_macro = pr.read_text().unwrap_or_default();
    Ok(MacroDef {
        macro_name,
        entity_type_id,
        language_statements,
        end_macro,
    })
}

pub fn write_macro_def(e: &MacroDef) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_text(&mut params, &e.macro_name);
    emit_int(&mut params, e.entity_type_id);
    for s in &e.language_statements {
        emit_text(&mut params, s);
    }
    emit_text(&mut params, &e.end_macro);
    (params, Vec::new())
}
