//! `IGESDefs_Tool*` — ReadOwnParams / WriteOwnParams / OwnShared / OwnCheck / OwnDump.
#![allow(dead_code)]

mod attribute;
mod generic_macro;
mod tabular_units;

pub use attribute::*;
pub use generic_macro::*;
pub use tabular_units::*;

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::DefsEntity;

/// Dispatch `ReadOwnParams` by protocol case number
/// (`IGESDefs_ReadWriteModule::ReadOwnParams`).
pub fn read_own_params(
    cn: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
    attribute_def: Option<&super::entities::AttributeDef>,
) -> Result<DefsEntity, String> {
    match cn {
        1 => Ok(DefsEntity::AssociativityDef(read_associativity_def(pr)?)),
        2 => Ok(DefsEntity::AttributeDef(read_attribute_def(form_number, pr)?)),
        3 => Ok(DefsEntity::AttributeTable(read_attribute_table(
            form_number,
            pr,
            attribute_def,
        )?)),
        4 => Ok(DefsEntity::GenericData(read_generic_data(pr)?)),
        5 => Ok(DefsEntity::MacroDef(read_macro_def(pr)?)),
        6 => Ok(DefsEntity::TabularData(read_tabular_data(pr)?)),
        7 => Ok(DefsEntity::UnitsData(read_units_data(pr)?)),
        _ => Err(format!("IGESDefs unknown case number {cn}")),
    }
}

/// `OwnShared` pointer list for shared-graph marking.
pub fn own_shared(ent: &DefsEntity) -> Vec<usize> {
    match ent {
        DefsEntity::AttributeDef(e) => own_shared_attribute_def(e),
        DefsEntity::AttributeTable(e) => own_shared_attribute_table(e),
        DefsEntity::GenericData(e) => own_shared_generic_data(e),
        _ => Vec::new(),
    }
}

/// Parameter text for `WriteOwnParams` (DE placeholders as `#k` indices into refs).
pub fn write_own_params(ent: &DefsEntity) -> (String, Vec<usize>) {
    match ent {
        DefsEntity::AssociativityDef(e) => write_associativity_def(e),
        DefsEntity::AttributeDef(e) => write_attribute_def(e),
        DefsEntity::AttributeTable(e) => write_attribute_table(e),
        DefsEntity::GenericData(e) => write_generic_data(e),
        DefsEntity::MacroDef(e) => write_macro_def(e),
        DefsEntity::TabularData(e) => write_tabular_data(e),
        DefsEntity::UnitsData(e) => write_units_data(e),
    }
}

pub fn own_check(_ent: &DefsEntity) -> Vec<&'static str> {
    Vec::new()
}

pub fn own_dump(ent: &DefsEntity) -> String {
    match ent {
        DefsEntity::AssociativityDef(e) => {
            format!("IGESDefs_AssociativityDef classes={}", e.classes.len())
        }
        DefsEntity::AttributeDef(e) => format!(
            "IGESDefs_AttributeDef form={} attrs={}",
            e.form_number,
            e.attributes.len()
        ),
        DefsEntity::AttributeTable(e) => format!(
            "IGESDefs_AttributeTable form={} rows={}",
            e.form_number, e.nb_rows
        ),
        DefsEntity::GenericData(e) => {
            format!("IGESDefs_GenericData name={} pairs={}", e.name, e.pairs.len())
        }
        DefsEntity::MacroDef(e) => format!(
            "IGESDefs_MacroDef id={} stmts={}",
            e.entity_type_id,
            e.language_statements.len()
        ),
        DefsEntity::TabularData(e) => format!(
            "IGESDefs_TabularData type={} indeps={}",
            e.property_type,
            e.indep_types.len()
        ),
        DefsEntity::UnitsData(e) => format!("IGESDefs_UnitsData units={}", e.units.len()),
    }
}

pub(super) fn push_opt(v: &mut Vec<usize>, p: Option<usize>) {
    if let Some(i) = p {
        v.push(i);
    }
}

pub(super) fn emit_ptr(refs: &mut Vec<usize>, params: &mut String, p: Option<usize>) {
    match p {
        Some(i) => {
            let k = refs.len();
            refs.push(i);
            if !params.is_empty() {
                params.push(',');
            }
            params.push_str(&format!("#{k}"));
        }
        None => {
            if !params.is_empty() {
                params.push(',');
            }
            params.push('0');
        }
    }
}

pub(super) fn emit_int(params: &mut String, n: i32) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&n.to_string());
}

pub(super) fn emit_real(params: &mut String, r: f64) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{r}"));
}

pub(super) fn emit_text(params: &mut String, s: &str) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{}H{s}", s.len()));
}

pub(super) fn emit_void(params: &mut String) {
    if !params.is_empty() {
        params.push(',');
    }
}
