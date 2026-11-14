//! `IGESDefs_ToolAssociativityDef` / `ToolAttributeDef` / `ToolAttributeTable`.

use super::super::entities::{
    AssociativityClass, AssociativityDef, AttrValue, AttributeDef, AttributeDefEntry,
    AttributeTable, AttributeTableCell,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_void, push_opt};

/// `IGESDefs_ToolAssociativityDef::ReadOwnParams` (`cxx:40-111`).
pub fn read_associativity_def(pr: &mut ParamReader<'_>) -> Result<AssociativityDef, String> {
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("No. of Class definitions: Not Positive".into());
    }
    let mut classes = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let back_pointer_req = pr.read_integer().unwrap_or(0);
        let class_order = pr.read_integer().unwrap_or(0);
        let num_item = pr.read_integer().unwrap_or(0);
        let mut items = Vec::with_capacity(num_item.max(0) as usize);
        for _ in 0..num_item.max(0) {
            items.push(pr.read_integer().unwrap_or(0));
        }
        classes.push(AssociativityClass {
            back_pointer_req,
            class_order,
            items,
        });
    }
    Ok(AssociativityDef { classes })
}

pub fn write_associativity_def(e: &AssociativityDef) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.classes.len() as i32);
    for c in &e.classes {
        emit_int(&mut params, c.back_pointer_req);
        emit_int(&mut params, c.class_order);
        emit_int(&mut params, c.items.len() as i32);
        for item in &c.items {
            emit_int(&mut params, *item);
        }
    }
    (params, Vec::new())
}

fn read_attr_values(
    pr: &mut ParamReader<'_>,
    data_type: i32,
    avc: i32,
) -> Result<AttrValue, String> {
    let n = avc.max(0) as usize;
    match data_type {
        0 | 5 => {
            for _ in 0..n {
                pr.skip(1);
            }
            Ok(AttrValue::None)
        }
        1 => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(pr.read_integer().unwrap_or(0));
            }
            Ok(AttrValue::Integer(v))
        }
        2 => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(pr.read_real().unwrap_or(0.0));
            }
            Ok(AttrValue::Real(v))
        }
        3 => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(pr.read_text().unwrap_or_default());
            }
            Ok(AttrValue::String(v))
        }
        4 => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(pr.read_entity(true).unwrap_or(None));
            }
            Ok(AttrValue::Entity(v))
        }
        6 => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(pr.read_boolean().unwrap_or(false));
            }
            Ok(AttrValue::Logical(v))
        }
        _ => Ok(AttrValue::None),
    }
}

fn emit_attr_value(params: &mut String, refs: &mut Vec<usize>, v: &AttrValue) {
    match v {
        AttrValue::None => emit_void(params),
        AttrValue::Integer(xs) => {
            for x in xs {
                emit_int(params, *x);
            }
        }
        AttrValue::Real(xs) => {
            for x in xs {
                emit_real(params, *x);
            }
        }
        AttrValue::String(xs) => {
            for x in xs {
                emit_text(params, x);
            }
        }
        AttrValue::Entity(xs) => {
            for x in xs {
                emit_ptr(refs, params, *x);
            }
        }
        AttrValue::Logical(xs) => {
            for x in xs {
                emit_int(params, if *x { 1 } else { 0 });
            }
        }
    }
}

fn shared_attr_value(out: &mut Vec<usize>, v: &AttrValue) {
    if let AttrValue::Entity(xs) = v {
        for p in xs {
            push_opt(out, *p);
        }
    }
}

/// `IGESDefs_ToolAttributeDef::ReadOwnParams` (`cxx:45-260`).
pub fn read_attribute_def(
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<AttributeDef, String> {
    let table_name = if pr.defined_else_skip() {
        Some(pr.read_text().unwrap_or_default())
    } else {
        None
    };
    let list_type = pr.read_integer()?;
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("Number of Attributes: Not Positive".into());
    }
    let fn_ = form_number;
    let mut attributes = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let attr_type = pr.read_integer().unwrap_or(0);
        let data_type = pr.read_integer().unwrap_or(0);
        let avc = if pr.defined_else_skip() {
            pr.read_integer().unwrap_or(1)
        } else {
            1
        };
        let (values, text_displays) = if fn_ > 0 {
            if fn_ == 2 {
                let n = avc.max(0) as usize;
                let mut ints = Vec::new();
                let mut reals = Vec::new();
                let mut strs = Vec::new();
                let mut ents = Vec::new();
                let mut logs = Vec::new();
                let mut tds = Vec::with_capacity(n);
                for _ in 0..n {
                    match data_type {
                        0 | 5 => pr.skip(1),
                        1 => ints.push(pr.read_integer().unwrap_or(0)),
                        2 => reals.push(pr.read_real().unwrap_or(0.0)),
                        3 => strs.push(pr.read_text().unwrap_or_default()),
                        4 => ents.push(pr.read_entity(true).unwrap_or(None)),
                        6 => logs.push(pr.read_boolean().unwrap_or(false)),
                        _ => {}
                    }
                    tds.push(pr.read_entity(true).unwrap_or(None));
                }
                let values = match data_type {
                    1 => AttrValue::Integer(ints),
                    2 => AttrValue::Real(reals),
                    3 => AttrValue::String(strs),
                    4 => AttrValue::Entity(ents),
                    6 => AttrValue::Logical(logs),
                    _ => AttrValue::None,
                };
                (values, tds)
            } else {
                (read_attr_values(pr, data_type, avc)?, Vec::new())
            }
        } else {
            (AttrValue::None, Vec::new())
        };
        attributes.push(AttributeDefEntry {
            attr_type,
            data_type,
            value_count: avc,
            values,
            text_displays,
        });
    }
    Ok(AttributeDef {
        form_number: fn_,
        table_name,
        list_type,
        attributes,
    })
}

pub fn write_attribute_def(e: &AttributeDef) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    match &e.table_name {
        Some(n) => emit_text(&mut params, n),
        None => emit_void(&mut params),
    }
    emit_int(&mut params, e.list_type);
    emit_int(&mut params, e.attributes.len() as i32);
    for a in &e.attributes {
        emit_int(&mut params, a.attr_type);
        emit_int(&mut params, a.data_type);
        emit_int(&mut params, a.value_count);
        if e.form_number > 0 {
            if e.form_number == 2 {
                let n = a.value_count.max(0) as usize;
                for j in 0..n {
                    match &a.values {
                        AttrValue::Integer(xs) => {
                            emit_int(&mut params, xs.get(j).copied().unwrap_or(0))
                        }
                        AttrValue::Real(xs) => {
                            emit_real(&mut params, xs.get(j).copied().unwrap_or(0.0))
                        }
                        AttrValue::String(xs) => {
                            emit_text(&mut params, xs.get(j).map(String::as_str).unwrap_or(""))
                        }
                        AttrValue::Entity(xs) => {
                            emit_ptr(&mut refs, &mut params, xs.get(j).copied().flatten())
                        }
                        AttrValue::Logical(xs) => emit_int(
                            &mut params,
                            if xs.get(j).copied().unwrap_or(false) {
                                1
                            } else {
                                0
                            },
                        ),
                        AttrValue::None => emit_void(&mut params),
                    }
                    emit_ptr(
                        &mut refs,
                        &mut params,
                        a.text_displays.get(j).copied().flatten(),
                    );
                }
            } else {
                emit_attr_value(&mut params, &mut refs, &a.values);
            }
        }
    }
    (params, refs)
}

pub fn own_shared_attribute_def(e: &AttributeDef) -> Vec<usize> {
    let mut out = Vec::new();
    if e.form_number > 0 {
        for a in &e.attributes {
            shared_attr_value(&mut out, &a.values);
            if e.form_number == 2 {
                for p in &a.text_displays {
                    push_opt(&mut out, *p);
                }
            }
        }
    }
    out
}

/// `IGESDefs_ToolAttributeTable::ReadOwnParams` (`cxx:44-171`).
///
/// `ab = ent->Definition()` is Structure cast to AttributeDef
/// (`IGESDefs_AttributeTable.cxx:65-67`). Without it, OCCT `AddFail`s
/// (`cxx:54-58`); the port returns the same failure.
pub fn read_attribute_table(
    form_number: i32,
    pr: &mut ParamReader<'_>,
    attribute_def: Option<&AttributeDef>,
) -> Result<AttributeTable, String> {
    let Some(ab) = attribute_def else {
        return Err("No Attribute Definition as Structure".into());
    };
    let na = ab.attributes.len() as i32;
    let mut nb_rows = 1;
    if form_number == 1 {
        nb_rows = pr.read_integer().unwrap_or(1);
    }
    let mut cells = Vec::with_capacity((na.max(0) as usize) * (nb_rows.max(0) as usize));
    // AttributeDef repeated once (Form 0) or <nr> times (Form 1) (`cxx:70-168`).
    for _k in 1..=nb_rows.max(0) {
        for attr in &ab.attributes {
            let avc = attr.value_count;
            let atype = attr.data_type;
            let values = match atype {
                0 | 5 => {
                    for _ in 0..avc.max(0) {
                        pr.skip(1);
                    }
                    AttrValue::None
                }
                1 => {
                    let mut v = Vec::with_capacity(avc.max(0) as usize);
                    for _ in 0..avc.max(0) {
                        v.push(pr.read_integer().unwrap_or(0));
                    }
                    AttrValue::Integer(v)
                }
                2 => {
                    let mut v = Vec::with_capacity(avc.max(0) as usize);
                    for _ in 0..avc.max(0) {
                        v.push(pr.read_real().unwrap_or(0.0));
                    }
                    AttrValue::Real(v)
                }
                3 => {
                    let mut v = Vec::with_capacity(avc.max(0) as usize);
                    for _ in 0..avc.max(0) {
                        v.push(pr.read_text().unwrap_or_default());
                    }
                    AttrValue::String(v)
                }
                4 => {
                    let mut v = Vec::with_capacity(avc.max(0) as usize);
                    for _ in 0..avc.max(0) {
                        v.push(pr.read_entity(true).unwrap_or(None));
                    }
                    AttrValue::Entity(v)
                }
                6 => {
                    // Stored as HArray1<int> 0/1 in OCCT; Logical matches AttrValue.
                    let mut v = Vec::with_capacity(avc.max(0) as usize);
                    for _ in 0..avc.max(0) {
                        v.push(pr.read_integer().unwrap_or(0) != 0);
                    }
                    AttrValue::Logical(v)
                }
                _ => AttrValue::None,
            };
            cells.push(AttributeTableCell { values });
        }
    }
    Ok(AttributeTable {
        form_number,
        nb_rows,
        cells,
    })
}

pub fn write_attribute_table(e: &AttributeTable) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    if e.form_number == 1 {
        emit_int(&mut params, e.nb_rows);
    }
    for c in &e.cells {
        emit_attr_value(&mut params, &mut refs, &c.values);
    }
    (params, refs)
}

pub fn own_shared_attribute_table(e: &AttributeTable) -> Vec<usize> {
    let mut out = Vec::new();
    for c in &e.cells {
        shared_attr_value(&mut out, &c.values);
    }
    out
}
