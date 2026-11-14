//! `IGESBasic_ToolAssocGroupType` / `ToolHierarchy` / `ToolName`.

use super::super::entities::{AssocGroupType, Hierarchy, Name};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_text};

/// `IGESBasic_ToolAssocGroupType::ReadOwnParams` (`cxx:35-56`).
pub fn read_assoc_group_type(pr: &mut ParamReader<'_>) -> Result<AssocGroupType, String> {
    let nb_data = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        2
    };
    let assoc_type = pr.read_integer()?;
    let name = pr.read_text().unwrap_or_default();
    Ok(AssocGroupType {
        nb_data,
        assoc_type,
        name,
    })
}

pub fn write_assoc_group_type(e: &AssocGroupType) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_data);
    emit_int(&mut params, e.assoc_type);
    emit_text(&mut params, &e.name);
    (params, Vec::new())
}

pub fn own_check_assoc_group_type(e: &AssocGroupType) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_data != 2 {
        msgs.push("Number of data fields != 2");
    }
    msgs
}

/// `IGESBasic_ToolHierarchy::ReadOwnParams` (`cxx:33-63`).
pub fn read_hierarchy(pr: &mut ParamReader<'_>) -> Result<Hierarchy, String> {
    Ok(Hierarchy {
        nb_property_values: pr.read_integer()?,
        line_font: pr.read_integer()?,
        view: pr.read_integer()?,
        entity_level: pr.read_integer()?,
        blank_status: pr.read_integer()?,
        line_weight: pr.read_integer()?,
        color_num: pr.read_integer()?,
    })
}

pub fn write_hierarchy(e: &Hierarchy) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.line_font);
    emit_int(&mut params, e.view);
    emit_int(&mut params, e.entity_level);
    emit_int(&mut params, e.blank_status);
    emit_int(&mut params, e.line_weight);
    emit_int(&mut params, e.color_num);
    (params, Vec::new())
}

pub fn own_check_hierarchy(e: &Hierarchy) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 6 {
        msgs.push("Number of Property Values != 6");
    }
    if e.line_font != 0 && e.line_font != 1 {
        msgs.push("InCorrect LineFont");
    }
    if e.view != 0 && e.view != 1 {
        msgs.push("InCorrect View");
    }
    if e.entity_level != 0 && e.entity_level != 1 {
        msgs.push("InCorrect EntityLevel");
    }
    // `cxx:145-149`: blank-status arm only reports LineWeight when blank is
    // neither 0 nor 1.
    if e.blank_status != 0 && e.blank_status != 1 {
        if e.line_weight != 0 && e.line_weight != 1 {
            msgs.push("InCorrect LineWeight");
        }
    }
    if e.color_num != 0 && e.color_num != 1 {
        msgs.push("InCorrect ColorNum");
    }
    msgs
}

/// `IGESBasic_ToolName::ReadOwnParams` (`cxx:35-50`).
pub fn read_name(pr: &mut ParamReader<'_>) -> Result<Name, String> {
    let nb_property_values = pr.read_integer()?;
    let value = pr.read_text().unwrap_or_default();
    Ok(Name {
        nb_property_values,
        value,
    })
}

pub fn write_name(e: &Name) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.value);
    (params, Vec::new())
}

pub fn own_check_name(e: &Name) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 1 {
        msgs.push("Number of Property Values != 1");
    }
    msgs
}
