//! `IGESDefs_Protocol` (`IGESDefs_Protocol.cxx`).
#![allow(dead_code)]

use super::entities::{
    CN_ASSOCIATIVITY_DEF, CN_ATTRIBUTE_DEF, CN_ATTRIBUTE_TABLE, CN_GENERIC_DATA, CN_MACRO_DEF,
    CN_TABULAR_DATA, CN_UNITS_DATA,
};

/// `IGESDefs_Protocol::NbResources` — resource is IGESGraph (`cxx:32-41`).
pub fn nb_resources() -> i32 {
    1
}

/// Resource protocol is IGESGraph. Returns a tag only.
pub fn resource_protocol_name() -> &'static str {
    "IGESGraph"
}

/// `IGESDefs_Protocol::TypeNumber` (`cxx:43-73`).
pub fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESDefs_AssociativityDef" => CN_ASSOCIATIVITY_DEF,
        "IGESDefs_AttributeDef" => CN_ATTRIBUTE_DEF,
        "IGESDefs_AttributeTable" => CN_ATTRIBUTE_TABLE,
        "IGESDefs_GenericData" => CN_GENERIC_DATA,
        "IGESDefs_MacroDef" => CN_MACRO_DEF,
        "IGESDefs_TabularData" => CN_TABULAR_DATA,
        "IGESDefs_UnitsData" => CN_UNITS_DATA,
        _ => 0,
    }
}
