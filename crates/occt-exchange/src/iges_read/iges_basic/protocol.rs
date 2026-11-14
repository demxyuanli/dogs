//! `IGESBasic_Protocol` (`IGESBasic_Protocol.cxx`).
#![allow(dead_code)]

use super::entities::{
    CN_ASSOC_GROUP_TYPE, CN_EXTERNAL_REFERENCE_FILE, CN_EXTERNAL_REF_FILE,
    CN_EXTERNAL_REF_FILE_INDEX, CN_EXTERNAL_REF_FILE_NAME, CN_EXTERNAL_REF_LIB_NAME,
    CN_EXTERNAL_REF_NAME, CN_GROUP, CN_GROUP_WITHOUT_BACK_P, CN_HIERARCHY, CN_NAME,
    CN_ORDERED_GROUP, CN_ORDERED_GROUP_WITHOUT_BACK_P, CN_SINGLE_PARENT, CN_SINGULAR_SUBFIGURE,
    CN_SUBFIGURE_DEF,
};

/// `IGESBasic_Protocol::NbResources` — resource is IGESData (`cxx:39-47`).
pub fn nb_resources() -> i32 {
    1
}

/// Resource protocol is IGESData. Returns a tag only.
pub fn resource_protocol_name() -> &'static str {
    "IGESData"
}

/// `IGESBasic_Protocol::TypeNumber` (`cxx:50-116`).
pub fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESBasic_AssocGroupType" => CN_ASSOC_GROUP_TYPE,
        "IGESBasic_ExternalRefFile" => CN_EXTERNAL_REF_FILE,
        "IGESBasic_ExternalRefFileIndex" => CN_EXTERNAL_REF_FILE_INDEX,
        "IGESBasic_ExternalRefFileName" => CN_EXTERNAL_REF_FILE_NAME,
        "IGESBasic_ExternalRefLibName" => CN_EXTERNAL_REF_LIB_NAME,
        "IGESBasic_ExternalRefName" => CN_EXTERNAL_REF_NAME,
        "IGESBasic_ExternalReferenceFile" => CN_EXTERNAL_REFERENCE_FILE,
        "IGESBasic_Group" => CN_GROUP,
        "IGESBasic_GroupWithoutBackP" => CN_GROUP_WITHOUT_BACK_P,
        "IGESBasic_Hierarchy" => CN_HIERARCHY,
        "IGESBasic_Name" => CN_NAME,
        "IGESBasic_OrderedGroup" => CN_ORDERED_GROUP,
        "IGESBasic_OrderedGroupWithoutBackP" => CN_ORDERED_GROUP_WITHOUT_BACK_P,
        "IGESBasic_SingleParent" => CN_SINGLE_PARENT,
        "IGESBasic_SingularSubfigure" => CN_SINGULAR_SUBFIGURE,
        "IGESBasic_SubfigureDef" => CN_SUBFIGURE_DEF,
        _ => 0,
    }
}
