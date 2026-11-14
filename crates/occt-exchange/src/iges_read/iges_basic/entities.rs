//! IGESBasic entity records. Field layout mirrors each class `Init`.
//!
//! HIT transfer variants (`Group` / `SingleParent` / `SubfigureDef` /
//! `SingularSubfigure`) stay on `EntityData` for the transfer path; this enum
//! holds the remaining Basic types plus structured copies of the HIT fields
//! for WriteOwnParams / OwnDump.

#![allow(dead_code)]

/// Protocol case numbers (`IGESBasic_Protocol::TypeNumber`).
pub const CN_ASSOC_GROUP_TYPE: i32 = 1;
pub const CN_EXTERNAL_REF_FILE: i32 = 2;
pub const CN_EXTERNAL_REF_FILE_INDEX: i32 = 3;
pub const CN_EXTERNAL_REF_FILE_NAME: i32 = 4;
pub const CN_EXTERNAL_REF_LIB_NAME: i32 = 5;
pub const CN_EXTERNAL_REF_NAME: i32 = 6;
pub const CN_EXTERNAL_REFERENCE_FILE: i32 = 7;
pub const CN_GROUP: i32 = 8;
pub const CN_GROUP_WITHOUT_BACK_P: i32 = 9;
pub const CN_HIERARCHY: i32 = 10;
pub const CN_NAME: i32 = 11;
pub const CN_ORDERED_GROUP: i32 = 12;
pub const CN_ORDERED_GROUP_WITHOUT_BACK_P: i32 = 13;
pub const CN_SINGLE_PARENT: i32 = 14;
pub const CN_SINGULAR_SUBFIGURE: i32 = 15;
pub const CN_SUBFIGURE_DEF: i32 = 16;

/// Non-HIT Basic entities stored as `EntityData::Basic`.
#[derive(Clone, Debug)]
pub enum BasicEntity {
    AssocGroupType(AssocGroupType),
    ExternalRefFile(ExternalRefFile),
    ExternalRefFileIndex(ExternalRefFileIndex),
    ExternalRefFileName(ExternalRefFileName),
    ExternalRefLibName(ExternalRefLibName),
    ExternalRefName(ExternalRefName),
    ExternalReferenceFile(ExternalReferenceFile),
    Hierarchy(Hierarchy),
    Name(Name),
}

impl BasicEntity {
    pub fn case_number(&self) -> i32 {
        match self {
            Self::AssocGroupType(_) => CN_ASSOC_GROUP_TYPE,
            Self::ExternalRefFile(_) => CN_EXTERNAL_REF_FILE,
            Self::ExternalRefFileIndex(_) => CN_EXTERNAL_REF_FILE_INDEX,
            Self::ExternalRefFileName(_) => CN_EXTERNAL_REF_FILE_NAME,
            Self::ExternalRefLibName(_) => CN_EXTERNAL_REF_LIB_NAME,
            Self::ExternalRefName(_) => CN_EXTERNAL_REF_NAME,
            Self::ExternalReferenceFile(_) => CN_EXTERNAL_REFERENCE_FILE,
            Self::Hierarchy(_) => CN_HIERARCHY,
            Self::Name(_) => CN_NAME,
        }
    }
}

/// Type 406 form 23.
#[derive(Clone, Debug)]
pub struct AssocGroupType {
    pub nb_data: i32,
    pub assoc_type: i32,
    pub name: String,
}

/// Type 416 form 1.
#[derive(Clone, Debug)]
pub struct ExternalRefFile {
    pub file_id: String,
}

/// One index entry of Type 402 form 12.
#[derive(Clone, Debug)]
pub struct ExternalRefFileIndexEntry {
    pub name: String,
    pub entity: Option<usize>,
}

/// Type 402 form 12.
#[derive(Clone, Debug)]
pub struct ExternalRefFileIndex {
    pub entries: Vec<ExternalRefFileIndexEntry>,
}

/// Type 416 form 0 or 2.
#[derive(Clone, Debug)]
pub struct ExternalRefFileName {
    pub form_number: i32,
    pub file_id: String,
    pub reference_name: String,
}

/// Type 416 form 4.
#[derive(Clone, Debug)]
pub struct ExternalRefLibName {
    pub library_name: String,
    pub reference_name: String,
}

/// Type 416 form 3.
#[derive(Clone, Debug)]
pub struct ExternalRefName {
    pub reference_name: String,
}

/// Type 406 form 12.
#[derive(Clone, Debug)]
pub struct ExternalReferenceFile {
    pub names: Vec<String>,
}

/// Type 406 form 10.
#[derive(Clone, Debug)]
pub struct Hierarchy {
    pub nb_property_values: i32,
    pub line_font: i32,
    pub view: i32,
    pub entity_level: i32,
    pub blank_status: i32,
    pub line_weight: i32,
    pub color_num: i32,
}

/// Type 406 form 15.
#[derive(Clone, Debug)]
pub struct Name {
    pub nb_property_values: i32,
    pub value: String,
}
