//! IGESDefs entity records. Field layout mirrors each class `Init`.

#![allow(dead_code)]

/// Protocol case numbers (`IGESDefs_Protocol::TypeNumber`).
pub const CN_ASSOCIATIVITY_DEF: i32 = 1;
pub const CN_ATTRIBUTE_DEF: i32 = 2;
pub const CN_ATTRIBUTE_TABLE: i32 = 3;
pub const CN_GENERIC_DATA: i32 = 4;
pub const CN_MACRO_DEF: i32 = 5;
pub const CN_TABULAR_DATA: i32 = 6;
pub const CN_UNITS_DATA: i32 = 7;

#[derive(Clone, Debug)]
pub enum DefsEntity {
    AssociativityDef(AssociativityDef),
    AttributeDef(AttributeDef),
    AttributeTable(AttributeTable),
    GenericData(GenericData),
    MacroDef(MacroDef),
    TabularData(TabularData),
    UnitsData(UnitsData),
}

impl DefsEntity {
    pub fn case_number(&self) -> i32 {
        match self {
            Self::AssociativityDef(_) => CN_ASSOCIATIVITY_DEF,
            Self::AttributeDef(_) => CN_ATTRIBUTE_DEF,
            Self::AttributeTable(_) => CN_ATTRIBUTE_TABLE,
            Self::GenericData(_) => CN_GENERIC_DATA,
            Self::MacroDef(_) => CN_MACRO_DEF,
            Self::TabularData(_) => CN_TABULAR_DATA,
            Self::UnitsData(_) => CN_UNITS_DATA,
        }
    }
}

/// One class definition entry of Type 302.
#[derive(Clone, Debug)]
pub struct AssociativityClass {
    pub back_pointer_req: i32,
    pub class_order: i32,
    pub items: Vec<i32>,
}

/// Type 302.
#[derive(Clone, Debug)]
pub struct AssociativityDef {
    pub classes: Vec<AssociativityClass>,
}

/// Typed attribute value payload for AttributeDef / GenericData.
#[derive(Clone, Debug)]
pub enum AttrValue {
    None,
    Integer(Vec<i32>),
    Real(Vec<f64>),
    String(Vec<String>),
    Entity(Vec<Option<usize>>),
    Logical(Vec<bool>),
}

/// One attribute of Type 322.
#[derive(Clone, Debug)]
pub struct AttributeDefEntry {
    pub attr_type: i32,
    pub data_type: i32,
    pub value_count: i32,
    pub values: AttrValue,
    /// Form 2: TextDisplayTemplate pointers per value.
    pub text_displays: Vec<Option<usize>>,
}

/// Type 322.
#[derive(Clone, Debug)]
pub struct AttributeDef {
    pub form_number: i32,
    pub table_name: Option<String>,
    pub list_type: i32,
    pub attributes: Vec<AttributeDefEntry>,
}

/// One cell of Type 422 AttributeTable (attr index, row).
#[derive(Clone, Debug)]
pub struct AttributeTableCell {
    pub values: AttrValue,
}

/// Type 422.
///
/// `ReadOwnParams` needs `Structure` -> `AttributeDef`
/// (`IGESDefs_ToolAttributeTable.cxx:52-58`). Directory Structure is not yet
/// on `DirLine`, so value layout cannot be resolved; the entity is retained
/// with form/rows and empty cells (gap marked).
#[derive(Clone, Debug)]
pub struct AttributeTable {
    pub form_number: i32,
    pub nb_rows: i32,
    pub cells: Vec<AttributeTableCell>,
}

/// One TYPE/VALUE pair of Type 406 form 27.
#[derive(Clone, Debug)]
pub struct GenericDataPair {
    pub typ: i32,
    pub value: AttrValue,
}

/// Type 406 form 27.
#[derive(Clone, Debug)]
pub struct GenericData {
    pub nb_property_values: i32,
    pub name: String,
    pub pairs: Vec<GenericDataPair>,
}

/// Type 306.
#[derive(Clone, Debug)]
pub struct MacroDef {
    pub macro_name: String,
    pub entity_type_id: i32,
    pub language_statements: Vec<String>,
    pub end_macro: String,
}

/// Type 406 form 11.
#[derive(Clone, Debug)]
pub struct TabularData {
    pub nb_property_values: i32,
    pub property_type: i32,
    pub nb_dependents: i32,
    pub indep_types: Vec<i32>,
    pub indep_nb_values: Vec<i32>,
    pub indep_values: Vec<Vec<f64>>,
    /// Dependent values accumulated on first slot (`ToolTabularData.cxx:105-135`).
    pub dep_values: Vec<f64>,
}

/// One unit row of Type 316.
#[derive(Clone, Debug)]
pub struct UnitsDataRow {
    pub unit_type: String,
    pub unit_value: String,
    pub scale: f64,
}

/// Type 316.
#[derive(Clone, Debug)]
pub struct UnitsData {
    pub units: Vec<UnitsDataRow>,
}
