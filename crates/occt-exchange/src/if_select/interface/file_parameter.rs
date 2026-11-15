//! `Interface_FileParameter` (`Interface_FileParameter.cxx`).

/// `Interface_ParamType` (`Interface_ParamType.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum ParamType {
    #[default]
    Misc,
    Integer,
    Real,
    Ident,
    Void,
    Text,
    Enum,
    Sub,
    Hexa,
}

/// One file parameter token (`Interface_FileParameter`).
#[derive(Debug, Clone, Default)]
pub struct FileParameter {
    pub value: String,
    pub param_type: ParamType,
    pub entity_number: i32,
}

impl FileParameter {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Init(val, typ)` owning copy (`cxx:27-34`).
    pub fn init(&mut self, val: &str, typ: ParamType) {
        self.value = val.to_string();
        self.param_type = typ;
        self.entity_number = 0;
    }

    /// `Init(CString, typ)` — store borrowed text by copy (`cxx:38-43`).
    pub fn init_cstr(&mut self, val: &str, typ: ParamType) {
        self.init(val, typ);
    }

    pub fn c_value(&self) -> &str {
        &self.value
    }

    pub fn param_type(&self) -> ParamType {
        self.param_type
    }

    pub fn set_entity_number(&mut self, num: i32) {
        self.entity_number = num;
    }

    pub fn entity_number(&self) -> i32 {
        self.entity_number
    }

    pub fn clear(&mut self) {
        self.value.clear();
    }
}
