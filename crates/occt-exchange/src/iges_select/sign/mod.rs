//! IGESSelect Signature subclasses.

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;
use crate::if_select::signature::{Signature, SignatureBase};

use crate::iges_select::iges_entity_info::as_iges_info;

/// `IGESSelect_IGESTypeForm`.
pub struct IgesTypeForm {
    base: SignatureBase,
    with_form: bool,
}

impl IgesTypeForm {
    pub fn new(with_form: bool) -> Self {
        let name = if with_form {
            "IGES Type & Form Numbers"
        } else {
            "IGES Type Number"
        };
        Self {
            base: SignatureBase::new(name),
            with_form,
        }
    }
    pub fn set_form(&mut self, with_form: bool) {
        self.with_form = with_form;
        self.base.name = if with_form {
            "IGES Type & Form Numbers".to_string()
        } else {
            "IGES Type Number".to_string()
        };
    }
}

impl Signature for IgesTypeForm {
    fn name(&self) -> &str {
        &self.base.name
    }
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        let Some(info) = as_iges_info(model) else {
            return "?".to_string();
        };
        let Some(typenum) = info.iges_type_number(ent) else {
            return "?".to_string();
        };
        let formnum = info.iges_form_number(ent).unwrap_or(0);
        let unk = model.is_unknown_entity(ent);
        if unk {
            if self.with_form {
                format!("{typenum} {formnum} (?)")
            } else {
                format!("{typenum} (?)")
            }
        } else if self.with_form {
            format!("{typenum} {formnum}")
        } else {
            format!("{typenum}")
        }
    }
}

/// `IGESSelect_IGESName`.
pub struct IgesName {
    base: SignatureBase,
}

impl Default for IgesName {
    fn default() -> Self {
        Self::new()
    }
}

impl IgesName {
    pub fn new() -> Self {
        Self {
            base: SignatureBase::new("IGES Name"),
        }
    }
}

impl Signature for IgesName {
    fn name(&self) -> &str {
        &self.base.name
    }
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        let Some(info) = as_iges_info(model) else {
            return String::new();
        };
        info.name_value(ent).unwrap_or_default()
    }
}

/// `IGESSelect_SignStatus`.
pub struct SignStatus {
    base: SignatureBase,
}

impl Default for SignStatus {
    fn default() -> Self {
        Self::new()
    }
}

impl SignStatus {
    pub fn new() -> Self {
        Self {
            base: SignatureBase::new("IGES Status"),
        }
    }
}

impl Signature for SignStatus {
    fn name(&self) -> &str {
        &self.base.name
    }
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        let Some(info) = as_iges_info(model) else {
            return String::new();
        };
        let blank = info.blank_status(ent).unwrap_or(0);
        let sub = info.subordinate_status(ent).unwrap_or(0);
        format!("Blank:{blank} Sub:{sub}")
    }
}

/// `IGESSelect_SignLevelNumber`.
pub struct SignLevelNumber {
    base: SignatureBase,
    as_counter: bool,
}

impl SignLevelNumber {
    pub fn new(as_counter: bool) -> Self {
        Self {
            base: SignatureBase::new("IGES Level Number"),
            as_counter,
        }
    }
}

impl Signature for SignLevelNumber {
    fn name(&self) -> &str {
        &self.base.name
    }
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        let Some(info) = as_iges_info(model) else {
            return String::new();
        };
        let lev = info.level_number(ent).unwrap_or(0);
        if self.as_counter {
            format!("{lev}")
        } else {
            format!("Level {lev}")
        }
    }
}

/// `IGESSelect_SignColor` — skeleton.
pub struct SignColor {
    base: SignatureBase,
    mode: i32,
}

impl SignColor {
    pub fn new(mode: i32) -> Self {
        Self {
            base: SignatureBase::new("IGES Color"),
            mode,
        }
    }
}

impl Signature for SignColor {
    fn name(&self) -> &str {
        &self.base.name
    }
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        let _ = (self.mode, ent, model);
        // UNPORTED: color number / name resolution (IGESSelect_SignColor.cxx)
        String::new()
    }
}
