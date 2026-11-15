//! Concrete `IFSelect_Sign*` used by WorkSession / IGESSelect.

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;

use super::signature::{Signature, SignatureBase};

/// `IFSelect_SignType` (`IFSelect_SignType.cxx`).
#[derive(Debug, Clone)]
pub struct SignType {
    base: SignatureBase,
    no_pk: bool,
}

impl SignType {
    pub fn new(no_pk: bool) -> Self {
        Self {
            base: SignatureBase::new(if no_pk { "Class Type" } else { "Dynamic Type" }),
            no_pk,
        }
    }
}

impl Signature for SignType {
    fn name(&self) -> &str {
        &self.base.name
    }

    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        if ent <= 0 {
            return String::new();
        }
        let tn = model.type_name(ent);
        if tn.is_empty() {
            return String::new();
        }
        if !self.no_pk {
            return tn.to_string();
        }
        // Strip package prefix before first '_' (`cxx:47-54`).
        if let Some(pos) = tn.find('_') {
            tn[pos + 1..].to_string()
        } else {
            tn.to_string()
        }
    }
}

/// `IFSelect_SignCategory` (`IFSelect_SignCategory.cxx`).
///
/// `Interface_Category` table is UNPORTED; Value returns empty until available.
#[derive(Debug, Clone)]
pub struct SignCategory {
    base: SignatureBase,
}

impl SignCategory {
    pub fn new() -> Self {
        // UNPORTED: Interface_Category::Init / NbCategories / Name cases
        Self {
            base: SignatureBase::new("Category"),
        }
    }
}

impl Default for SignCategory {
    fn default() -> Self {
        Self::new()
    }
}

impl Signature for SignCategory {
    fn name(&self) -> &str {
        &self.base.name
    }

    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        if ent <= 0 {
            return String::new();
        }
        let n = model.category_number(ent);
        if n <= 0 {
            // UNPORTED: Interface_Category::Name
            return String::new();
        }
        format!("Category_{n}")
    }
}

/// `IFSelect_SignValidity` (`IFSelect_SignValidity.cxx`).
#[derive(Debug, Clone)]
pub struct SignValidity {
    base: SignatureBase,
}

impl SignValidity {
    pub fn new() -> Self {
        let mut base = SignatureBase::new("Validity");
        for c in [
            "UNKNOWN",
            "UNLOADED",
            "Load-Error",
            "Data-Error",
            "Load-Warning",
            "Data-Warning",
            "OK",
        ] {
            base.add_case(c);
        }
        Self { base }
    }

    /// `CVal` (`cxx:40-83`).
    pub fn c_val(ent: EntityId, model: &dyn InterfaceModel) -> &'static str {
        if ent <= 0 {
            return "";
        }
        if model.is_unknown_entity(ent) {
            return "UNKNOWN";
        }
        if model.is_redefined_content(ent) {
            return "UNLOADED";
        }
        let mut cas = 0i32;
        if model.load_fail_count(ent) > 0 {
            return "Load-Error";
        } else if model.load_warn_count(ent) > 0 {
            cas = 1;
        }
        if model.data_fail_count(ent) > 0 {
            return "Data-Error";
        } else if cas == 1 {
            return "Load-Warning";
        } else if model.data_warn_count(ent) > 0 {
            return "Data-Warning";
        }
        "OK"
    }
}

impl Default for SignValidity {
    fn default() -> Self {
        Self::new()
    }
}

impl Signature for SignValidity {
    fn name(&self) -> &str {
        &self.base.name
    }

    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String {
        Self::c_val(ent, model).to_string()
    }
}
