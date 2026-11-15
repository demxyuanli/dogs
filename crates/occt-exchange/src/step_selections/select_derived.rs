//! `STEPSelections_SelectDerived` (`STEPSelections_SelectDerived.cxx`).
//!
//! `Matches` uses ReadWriteModule CaseStep / NewVoid DynamicType when a
//! module is registered; otherwise falls back to InterfaceModel type_name
//! containment / equality.

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::SelectExtractState;
use crate::if_select::selection::SelectionIterator;
use crate::if_select::selection::Selection;

use super::type_of;

/// Optional STEP ReadWriteModule CaseStep / ComplexType surface.
pub trait StepReadWriteModule: Send + Sync {
    fn case_step(&self, type_name: &str) -> i32;
    fn is_complex(&self, cn: i32) -> bool {
        let _ = cn;
        false
    }
    fn complex_type(&self, cn: i32) -> Vec<String> {
        let _ = cn;
        Vec::new()
    }
    /// `NewVoid` DynamicType name for class number (`cxx:46-49`).
    fn dynamic_type_name(&self, cn: i32) -> Option<String>;
}

/// Select entities whose STEP type is derived from / matches `text`.
pub struct SelectDerived {
    extract: SelectExtractState,
    /// Requested type text (`Matches` argument).
    pub type_text: String,
    pub exact: bool,
    module: Option<Arc<dyn StepReadWriteModule>>,
}

impl Default for SelectDerived {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectDerived {
    pub fn new() -> Self {
        Self {
            extract: SelectExtractState::default(),
            type_text: String::new(),
            exact: false,
            module: None,
        }
    }

    pub fn set_type_text(&mut self, text: &str) {
        self.type_text = text.to_ascii_uppercase();
    }

    pub fn set_exact(&mut self, exact: bool) {
        self.exact = exact;
    }

    pub fn set_module(&mut self, module: Option<Arc<dyn StepReadWriteModule>>) {
        self.module = module;
    }

    /// `GetStepType` (`cxx:33-51`).
    fn get_step_type(&self, type_name: &str) -> Option<String> {
        let module = self.module.as_ref()?;
        let num = module.case_step(type_name);
        if num == 0 {
            return None;
        }
        module.dynamic_type_name(num)
    }

    /// Whether `ent_type` is a subtype of `checker` (name containment stand-in
    /// for `Standard_Type::SubType`).
    fn is_subtype(ent_type: &str, checker: &str) -> bool {
        let e = ent_type.to_ascii_uppercase();
        let c = checker.to_ascii_uppercase();
        e == c || e.contains(&c) || c.contains(&e)
    }

    /// `Matches` (`cxx:53-96`).
    pub fn matches(&self, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        if self.type_text.is_empty() || ent <= 0 {
            return false;
        }
        let ty = type_of(model, ent);

        // DynamicType path when a ReadWriteModule is wired (`cxx:58-95`).
        if let Some(module) = &self.module {
            let cn = module.case_step(&ty);
            if cn == 0 {
                return false;
            }
            let Some(checker) = self.get_step_type(&self.type_text) else {
                return false;
            };
            if !module.is_complex(cn) {
                return Self::is_subtype(&ty, &checker);
            }
            for member in module.complex_type(cn) {
                if let Some(atype) = self.get_step_type(&member) {
                    if Self::is_subtype(&atype, &checker) {
                        return true;
                    }
                }
            }
            return false;
        }

        // Fallback without module: type_name equality / containment.
        if self.exact {
            ty == self.type_text
        } else {
            ty.contains(&self.type_text)
        }
    }
}

impl Selection for SelectDerived {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let text = self.type_text.clone();
        let exact = self.exact;
        let module = self.module.clone();
        self.extract.root_result_with(g, move |_rank, ent, gv| {
            if text.is_empty() {
                return false;
            }
            let model = gv.model().as_ref();
            let mut sel = SelectDerived {
                extract: SelectExtractState::default(),
                type_text: text.clone(),
                exact,
                module: module.clone(),
            };
            sel.matches(ent, model)
        })
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        if self.type_text.is_empty() {
            "STEP derived type".into()
        } else {
            format!("STEP type {}", self.type_text)
        }
    }
}
