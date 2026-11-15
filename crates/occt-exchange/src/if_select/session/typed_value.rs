//! Minimal Interface_TypedValue face for Editor / ListEditor / ParamEditor.

use std::sync::Arc;

/// Interface_TypedValue — named editable string value.
#[derive(Debug, Clone)]
pub struct TypedValue {
    name: String,
    label: String,
    value: Option<String>,
}

impl TypedValue {
    pub fn new(name: impl Into<String>) -> Self {
        let name = name.into();
        Self { label: name.clone(), name, value: None }
    }
    pub fn name(&self) -> &str { &self.name }
    pub fn label(&self) -> &str { &self.label }
    pub fn set_label(&mut self, label: impl Into<String>) { self.label = label.into(); }
    pub fn set_c_string_value(&mut self, val: impl Into<String>) { self.value = Some(val.into()); }
    pub fn h_string_value(&self) -> Option<String> { self.value.clone() }
    pub fn set_h_string_value(&mut self, val: Option<String>) { self.value = val; }
    pub fn satisfies(&self, _val: Option<&str>) -> bool { true }
}

pub type TypedValueRef = Arc<TypedValue>;
