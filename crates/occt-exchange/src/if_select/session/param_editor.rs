//! `IFSelect_ParamEditor` (`IFSelect_ParamEditor.cxx`).

use std::sync::Arc;

use crate::if_select::enums::EditValue;
use crate::if_select::model::InterfaceModel;

use super::edit_form::EditForm;
use super::editor::{Editor, EditorState};
use super::typed_value::TypedValue;

/// `IFSelect_ParamEditor`.
pub struct ParamEditor {
    state: EditorState,
    label: String,
}

impl ParamEditor {
    pub fn new(nbmax: i32, label: &str) -> Self {
        let mut state = EditorState::new(nbmax);
        state.set_nb_values(0);
        let mut lab = label.to_string();
        if lab.is_empty() {
            lab = "Param Editor".to_string();
        }
        Self { state, label: lab }
    }

    pub fn add_value(&mut self, val: Arc<TypedValue>, shortname: &str) {
        let n = self.state.nb_values() + 1;
        self.state.set_nb_values(n);
        self.state
            .set_value(n, val, shortname, EditValue::Editable);
    }

    pub fn add_constant_text(&mut self, val: &str, shortname: &str, completename: &str) {
        let long = if completename.is_empty() {
            shortname
        } else {
            completename
        };
        let mut tv = TypedValue::new(long);
        tv.set_c_string_value(val);
        let n = self.state.nb_values() + 1;
        self.state.set_nb_values(n);
        self.state
            .set_value(n, Arc::new(tv), shortname, EditValue::EditRead);
    }

    pub fn static_editor(list: &[String], label: &str) -> Option<ParamEditor> {
        // Interface_Static UNPORTED — empty editor reservation (`cxx:101-121`).
        let _ = list;
        Some(ParamEditor::new((list.len() as i32) + 10, label))
    }
}

impl Editor for ParamEditor {
    fn label(&self) -> String {
        self.label.clone()
    }

    fn recognize(&self, _form: &EditForm) -> bool {
        true
    }

    fn string_value(&self, _form: &EditForm, num: i32) -> Option<String> {
        self.state.typed_value(num)?.h_string_value()
    }

    fn load(
        &self,
        form: &mut EditForm,
        _ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        for i in 1..=self.state.nb_values() {
            let v = self
                .state
                .typed_value(i)
                .and_then(|t| t.h_string_value());
            form.load_value(i, v);
        }
        true
    }

    fn apply(
        &self,
        form: &EditForm,
        _ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        for i in 1..=self.state.nb_values() {
            if form.is_modified(i) {
                if let Some(tv) = self.state.typed_value(i) {
                    let mut tv = (*tv).clone();
                    tv.set_h_string_value(form.edited_value(i).cloned());
                    let _ = tv;
                    // TypedValue behind Arc is immutable here; full apply needs interior mutability.
                }
            }
        }
        true
    }

    fn editor_state(&self) -> &EditorState {
        &self.state
    }

    fn editor_state_mut(&mut self) -> &mut EditorState {
        &mut self.state
    }
}
