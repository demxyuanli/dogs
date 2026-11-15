//! `STEPEdit_EditContext` (`STEPEdit_EditContext.cxx`).

use std::sync::Arc;

use crate::if_select::enums::EditValue;
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::{EditForm, Editor, EditorState, TypedValue};
use crate::step::construct::ContextTool;

/// `STEPEdit_EditContext` — 5-field Application Protocol Definition editor.
pub struct EditContext {
    state: EditorState,
}

impl Default for EditContext {
    fn default() -> Self {
        Self::new()
    }
}

impl EditContext {
    /// `STEPEdit_EditContext()` (`cxx:27-51`).
    pub fn new() -> Self {
        let mut state = EditorState::new(5);
        state.set_value(
            1,
            Arc::new(TypedValue::new("Application Context")),
            "AC",
            EditValue::EditRead,
        );
        state.set_value(
            2,
            Arc::new(TypedValue::new("AppliContext_Status")),
            "AC_Status",
            EditValue::Editable,
        );
        state.set_value(
            3,
            Arc::new(TypedValue::new("AppliContext_Schema")),
            "AC_Schema",
            EditValue::Editable,
        );
        state.set_value(
            4,
            Arc::new(TypedValue::new("AppliContext_Year")),
            "AC_Year",
            EditValue::Editable,
        );
        state.set_value(
            5,
            Arc::new(TypedValue::new("AppliContext_Name")),
            "AC_Name",
            EditValue::Editable,
        );
        Self { state }
    }
}

impl Editor for EditContext {
    fn label(&self) -> String {
        "STEP : Product Definition Context".into()
    }

    fn recognize(&self, _form: &EditForm) -> bool {
        true
    }

    fn string_value(&self, _form: &EditForm, num: i32) -> Option<String> {
        match num {
            2 => Some("DIS".into()),
            3 => Some("automotive_design".into()),
            4 => Some("1998".into()),
            5 => Some("EUCLID".into()),
            7 => Some("Undefined Category".into()),
            8 => Some("Undefined Description".into()),
            _ => None,
        }
    }

    fn load(
        &self,
        form: &mut EditForm,
        _ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        // Without a live StepModel, load defaults from a fresh ContextTool APD.
        let mut ctx = ContextTool::new();
        ctx.add_apd(true);
        form.load_value(
            1,
            ctx.get_apd()
                .entity_id
                .map(|id| format!("#{id}")),
        );
        form.load_value(2, Some(ctx.get_ac_status().to_string()));
        form.load_value(3, Some(ctx.get_ac_schema_name().to_string()));
        form.load_value(4, Some(ctx.get_ac_year().to_string()));
        form.load_value(5, Some(ctx.get_ac_name().to_string()));
        true
    }

    fn apply(
        &self,
        form: &EditForm,
        _ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        let mut ctx = ContextTool::new();
        ctx.add_apd(false);
        if form.is_modified(2) {
            if let Some(v) = form.edited_value(2) {
                ctx.set_ac_status(v);
            }
        }
        if form.is_modified(3) {
            if let Some(v) = form.edited_value(3) {
                ctx.set_ac_schema_name(v);
            }
        }
        if form.is_modified(4) {
            if let Some(v) = form.edited_value(4) {
                if let Ok(y) = v.parse::<i32>() {
                    ctx.set_ac_year(y);
                }
            }
        }
        if form.is_modified(5) {
            if let Some(v) = form.edited_value(5) {
                ctx.set_ac_name(v);
            }
        }
        let _ = ctx;
        true
    }

    fn editor_state(&self) -> &EditorState {
        &self.state
    }

    fn editor_state_mut(&mut self) -> &mut EditorState {
        &mut self.state
    }
}
