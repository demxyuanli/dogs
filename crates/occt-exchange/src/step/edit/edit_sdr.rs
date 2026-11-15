//! `STEPEdit_EditSDR` (`STEPEdit_EditSDR.cxx`).

use std::sync::Arc;

use crate::if_select::enums::EditValue;
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::{EditForm, Editor, EditorState, TypedValue};
use crate::step::construct::Part;

use crate::step::control::StepGeomItem;

/// `STEPEdit_EditSDR` — 11-field product data editor on SDR.
pub struct EditSdr {
    state: EditorState,
}

impl Default for EditSdr {
    fn default() -> Self {
        Self::new()
    }
}

impl EditSdr {
    /// `STEPEdit_EditSDR()` (`cxx:27-61`).
    pub fn new() -> Self {
        let mut state = EditorState::new(11);
        state.set_value(
            1,
            Arc::new(TypedValue::new("PDC_Name")),
            "PDC_Name",
            EditValue::Editable,
        );
        state.set_value(
            2,
            Arc::new(TypedValue::new("PDC_LifeCycleStage")),
            "PDC_Stage",
            EditValue::Editable,
        );
        state.set_value(
            3,
            Arc::new(TypedValue::new("PDC_Description")),
            "PDC_Descr",
            EditValue::Editable,
        );
        state.set_value(
            4,
            Arc::new(TypedValue::new("P_Version_Id")),
            "PV_Id",
            EditValue::Editable,
        );
        state.set_value(
            5,
            Arc::new(TypedValue::new("P_Version_Description")),
            "PV_Descr",
            EditValue::Editable,
        );
        state.set_value(
            6,
            Arc::new(TypedValue::new("Product_Id")),
            "P_Id",
            EditValue::Editable,
        );
        state.set_value(
            7,
            Arc::new(TypedValue::new("Product_Name")),
            "P_Name",
            EditValue::Editable,
        );
        state.set_value(
            8,
            Arc::new(TypedValue::new("Product_Description")),
            "P_Descr",
            EditValue::Editable,
        );
        state.set_value(
            9,
            Arc::new(TypedValue::new("P_Context_Name")),
            "PC_Name",
            EditValue::Editable,
        );
        state.set_value(
            10,
            Arc::new(TypedValue::new("P_Context_Discipline")),
            "PC_Disc",
            EditValue::Editable,
        );
        state.set_value(
            11,
            Arc::new(TypedValue::new("Application")),
            "Appli",
            EditValue::Editable,
        );
        Self { state }
    }
}

impl Editor for EditSdr {
    fn label(&self) -> String {
        "STEP : Product Data (SDR)".into()
    }

    fn recognize(&self, _form: &EditForm) -> bool {
        true
    }

    fn string_value(&self, _form: &EditForm, num: i32) -> Option<String> {
        match num {
            1 => Some("as proposed".into()),
            2 => Some("First_Design".into()),
            3 | 5 | 8 => Some("void".into()),
            4 => Some("ID".into()),
            9 => Some("Mechanical".into()),
            10 => Some("Assembly".into()),
            11 => Some("EUCLID".into()),
            _ => None,
        }
    }

    fn load(
        &self,
        form: &mut EditForm,
        ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        let Some(ent) = ent else {
            return false;
        };
        let mut part = Part::new();
        if let Some(item) = ent.downcast_ref::<StepGeomItem>() {
            if let Some(id) = item.entity_id {
                part.read_sdr(id as usize);
            } else {
                return false;
            }
        } else if let Some(id) = ent.downcast_ref::<usize>() {
            part.read_sdr(*id);
        } else if let Some(id) = ent.downcast_ref::<i32>() {
            part.read_sdr(*id as usize);
        } else {
            return false;
        }

        form.load_value(1, Some(part.pdc_name().to_string()));
        form.load_value(2, Some(part.pdc_stage().to_string()));
        form.load_value(3, Some(part.product_description().to_string()));
        form.load_value(4, Some(part.pdf_id().to_string()));
        form.load_value(5, Some(part.pdf_description().to_string()));
        form.load_value(6, Some(part.product_id().to_string()));
        form.load_value(7, Some(part.product_name().to_string()));
        form.load_value(8, Some(part.product_description().to_string()));
        form.load_value(9, Some(part.pc_name().to_string()));
        form.load_value(10, Some(part.pc_discipline_type().to_string()));
        form.load_value(11, Some(part.ac_application().to_string()));
        true
    }

    fn apply(
        &self,
        form: &EditForm,
        ent: Option<&dyn std::any::Any>,
        _model: Option<&dyn InterfaceModel>,
    ) -> bool {
        let Some(ent) = ent else {
            return false;
        };
        let mut part = Part::new();
        if let Some(item) = ent.downcast_ref::<StepGeomItem>() {
            if let Some(id) = item.entity_id {
                part.read_sdr(id as usize);
            } else {
                return false;
            }
        } else if let Some(id) = ent.downcast_ref::<usize>() {
            part.read_sdr(*id);
        } else {
            return false;
        }

        if form.is_modified(1) {
            if let Some(v) = form.edited_value(1) {
                part.set_pdc_name(v);
            }
        }
        if form.is_modified(2) {
            if let Some(v) = form.edited_value(2) {
                part.set_pdc_stage(v);
            }
        }
        if form.is_modified(3) {
            if let Some(v) = form.edited_value(3) {
                part.set_product_description(v);
            }
        }
        if form.is_modified(4) {
            if let Some(v) = form.edited_value(4) {
                part.set_pdf_id(v);
            }
        }
        if form.is_modified(5) {
            if let Some(v) = form.edited_value(5) {
                part.set_pdf_description(v);
            }
        }
        if form.is_modified(6) {
            if let Some(v) = form.edited_value(6) {
                part.set_product_id(v);
            }
        }
        if form.is_modified(7) {
            if let Some(v) = form.edited_value(7) {
                part.set_product_name(v);
            }
        }
        if form.is_modified(8) {
            if let Some(v) = form.edited_value(8) {
                part.set_product_description(v);
            }
        }
        if form.is_modified(9) {
            if let Some(v) = form.edited_value(9) {
                part.set_pc_name(v);
            }
        }
        if form.is_modified(10) {
            if let Some(v) = form.edited_value(10) {
                part.set_pc_discipline_type(v);
            }
        }
        if form.is_modified(11) {
            if let Some(v) = form.edited_value(11) {
                part.set_ac_application(v);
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
