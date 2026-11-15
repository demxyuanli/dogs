//! `IFSelect_Editor` (`IFSelect_Editor.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::if_select::enums::EditValue;
use crate::if_select::model::InterfaceModel;

use super::edit_form::EditForm;
use super::list_editor::ListEditor;
use super::typed_value::TypedValue;

/// `IFSelect_Editor` — value table + recognize/load/apply virtuals.
pub trait Editor: Send + Sync {
    fn label(&self) -> String;
    fn recognize(&self, form: &EditForm) -> bool;
    fn string_value(&self, form: &EditForm, num: i32) -> Option<String>;
    fn load(
        &self,
        form: &mut EditForm,
        ent: Option<&dyn std::any::Any>,
        model: Option<&dyn InterfaceModel>,
    ) -> bool;
    fn apply(
        &self,
        form: &EditForm,
        ent: Option<&dyn std::any::Any>,
        model: Option<&dyn InterfaceModel>,
    ) -> bool;
    fn editor_state(&self) -> &EditorState;
    fn editor_state_mut(&mut self) -> &mut EditorState;

    fn form(&self, readonly: bool, undoable: bool) -> EditForm {
        EditForm::complete(
            self.editor_state().nb_values(),
            readonly,
            undoable,
            &self.label(),
        )
    }

    fn list_editor(&self, num: i32) -> Option<ListEditor> {
        let st = self.editor_state();
        if !st.is_list(num) {
            return None;
        }
        let def = st.typed_value(num)?;
        Some(ListEditor::with_def(def, st.max_list(num)))
    }

    fn update(
        &self,
        _form: &mut EditForm,
        _num: i32,
        _newval: Option<&str>,
        _enforce: bool,
    ) -> bool {
        true
    }

    fn update_list(
        &self,
        _form: &mut EditForm,
        _num: i32,
        _newlist: &[Option<String>],
        _enforce: bool,
    ) -> bool {
        true
    }

    fn list_value(&self, _form: &EditForm, _num: i32) -> Option<Vec<Option<String>>> {
        None
    }
}

/// Shared Editor fields (`thenbval` / names / values / modes / lists).
#[derive(Clone)]
pub struct EditorState {
    nb_val: i32,
    max_sh: i32,
    max_co: i32,
    max_la: i32,
    names: HashMap<String, i32>,
    values: Vec<Option<Arc<TypedValue>>>,
    shorts: Vec<String>,
    modes: Vec<i32>,
    lists: Vec<i32>,
}

impl EditorState {
    pub fn new(nbval: i32) -> Self {
        let n = nbval.max(0) as usize;
        Self {
            nb_val: nbval,
            max_sh: 0,
            max_co: 0,
            max_la: 0,
            names: HashMap::new(),
            values: vec![None; n],
            shorts: vec![String::new(); n],
            modes: vec![0; n],
            lists: vec![-1; n],
        }
    }

    pub fn set_nb_values(&mut self, nbval: i32) {
        if nbval > self.values.len() as i32 {
            panic!("IFSelect_Editor:SetNbValues out of range");
        }
        self.nb_val = nbval;
    }

    pub fn set_value(
        &mut self,
        num: i32,
        typval: Arc<TypedValue>,
        shortname: &str,
        editmode: EditValue,
    ) {
        if num < 1 || num > self.nb_val {
            return;
        }
        let i = (num - 1) as usize;
        let lng = shortname.len() as i32;
        if lng > 0 {
            self.names.insert(shortname.to_string(), num);
        }
        if lng > self.max_sh {
            self.max_sh = lng;
        }
        let ln = typval.name().len() as i32;
        if ln > self.max_co {
            self.max_co = ln;
        }
        let ll = typval.label().len() as i32;
        if ll > self.max_la {
            self.max_la = ll;
        }
        self.names.insert(typval.name().to_string(), num);
        self.values[i] = Some(typval);
        self.shorts[i] = shortname.to_string();
        self.modes[i] = match editmode {
            EditValue::Optional => 0,
            EditValue::Editable => 1,
            EditValue::EditProtected => 2,
            EditValue::EditComputed => 3,
            EditValue::EditRead => 4,
            EditValue::EditDynamic => 5,
        };
    }

    pub fn set_list(&mut self, num: i32, max: i32) {
        if num < 1 || num > self.nb_val {
            return;
        }
        self.lists[(num - 1) as usize] = max;
    }

    pub fn nb_values(&self) -> i32 {
        self.nb_val
    }

    pub fn typed_value(&self, num: i32) -> Option<Arc<TypedValue>> {
        self.values.get((num - 1) as usize).and_then(|v| v.clone())
    }

    pub fn is_list(&self, num: i32) -> bool {
        self.lists
            .get((num - 1) as usize)
            .map(|v| *v >= 0)
            .unwrap_or(false)
    }

    pub fn max_list(&self, num: i32) -> i32 {
        self.lists.get((num - 1) as usize).copied().unwrap_or(-1)
    }

    pub fn name(&self, num: i32, isshort: bool) -> &str {
        if num < 1 || num > self.nb_val {
            return "";
        }
        let i = (num - 1) as usize;
        if isshort {
            &self.shorts[i]
        } else {
            self.values[i]
                .as_ref()
                .map(|v| v.name())
                .unwrap_or("")
        }
    }

    pub fn edit_mode(&self, num: i32) -> EditValue {
        if num < 1 || num > self.nb_val {
            return EditValue::EditDynamic;
        }
        match self.modes[(num - 1) as usize] {
            0 => EditValue::Optional,
            1 => EditValue::Editable,
            2 => EditValue::EditProtected,
            3 => EditValue::EditComputed,
            4 => EditValue::EditRead,
            _ => EditValue::EditDynamic,
        }
    }

    pub fn name_number(&self, name: &str) -> i32 {
        self.names.get(name).copied().unwrap_or(0)
    }

    pub fn max_name_length(&self, what: i32) -> i32 {
        match what {
            -1 => self.max_sh,
            0 => self.max_co,
            1 => self.max_la,
            _ => 0,
        }
    }
}
