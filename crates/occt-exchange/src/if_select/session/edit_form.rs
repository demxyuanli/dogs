//! `IFSelect_EditForm` (`IFSelect_EditForm.cxx`).

use std::sync::Arc;

use crate::if_select::enums::EditValue;
use crate::if_select::model::InterfaceModel;

use super::editor::Editor;
use super::list_editor::ListEditor;

/// `IFSelect_EditForm`.
pub struct EditForm {
    complete: bool,
    loaded: bool,
    keep_status: bool,
    label: String,
    nums: Vec<i32>,
    origs: Vec<Option<String>>,
    modifs: Vec<Option<String>>,
    /// 0 untouched, 1 modified, 2 touched
    status: Vec<i32>,
    nb_editor: i32,
    touched: i32,
    model: Option<Arc<dyn InterfaceModel>>,
    readonly: bool,
    undoable: bool,
}

impl EditForm {
    pub fn complete(nb: i32, readonly: bool, undoable: bool, label: &str) -> Self {
        let n = nb.max(0) as usize;
        Self {
            complete: true,
            loaded: false,
            keep_status: false,
            label: label.to_string(),
            nums: (1..=nb).collect(),
            origs: vec![None; n],
            modifs: vec![None; n],
            status: vec![0; n],
            nb_editor: nb,
            touched: 0,
            model: None,
            readonly,
            undoable,
        }
    }

    pub fn extracted(nums: Vec<i32>, readonly: bool, undoable: bool, label: &str) -> Self {
        let n = nums.len();
        Self {
            complete: false,
            loaded: false,
            keep_status: false,
            label: label.to_string(),
            nums,
            origs: vec![None; n],
            modifs: vec![None; n],
            status: vec![0; n],
            nb_editor: 0,
            touched: 0,
            model: None,
            readonly,
            undoable,
        }
    }

    pub fn edit_keep_status(&mut self) -> &mut bool {
        &mut self.keep_status
    }
    pub fn label(&self) -> &str {
        &self.label
    }
    pub fn is_loaded(&self) -> bool {
        self.loaded
    }
    pub fn clear_data(&mut self) {
        self.model = None;
        self.loaded = false;
    }
    pub fn set_model(&mut self, model: Arc<dyn InterfaceModel>) {
        self.model = Some(model);
    }
    pub fn is_complete(&self) -> bool {
        self.complete
    }
    pub fn nb_values(&self, editable: bool) -> i32 {
        if editable {
            self.nums.len() as i32
        } else {
            self.nb_editor
        }
    }
    pub fn number_from_rank(&self, rank: i32) -> i32 {
        self.nums
            .get((rank as usize).wrapping_sub(1))
            .copied()
            .unwrap_or(0)
    }
    pub fn rank_from_number(&self, number: i32) -> i32 {
        self.nums
            .iter()
            .position(|&n| n == number)
            .map(|i| (i + 1) as i32)
            .unwrap_or(0)
    }

    pub fn load_value(&mut self, num: i32, val: Option<String>) {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        if rank < 1 {
            return;
        }
        let i = (rank - 1) as usize;
        if i < self.origs.len() {
            self.origs[i] = val;
            self.modifs[i] = None;
            self.status[i] = 0;
            self.loaded = true;
        }
    }

    pub fn load_list(&mut self, num: i32, _list: Vec<Option<String>>) {
        // Lists stored as joined orig placeholder; full list store UNPORTED detail.
        self.load_value(num, Some(String::new()));
    }

    pub fn original_value(&self, num: i32) -> Option<&String> {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        self.origs
            .get((rank as usize).wrapping_sub(1))
            .and_then(|v| v.as_ref())
    }

    pub fn edited_value(&self, num: i32) -> Option<&String> {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        let i = (rank as usize).wrapping_sub(1);
        if self.status.get(i).copied().unwrap_or(0) != 0 {
            self.modifs.get(i).and_then(|v| v.as_ref())
        } else {
            self.original_value(num)
        }
    }

    pub fn is_modified(&self, num: i32) -> bool {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        self.status
            .get((rank as usize).wrapping_sub(1))
            .map(|s| *s == 1)
            .unwrap_or(false)
    }

    pub fn is_touched(&self, num: i32) -> bool {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        self.status
            .get((rank as usize).wrapping_sub(1))
            .map(|s| *s == 2)
            .unwrap_or(false)
    }

    pub fn modify(&mut self, num: i32, newval: Option<String>, _enforce: bool) -> bool {
        if self.readonly {
            return false;
        }
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        if rank < 1 {
            return false;
        }
        let i = (rank - 1) as usize;
        self.modifs[i] = newval;
        self.status[i] = 1;
        self.touched = 0;
        true
    }

    pub fn touch(&mut self, num: i32, newval: Option<String>) -> bool {
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        if rank < 1 {
            return false;
        }
        let i = (rank - 1) as usize;
        self.modifs[i] = newval;
        self.status[i] = 2;
        self.touched += 1;
        true
    }

    pub fn nb_touched(&self) -> i32 {
        self.touched
    }

    pub fn clear_edit(&mut self, num: i32) {
        if num <= 0 {
            for s in &mut self.status {
                *s = 0;
            }
            for m in &mut self.modifs {
                *m = None;
            }
            self.touched = 0;
            return;
        }
        let rank = if self.complete {
            num
        } else {
            self.rank_from_number(num)
        };
        if rank >= 1 {
            let i = (rank - 1) as usize;
            if i < self.status.len() {
                self.status[i] = 0;
                self.modifs[i] = None;
            }
        }
    }

    pub fn apply_keep(&mut self) -> bool {
        if !self.keep_status {
            self.clear_edit(0);
        }
        true
    }

    pub fn list_editor_for(&self, editor: &dyn Editor, num: i32) -> Option<ListEditor> {
        editor.list_editor(num)
    }

    pub fn undoable(&self) -> bool {
        self.undoable
    }

    pub fn edit_mode_ok(mode: EditValue, enforce: bool) -> bool {
        match mode {
            EditValue::EditRead | EditValue::EditDynamic => false,
            EditValue::EditProtected | EditValue::EditComputed => enforce,
            _ => true,
        }
    }
}
