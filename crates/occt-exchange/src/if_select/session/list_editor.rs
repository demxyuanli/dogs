//! `IFSelect_ListEditor` (`IFSelect_ListEditor.cxx`).

use std::sync::Arc;

use crate::if_select::model::InterfaceModel;

use super::typed_value::TypedValue;

/// `IFSelect_ListEditor`.
#[derive(Clone)]
pub struct ListEditor {
    max: i32,
    def: Option<Arc<TypedValue>>,
    touched: i32,
    orig: Vec<Option<String>>,
    edit: Vec<Option<String>>,
    /// 0 unchanged, 1 modified, 2 added (`thestat`).
    stat: Vec<i32>,
    model: Option<Arc<dyn InterfaceModel>>,
}

impl Default for ListEditor {
    fn default() -> Self {
        Self::new()
    }
}

impl ListEditor {
    /// `IFSelect_ListEditor()` (`cxx:22-26`).
    pub fn new() -> Self {
        Self {
            max: 0,
            def: None,
            touched: 0,
            orig: Vec::new(),
            edit: Vec::new(),
            stat: Vec::new(),
            model: None,
        }
    }

    /// `IFSelect_ListEditor(def, max)` (`cxx:28-34`).
    pub fn with_def(def: Arc<TypedValue>, max: i32) -> Self {
        Self {
            max,
            def: Some(def),
            touched: 0,
            orig: Vec::new(),
            edit: Vec::new(),
            stat: Vec::new(),
            model: None,
        }
    }

    pub fn load_model(&mut self, model: Arc<dyn InterfaceModel>) {
        self.model = Some(model);
    }

    pub fn load_values(&mut self, vals: Vec<Option<String>>) {
        self.orig = vals;
        self.clear_edit();
    }

    pub fn set_touched(&mut self) {
        self.touched = 1;
    }

    /// `ClearEdit` (`cxx:53-68`).
    pub fn clear_edit(&mut self) {
        self.edit.clear();
        self.stat.clear();
        for v in &self.orig {
            self.edit.push(v.clone());
            self.stat.push(0);
        }
        self.touched = 0;
    }

    fn check_value(&self, val: Option<&str>) -> bool {
        let Some(def) = &self.def else {
            return true;
        };
        if val.is_none() || self.model.is_none() {
            return true;
        }
        def.satisfies(val)
        // UNPORTED: ParamIdent NextNumberForLabel check (`cxx:86-91`)
    }

    /// `LoadEdited` (`cxx:98-134`).
    pub fn load_edited(&mut self, list: Vec<Option<String>>) -> bool {
        let nb = list.len() as i32;
        if self.max > 0 && nb > self.max {
            return false;
        }
        if self.def.is_some() {
            for v in &list {
                if !self.check_value(v.as_deref()) {
                    return false;
                }
            }
        }
        self.edit = list;
        self.stat = vec![1; self.edit.len()];
        self.touched = 1;
        true
    }

    /// `SetValue` (`cxx:136-158`).
    pub fn set_value(&mut self, num: i32, val: Option<String>) -> bool {
        if num < 1 || num as usize > self.edit.len() {
            return false;
        }
        if !self.check_value(val.as_deref()) {
            return false;
        }
        self.edit[(num - 1) as usize] = val;
        self.stat[(num - 1) as usize] = 1;
        self.touched = 1;
        true
    }

    /// `AddValue` (`cxx:160-187`).
    pub fn add_value(&mut self, val: Option<String>, atnum: i32) -> bool {
        if self.max > 0 && self.edit.len() as i32 >= self.max {
            return false;
        }
        if !self.check_value(val.as_deref()) {
            return false;
        }
        if atnum > 0 {
            let i = (atnum - 1) as usize;
            if i > self.edit.len() {
                return false;
            }
            self.edit.insert(i, val);
            self.stat.insert(i, 2);
        } else {
            self.edit.push(val);
            self.stat.push(2);
        }
        self.touched = 2;
        true
    }

    /// `Remove` (`cxx:189-213`).
    pub fn remove(&mut self, num: i32, howmany: i32) -> bool {
        let nb = self.edit.len() as i32;
        if num < 0 {
            return false;
        }
        if num == 0 {
            return self.remove(nb - howmany, howmany);
        }
        if num + howmany - 1 > nb {
            return false;
        }
        let start = (num - 1) as usize;
        let end = start + howmany as usize;
        self.edit.drain(start..end);
        self.stat.drain(start..end);
        self.touched = 3;
        true
    }

    pub fn original_values(&self) -> &[Option<String>] {
        &self.orig
    }

    pub fn edited_values(&self) -> &[Option<String>] {
        &self.edit
    }

    pub fn nb_values(&self, edited: bool) -> i32 {
        if edited {
            self.edit.len() as i32
        } else {
            self.orig.len() as i32
        }
    }

    pub fn value(&self, num: i32, edited: bool) -> Option<&String> {
        let list = if edited { &self.edit } else { &self.orig };
        if num < 1 || num as usize > list.len() {
            return None;
        }
        list[(num - 1) as usize].as_ref()
    }

    pub fn is_changed(&self, num: i32) -> bool {
        self.stat
            .get((num as usize).wrapping_sub(1))
            .map(|s| *s != 0)
            .unwrap_or(false)
    }

    pub fn is_modified(&self, num: i32) -> bool {
        self.stat
            .get((num as usize).wrapping_sub(1))
            .map(|s| *s == 1)
            .unwrap_or(false)
    }

    pub fn is_added(&self, num: i32) -> bool {
        self.stat
            .get((num as usize).wrapping_sub(1))
            .map(|s| *s == 2)
            .unwrap_or(false)
    }

    pub fn is_touched(&self) -> bool {
        self.touched != 0
    }
}
