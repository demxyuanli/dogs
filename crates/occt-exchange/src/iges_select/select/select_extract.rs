//! IGESSelect SelectExtract subclasses.

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::{
    SelectExtract, SelectExtractState, Selection, SelectionIterator,
};
use crate::if_select::session::IntParam;

use crate::iges_select::iges_entity_info::as_iges_info;

/// `IGESSelect_SelectVisibleStatus` (`cxx`).
pub struct SelectVisibleStatus {
    state: SelectExtractState,
}

impl Default for SelectVisibleStatus {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectVisibleStatus {
    pub fn new() -> Self {
        Self {
            state: SelectExtractState::default(),
        }
    }
}

impl Selection for SelectVisibleStatus {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |rank, ent, gv| self.sort_in_graph(rank, ent, gv))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.extract_label())
    }
}

impl SelectExtract for SelectVisibleStatus {
    fn extract_state(&self) -> &SelectExtractState {
        &self.state
    }
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        if let Some(info) = as_iges_info(model) {
            return info.blank_status(ent) == Some(0);
        }
        // Fallback: treat blank via type_name unavailable → false
        let _ = ent;
        false
    }
    fn extract_label(&self) -> String {
        "IGES Entity, Status Visible".to_string()
    }
}

/// `IGESSelect_SelectSubordinate`.
pub struct SelectSubordinate {
    state: SelectExtractState,
    status: i32,
}

impl SelectSubordinate {
    pub fn new(status: i32) -> Self {
        Self {
            state: SelectExtractState::default(),
            status,
        }
    }
    pub fn status(&self) -> i32 {
        self.status
    }
}

impl Selection for SelectSubordinate {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |rank, ent, gv| self.sort_in_graph(rank, ent, gv))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.extract_label())
    }
}

impl SelectExtract for SelectSubordinate {
    fn extract_state(&self) -> &SelectExtractState {
        &self.state
    }
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        let Some(info) = as_iges_info(model) else {
            return false;
        };
        let sub = info.subordinate_status(ent).unwrap_or(0);
        if sub == self.status {
            return true;
        }
        if self.status == 4 && (sub == 1 || sub == 3) {
            return true;
        }
        if self.status == 5 && (sub == 2 || sub == 3) {
            return true;
        }
        if self.status == 6 && sub != 0 {
            return true;
        }
        false
    }
    fn extract_label(&self) -> String {
        let mut lab = String::from("IGESEntity, Subordinate ");
        lab.push_str(match self.status {
            0 => "Independant (0)",
            1 => "Physically only Dependant (1)",
            2 => "Logically only Dependant (2) ",
            3 => "Both Phys. and Log. Dependant (3)",
            4 => "Physically Dependant (1 or 3)",
            5 => "Logically Dependant (2 or 3)",
            6 => "Dependant in any way (1 or 2 or 3)",
            _ => "",
        });
        lab
    }
}

/// `IGESSelect_SelectName`.
pub struct SelectName {
    state: SelectExtractState,
    name: Option<String>,
}

impl Default for SelectName {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectName {
    pub fn new() -> Self {
        Self {
            state: SelectExtractState::default(),
            name: None,
        }
    }
    pub fn set_name(&mut self, name: Option<String>) {
        self.name = name;
    }
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }
}

impl Selection for SelectName {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |rank, ent, gv| self.sort_in_graph(rank, ent, gv))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.extract_label())
    }
}

impl SelectExtract for SelectName {
    fn extract_state(&self) -> &SelectExtractState {
        &self.state
    }
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        let Some(info) = as_iges_info(model) else {
            return false;
        };
        if !info.has_name(ent) {
            return false;
        }
        let Some(ref want) = self.name else {
            return false;
        };
        let Some(name) = info.name_value(ent) else {
            return false;
        };
        // Prefix match with trailing-space pad (`cxx:58-81`).
        let nb0 = want.len();
        let nb1 = name.len();
        let nbf = nb1.min(nb0);
        let nbt = nb1.max(nb0);
        let wb = want.as_bytes();
        let nb = name.as_bytes();
        for i in 0..nbf {
            if nb[i] != wb[i] {
                return false;
            }
        }
        let longer = if nb0 > nb1 { wb } else { nb };
        for i in nbf..nbt {
            if longer.get(i).copied().unwrap_or(b' ') != b' ' {
                return false;
            }
        }
        true
    }
    fn extract_label(&self) -> String {
        match &self.name {
            Some(n) => format!("IGES Entity, Name : {n}"),
            None => "IGES Entity, Name : (undefined)".to_string(),
        }
    }
}

/// `IGESSelect_SelectLevelNumber`.
pub struct SelectLevelNumber {
    state: SelectExtractState,
    levnum: Option<IntParam>,
}

impl Default for SelectLevelNumber {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectLevelNumber {
    pub fn new() -> Self {
        Self {
            state: SelectExtractState::default(),
            levnum: None,
        }
    }
    pub fn set_level_number(&mut self, lev: Option<IntParam>) {
        self.levnum = lev;
    }
    pub fn level_number(&self) -> Option<&IntParam> {
        self.levnum.as_ref()
    }
}

impl Selection for SelectLevelNumber {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |rank, ent, gv| self.sort_in_graph(rank, ent, gv))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.extract_label())
    }
}

impl SelectExtract for SelectLevelNumber {
    fn extract_state(&self) -> &SelectExtractState {
        &self.state
    }
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        let Some(info) = as_iges_info(model) else {
            return false;
        };
        let numlev = self.levnum.as_ref().map(|p| p.value()).unwrap_or(0);
        // Level list property UNPORTED — compare single Level field (`cxx:53-73`).
        info.level_number(ent) == Some(numlev)
    }
    fn extract_label(&self) -> String {
        let numlev = self.levnum.as_ref().map(|p| p.value()).unwrap_or(0);
        if numlev == 0 {
            "IGES Entity attached to no Level".to_string()
        } else {
            format!("IGES Entity, Level Number admitting {numlev}")
        }
    }
}
