//! IGES directory fields for Select*/Sign* (InterfaceModel as_any bridge).

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;

/// Extra IGES directory queries used by IGESSelect.
pub trait IgesEntityInfo: InterfaceModel {
    fn iges_type_number(&self, id: EntityId) -> Option<i32>;
    fn iges_form_number(&self, id: EntityId) -> Option<i32>;
    fn blank_status(&self, id: EntityId) -> Option<i32>;
    fn subordinate_status(&self, id: EntityId) -> Option<i32> {
        let _ = id;
        Some(0)
    }
    fn level_number(&self, id: EntityId) -> Option<i32> {
        let _ = id;
        Some(0)
    }
    fn has_name(&self, id: EntityId) -> bool {
        let _ = id;
        false
    }
    fn name_value(&self, id: EntityId) -> Option<String> {
        let _ = id;
        None
    }
    fn has_bounding_curve(&self, id: EntityId) -> bool {
        let _ = id;
        false
    }
}

/// Try downcast via `as_any` to `IgesEntityInfo`.
pub fn as_iges_info(model: &dyn InterfaceModel) -> Option<&dyn IgesEntityInfo> {
    model.as_any().downcast_ref::<IgesInfoAdapter>().map(|a| a as &dyn IgesEntityInfo)
}

/// Table adapter holding per-entity IGES dir fields (1-based EntityId).
#[derive(Debug, Clone, Default)]
pub struct IgesInfoAdapter {
    pub type_numbers: Vec<i32>,
    pub form_numbers: Vec<i32>,
    pub blank_status: Vec<i32>,
    pub subordinate: Vec<i32>,
    pub levels: Vec<i32>,
    pub names: Vec<Option<String>>,
}

impl IgesInfoAdapter {
    fn get(v: &[i32], id: EntityId) -> Option<i32> {
        if id <= 0 {
            return None;
        }
        v.get(id as usize).copied()
    }
}

impl InterfaceModel for IgesInfoAdapter {
    fn nb_entities(&self) -> i32 {
        self.type_numbers.len().saturating_sub(1) as i32
    }

    fn type_name(&self, num: i32) -> &str {
        let _ = num;
        "IGESData_IGESEntity"
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

impl IgesEntityInfo for IgesInfoAdapter {
    fn iges_type_number(&self, id: EntityId) -> Option<i32> {
        Self::get(&self.type_numbers, id)
    }
    fn iges_form_number(&self, id: EntityId) -> Option<i32> {
        Self::get(&self.form_numbers, id)
    }
    fn blank_status(&self, id: EntityId) -> Option<i32> {
        Self::get(&self.blank_status, id)
    }
    fn subordinate_status(&self, id: EntityId) -> Option<i32> {
        Self::get(&self.subordinate, id)
    }
    fn level_number(&self, id: EntityId) -> Option<i32> {
        Self::get(&self.levels, id)
    }
    fn has_name(&self, id: EntityId) -> bool {
        self.names
            .get(id as usize)
            .map(|n| n.is_some())
            .unwrap_or(false)
    }
    fn name_value(&self, id: EntityId) -> Option<String> {
        self.names.get(id as usize).cloned().flatten()
    }
}
