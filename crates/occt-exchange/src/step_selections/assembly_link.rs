//! `STEPSelections_AssemblyLink` (`STEPSelections_AssemblyLink.cxx` / `.lxx`).

use std::sync::Arc;

use crate::if_select::graph::EntityId;

use super::assembly_component::AssemblyComponent;

/// One NAUO link from a parent assembly component.
#[derive(Debug, Clone, Default)]
pub struct AssemblyLink {
    pub nauo: EntityId,
    pub item: EntityId,
    pub component: Option<Arc<AssemblyComponent>>,
}

impl AssemblyLink {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_nauo(&mut self, nauo: EntityId) {
        self.nauo = nauo;
    }

    pub fn set_item(&mut self, item: EntityId) {
        self.item = item;
    }

    pub fn set_component(&mut self, cmp: Option<Arc<AssemblyComponent>>) {
        self.component = cmp;
    }

    pub fn nauo(&self) -> EntityId {
        self.nauo
    }

    pub fn item(&self) -> EntityId {
        self.item
    }

    pub fn component(&self) -> Option<&Arc<AssemblyComponent>> {
        self.component.as_ref()
    }
}
