//! `IFSelect_AppliedModifiers` (`IFSelect_AppliedModifiers.hxx`).

use std::sync::Arc;

use crate::if_select::graph::EntityId;

use super::context_write::AppliedModifierSlot;
use super::modifier::GeneralModifier;

/// `IFSelect_AppliedModifiers` — file modifiers queued for WriteFile.
#[derive(Clone, Default)]
pub struct AppliedModifiers {
    slots: Vec<AppliedModifierSlot>,
    /// Capacity hint from ctor (`nbmod`, `nbent`).
    nb_ent: i32,
    current: Option<usize>,
}

impl AppliedModifiers {
    /// `IFSelect_AppliedModifiers(nbmod, nbent)`.
    pub fn new(nbmod: i32, nbent: i32) -> Self {
        Self {
            slots: Vec::with_capacity(nbmod.max(0) as usize),
            nb_ent: nbent,
            current: None,
        }
    }

    pub fn nb_entities(&self) -> i32 {
        self.nb_ent
    }

    /// `AddModif` — empty entity list means "all".
    pub fn add_modif(&mut self, modif: Arc<dyn GeneralModifier>) {
        self.slots.push(AppliedModifierSlot {
            modifier: modif,
            entities: Vec::new(),
        });
        self.current = Some(self.slots.len() - 1);
    }

    /// `AddNum` — record entity number for the last added modifier.
    pub fn add_num(&mut self, num: EntityId) {
        if let Some(i) = self.current {
            if let Some(slot) = self.slots.get_mut(i) {
                if num > 0 {
                    slot.entities.push(num);
                }
            }
        }
    }

    pub fn nb_modifiers(&self) -> i32 {
        self.slots.len() as i32
    }

    pub fn into_slots(self) -> Vec<AppliedModifierSlot> {
        self.slots
    }

    pub fn slots(&self) -> &[AppliedModifierSlot] {
        &self.slots
    }
}
