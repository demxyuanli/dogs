//! `Interface_CopyTool` stand-in used by ModelCopier / TransformStandard.
//!
//! Full TransferEntity / GeneralLib copy is UNPORTED; bind + identity search
//! mirror the Bind / Search / LastCopiedAfter control flow ModelCopier needs.

use std::collections::HashMap;

use crate::if_select::graph::EntityId;

/// Lightweight copy map (`Interface_CopyTool` control surface).
#[derive(Debug, Default, Clone)]
pub struct CopyTool {
    /// Original entity number -> result entity number.
    binds: HashMap<EntityId, EntityId>,
    /// Ordered copy events for `LastCopiedAfter`.
    copied: Vec<(EntityId, EntityId)>,
}

impl CopyTool {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.binds.clear();
        self.copied.clear();
    }

    /// `Bind(entfrom, entto)`.
    pub fn bind(&mut self, from: EntityId, to: EntityId) {
        if from > 0 && to > 0 {
            self.binds.insert(from, to);
            self.copied.push((from, to));
        }
    }

    /// `Search(entfrom, entto)`.
    pub fn search(&self, from: EntityId) -> Option<EntityId> {
        self.binds.get(&from).copied()
    }

    /// `LastCopiedAfter(numfrom, ent1, ent2)` — returns next index > numfrom.
    pub fn last_copied_after(&self, num_from: i32) -> Option<(i32, EntityId, EntityId)> {
        let start = if num_from <= 0 {
            0usize
        } else {
            num_from as usize
        };
        if start >= self.copied.len() {
            return None;
        }
        let (a, b) = self.copied[start];
        Some(((start + 1) as i32, a, b))
    }

    /// Bind every entity id to itself (SendAll / OnTheSpot path).
    pub fn bind_identity(&mut self, nb: i32) {
        for i in 1..=nb {
            self.bind(i, i);
        }
    }

    pub fn nb_binds(&self) -> usize {
        self.binds.len()
    }
}
