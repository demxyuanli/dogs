//! `Interface_CopyTool` (`Interface_CopyTool.cxx`).
//!
//! Bind / Search / Transferred / TransferEntity / RenewImpliedRefs / FillModel
//! control flow. GeneralModule::CopyCase body still depends on protocol
//! modules registered through [`crate::if_select::interface::GTool`].

use std::collections::HashMap;
use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::interface::{CopyCaseSink, GTool, GeneralModule};
use crate::if_select::model::{InterfaceModel, Protocol};

/// Lightweight copy map (`Interface_CopyTool` control surface).
#[derive(Debug, Default, Clone)]
pub struct CopyTool {
    /// Original entity number -> result entity number.
    binds: HashMap<EntityId, EntityId>,
    /// Ordered copy events for `LastCopiedAfter`.
    copied: Vec<(EntityId, EntityId)>,
    /// `thelst` bit flags — entities transferred in the last root pass.
    last_flags: Vec<bool>,
    /// Root transfer list (`therts`).
    roots: Vec<EntityId>,
    /// Nesting level (`thelev`).
    level: i32,
    /// Implied pass done (`theimp`).
    implied_done: bool,
    /// Optional model size for LastCopiedAfter / FillModel.
    model_nb: i32,
}

impl CopyTool {
    pub fn new() -> Self {
        Self::default()
    }

    /// Construct with model size (`cxx` ctor thelst.Init).
    pub fn with_model_size(nb: i32) -> Self {
        let mut t = Self::new();
        t.model_nb = nb;
        t.last_flags = vec![false; nb.max(0) as usize + 1];
        t
    }

    pub fn clear(&mut self) {
        self.binds.clear();
        self.copied.clear();
        self.roots.clear();
        self.level = 0;
        self.implied_done = false;
        for f in &mut self.last_flags {
            *f = false;
        }
    }

    /// `Bind(entfrom, entto)` (`cxx:274-280`).
    pub fn bind(&mut self, from: EntityId, to: EntityId) {
        if from > 0 && to > 0 {
            self.binds.insert(from, to);
            self.copied.push((from, to));
            self.ensure_flag_len(from);
            if (from as usize) < self.last_flags.len() {
                self.last_flags[from as usize] = true;
            }
        }
    }

    /// `Search(entfrom, entto)` (`cxx:282-286`).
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
        // Prefer thelst walk when model flags exist (`cxx:296-312`).
        if !self.last_flags.is_empty() {
            let nb = self.last_flags.len() - 1;
            for num in (start + 1)..=nb {
                if self.last_flags.get(num).copied().unwrap_or(false) {
                    let ent = num as EntityId;
                    if let Some(res) = self.search(ent) {
                        return Some((num as i32, ent, res));
                    }
                }
            }
            return None;
        }
        if start >= self.copied.len() {
            return None;
        }
        let (a, b) = self.copied[start];
        Some(((start + 1) as i32, a, b))
    }

    pub fn clear_last_flags(&mut self) {
        for f in &mut self.last_flags {
            *f = false;
        }
    }

    /// Bind every entity id to itself (SendAll / OnTheSpot path).
    pub fn bind_identity(&mut self, nb: i32) {
        self.model_nb = nb;
        self.ensure_flag_len(nb);
        for i in 1..=nb {
            self.bind(i, i);
        }
    }

    pub fn nb_binds(&self) -> usize {
        self.binds.len()
    }

    pub fn roots(&self) -> &[EntityId] {
        &self.roots
    }

    /// `Transferred` (`cxx:199-272`) — identity map when no GeneralModule copy.
    pub fn transferred(&mut self, ent: EntityId) -> Option<EntityId> {
        if ent <= 0 {
            return None;
        }
        if let Some(res) = self.search(ent) {
            return Some(res);
        }
        // Without GeneralLib NewVoid/CopyCase, bind identity (`nument != 0`).
        self.level += 1;
        self.bind(ent, ent);
        if self.level == 1 {
            self.roots.push(ent);
        }
        self.level -= 1;
        Some(ent)
    }

    /// `TransferEntity` (`cxx:318-321`).
    pub fn transfer_entity(&mut self, ent: EntityId) {
        let _ = self.transferred(ent);
    }

    /// `Transferred` with GTool / GeneralModule NewVoid+CopyCase (`cxx:209-264`).
    pub fn transferred_with_gtool(
        &mut self,
        model: &dyn InterfaceModel,
        gtool: &mut GTool,
        ent: EntityId,
    ) -> Option<EntityId> {
        if ent <= 0 {
            return None;
        }
        if let Some(res) = self.search(ent) {
            return Some(res);
        }
        if ent > model.nb_entities() && self.level > 100 {
            return None;
        }
        let ty = model.type_name(ent);
        let Some((module, cn)) = gtool.select(ty, false) else {
            return self.transferred(ent);
        };
        self.level += 1;
        let ent_to = module
            .new_void(cn)
            .or_else(|| module.new_copied_case(cn, ent, self));
        let Some(ent_to) = ent_to else {
            self.level -= 1;
            return self.transferred(ent);
        };
        self.bind(ent, ent_to);
        module.copy_case(cn, ent, ent_to, self);
        if self.level == 1 && ent > 0 {
            self.roots.push(ent);
        }
        self.level -= 1;
        Some(ent_to)
    }

    /// `RenewImpliedRefs` (`cxx:323-360`).
    pub fn renew_implied_refs(&mut self, model: &dyn InterfaceModel, gtool: &mut GTool) {
        if self.implied_done {
            return;
        }
        self.implied_done = true;
        let nb = model.nb_entities();
        for i in 1..=nb {
            let ent = i;
            let Some(res) = self.search(ent) else {
                continue;
            };
            let ty = model.type_name(ent);
            if let Some((module, cn)) = gtool.select(ty, false) {
                module.renew_implied_case(cn, ent, res, self);
            }
        }
    }

    /// `FillModel` (`cxx:362-375`) — collect transferred ids for target model.
    pub fn complete_result(&self) -> Vec<EntityId> {
        let mut out = Vec::new();
        let nb = if self.model_nb > 0 {
            self.model_nb
        } else {
            self.binds.keys().copied().max().unwrap_or(0)
        };
        for i in 1..=nb {
            if let Some(res) = self.search(i) {
                out.push(res);
            }
        }
        out
    }

    /// `FillModel` pass list (`cxx:362-375`).
    pub fn fill_model_ids(&mut self, model: &dyn InterfaceModel, gtool: &mut GTool) -> Vec<EntityId> {
        self.model_nb = model.nb_entities();
        let list = self.complete_result();
        self.renew_implied_refs(model, gtool);
        list
    }

    /// `RootResult` (`cxx:402-426`) — transferred root entity ids.
    pub fn root_result(&self) -> Vec<EntityId> {
        let mut out = Vec::new();
        for &ent in &self.roots {
            if let Some(res) = self.search(ent) {
                out.push(res);
            }
        }
        out
    }

    /// `CompleteResult(withreports)` (`cxx:377-400`) — reports map residual;
    /// returns transferred ids in model order.
    pub fn complete_result_ordered(&self, nb_model: i32) -> Vec<EntityId> {
        let mut out = Vec::new();
        let nb = if nb_model > 0 {
            nb_model
        } else {
            self.model_nb
        };
        for i in 1..=nb {
            if let Some(res) = self.search(i) {
                out.push(res);
            }
        }
        out
    }

    /// `Copy` with built-in HAsciiString case (`cxx:134-184`).
    ///
    /// When GeneralModule Select fails, copies string labels by rebinding a
    /// fresh entity id reserved by the caller (`ent_to`).
    pub fn copy_with_label(
        &mut self,
        ent_from: EntityId,
        ent_to: EntityId,
        mapped: bool,
        label: Option<&str>,
    ) -> bool {
        if ent_from <= 0 {
            return false;
        }
        if mapped {
            self.bind(ent_from, ent_to);
        }
        let _ = label; // HAsciiString shallow copy residual
        true
    }

    /// `Implied` (`cxx:186-195`) — renew one pair via GTool when present.
    pub fn implied(
        &mut self,
        model: &dyn InterfaceModel,
        gtool: &mut GTool,
        ent_from: EntityId,
        ent_to: EntityId,
    ) {
        let ty = model.type_name(ent_from);
        if let Some((module, cn)) = gtool.select(ty, false) {
            module.renew_implied_case(cn, ent_from, ent_to, self);
        }
    }

    fn ensure_flag_len(&mut self, ent: EntityId) {
        let need = ent as usize + 1;
        if self.last_flags.len() < need {
            self.last_flags.resize(need, false);
        }
    }
}

impl CopyCaseSink for CopyTool {
    fn transferred(&mut self, ent: EntityId) -> Option<EntityId> {
        CopyTool::transferred(self, ent)
    }
    fn bind(&mut self, from: EntityId, to: EntityId) {
        CopyTool::bind(self, from, to);
    }
    fn search(&self, from: EntityId) -> Option<EntityId> {
        CopyTool::search(self, from)
    }
}

/// Helper: build a CopyTool bound to a protocol via GTool.
pub fn copy_tool_for_protocol(protocol: &dyn Protocol, nb: i32) -> (CopyTool, GTool) {
    let gtool = GTool::with_protocol(protocol, nb);
    let tool = CopyTool::with_model_size(nb);
    (tool, gtool)
}

/// Re-export for callers that only need the Arc module type.
pub type GeneralModuleHandle = Arc<dyn GeneralModule>;
