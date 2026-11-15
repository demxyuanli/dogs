//! `Interface_Graph` / `Interface_EntityIterator` (`Interface_Graph.cxx`).

use std::collections::HashSet;
use std::sync::Arc;

use super::interface::BitMap;
use super::model::InterfaceModel;

/// 1-based model entity number (`Interface_InterfaceModel::Number`).
pub type EntityId = i32;

const GRAPH_PRESENT: i32 = 0;
const GRAPH_SHARE_ERROR: i32 = 1;

/// `Interface_EntityIterator` — ordered entity ids, uniqueness optional.
#[derive(Debug, Clone, Default)]
pub struct EntityIterator {
    items: Vec<EntityId>,
    cursor: usize,
}

impl EntityIterator {
    pub fn new() -> Self {
        Self::default()
    }

    /// `GetOneItem` / `AddItem`.
    pub fn add_item(&mut self, id: EntityId) {
        if id > 0 {
            self.items.push(id);
        }
    }

    pub fn get_one_item(&mut self, id: EntityId) {
        self.add_item(id);
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.cursor = 0;
    }

    pub fn nb_entities(&self) -> i32 {
        self.items.len() as i32
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn start(&mut self) {
        self.cursor = 0;
    }

    pub fn more(&self) -> bool {
        self.cursor < self.items.len()
    }

    pub fn next(&mut self) {
        self.cursor += 1;
    }

    pub fn value(&self) -> EntityId {
        self.items[self.cursor]
    }

    pub fn items(&self) -> &[EntityId] {
        &self.items
    }

    /// Unique by id (map flatten used by `Selection::UniqueResult`).
    pub fn unique(self) -> Self {
        let mut seen = HashSet::new();
        let mut out = EntityIterator::new();
        for id in self.items {
            if seen.insert(id) {
                out.add_item(id);
            }
        }
        out
    }

    pub fn from_ids(ids: impl IntoIterator<Item = EntityId>) -> Self {
        let mut it = Self::new();
        for id in ids {
            it.add_item(id);
        }
        it
    }

    pub fn contains(&self, id: EntityId) -> bool {
        self.items.contains(&id)
    }

    /// `Content` stand-in — owned id slice.
    pub fn content(&self) -> Vec<EntityId> {
        self.items.clone()
    }
}

/// `Interface_Graph` (`Interface_Graph.cxx` / `.hxx`).
///
/// Sharing table is the reverse of `InterfaceModel::fill_shared` (Evaluate).
/// `Shareds` still queries `fill_shared` directly (`cxx:550-573`).
#[derive(Clone)]
pub struct GraphView {
    model: Arc<dyn InterfaceModel>,
    /// `thestats` — None when `!ModeStat`.
    stats: Option<Vec<i32>>,
    flags: BitMap,
    /// `thesharings[num]` = entity numbers that share entity `num` (1-based vec[0] unused).
    sharings: Vec<Vec<i32>>,
}

impl GraphView {
    /// `Interface_Graph(amodel, theModeStat)` (`cxx:82-92`).
    pub fn new(model: Arc<dyn InterfaceModel>) -> Self {
        Self::with_mode(model, true)
    }

    pub fn with_mode(model: Arc<dyn InterfaceModel>, mode_stat: bool) -> Self {
        let mut g = Self {
            model,
            stats: None,
            flags: BitMap::new(),
            sharings: Vec::new(),
        };
        if mode_stat {
            g.init_stats();
        }
        g.evaluate();
        g
    }

    pub fn with_mode_stat(mut self, mode_stat: bool) -> Self {
        if mode_stat && self.stats.is_none() {
            self.init_stats();
        } else if !mode_stat {
            self.stats = None;
        }
        self
    }

    /// Clone keeping sharing table; fresh status arrays for ModeStat walks.
    pub fn clone_with_stats(&self) -> Self {
        let mut g = self.clone();
        if g.stats.is_some() || self.mode_stat() {
            g.init_stats();
        }
        g
    }

    /// `InitStats` (`cxx:137-142`).
    fn init_stats(&mut self) {
        let nb = self.model.nb_entities();
        self.stats = Some(vec![0; (nb + 1) as usize]);
        self.flags = BitMap::with_items(nb, 2);
        self.flags.add_flag("ShareError");
    }

    /// `Evaluate` (`cxx:154-231`) — fill reverse sharing table via `fill_shared`.
    fn evaluate(&mut self) {
        let n = self.size();
        self.sharings = vec![Vec::new(); (n + 1) as usize];
        for i in 1..=n {
            let shared = self.model.fill_shared(i);
            for share_num in shared {
                if share_num == i {
                    continue;
                }
                if share_num <= 0 || share_num > n {
                    if self.stats.is_some() {
                        self.flags.set_true(i, GRAPH_SHARE_ERROR);
                    }
                    continue;
                }
                self.sharings[share_num as usize].push(i);
            }
        }
    }

    pub fn model(&self) -> &Arc<dyn InterfaceModel> {
        &self.model
    }

    /// `Size` (`cxx:257-260`).
    pub fn size(&self) -> i32 {
        self.model.nb_entities()
    }

    /// `NbStatuses` (`cxx:144-147`).
    pub fn nb_statuses(&self) -> i32 {
        self.stats
            .as_ref()
            .map(|s| (s.len() as i32 - 1).max(0))
            .unwrap_or(0)
    }

    /// `ModeStat` (`cxx:695-698`).
    pub fn mode_stat(&self) -> bool {
        self.stats.is_some()
    }

    /// `EntityNumber` identity: the id is the number.
    pub fn entity_number(&self, id: EntityId) -> EntityId {
        if id > 0 && id <= self.size() {
            id
        } else {
            0
        }
    }

    /// `IsPresent` (`cxx:267-274`).
    pub fn is_present(&self, num: i32) -> bool {
        if num <= 0 || num > self.size() {
            return false;
        }
        if self.stats.is_none() {
            return false;
        }
        self.flags.value(num, GRAPH_PRESENT)
    }

    /// `Status` (`cxx:286-289`).
    pub fn status(&self, num: i32) -> i32 {
        self.stats
            .as_ref()
            .and_then(|s| s.get(num as usize).copied())
            .unwrap_or(0)
    }

    /// `SetStatus` (`cxx:291-297`).
    pub fn set_status(&mut self, num: i32, stat: i32) {
        if let Some(s) = self.stats.as_mut() {
            if let Some(slot) = s.get_mut(num as usize) {
                *slot = stat;
            }
        }
    }

    /// `Reset` (`cxx:239-246`).
    pub fn reset(&mut self) {
        if self.stats.is_some() {
            self.stats = None;
            self.flags.init(false, GRAPH_PRESENT);
        }
    }

    /// `ResetStatus` (`cxx:248-255`).
    pub fn reset_status(&mut self) {
        if let Some(s) = self.stats.as_mut() {
            for v in s.iter_mut() {
                *v = 0;
            }
            self.flags.init(false, GRAPH_PRESENT);
        }
    }

    /// `RemoveItem` (`cxx:299-306`).
    pub fn remove_item(&mut self, num: i32) {
        if self.stats.is_some() {
            self.set_status(num, 0);
            self.flags.set_false(num, GRAPH_PRESENT);
        }
    }

    /// `ChangeStatus` (`cxx:308-322`).
    pub fn change_status(&mut self, oldstat: i32, newstat: i32) {
        let Some(s) = self.stats.as_mut() else {
            return;
        };
        for v in s.iter_mut().skip(1) {
            if *v == oldstat {
                *v = newstat;
            }
        }
    }

    /// `GetFromModel` (`cxx:359-367`).
    pub fn get_from_model(&mut self) {
        if self.stats.is_none() {
            return;
        }
        self.flags.init(true, GRAPH_PRESENT);
        if let Some(s) = self.stats.as_mut() {
            for v in s.iter_mut() {
                *v = 0;
            }
        }
    }

    /// `GetFromEntity(ent, shared, newstat)` (`cxx:369-398`).
    pub fn get_from_entity(&mut self, ent: EntityId, shared: bool, newstat: i32) {
        if self.stats.is_none() {
            return;
        }
        let num = self.entity_number(ent);
        if num == 0 {
            return;
        }
        if self.flags.c_true(num, GRAPH_PRESENT) {
            return;
        }
        self.set_status(num, newstat);
        if !shared {
            return;
        }
        let mut a_iter = self.shareds(ent);
        a_iter.start();
        while a_iter.more() {
            let v = a_iter.value();
            a_iter.next();
            self.get_from_entity(v, true, newstat);
        }
    }

    /// `GetFromEntity` with overlap (`cxx:400-453`).
    pub fn get_from_entity_overlap(
        &mut self,
        ent: EntityId,
        shared: bool,
        newstat: i32,
        overlapstat: i32,
        cumul: bool,
    ) {
        if self.stats.is_none() {
            return;
        }
        let num = self.entity_number(ent);
        if num == 0 {
            return;
        }
        let pasla = !self.flags.c_true(num, GRAPH_PRESENT);
        let stat = self.status(num);
        if pasla {
            self.set_status(num, newstat);
        } else {
            let mut overstat = stat;
            if stat != newstat {
                if cumul {
                    overstat += overlapstat;
                } else {
                    overstat = overlapstat;
                }
                if stat != overstat {
                    self.set_status(num, overstat);
                }
            }
        }
        if !shared {
            return;
        }
        let mut a_iter = self.shareds(ent);
        a_iter.start();
        while a_iter.more() {
            let v = a_iter.value();
            a_iter.next();
            // OCCT recurses with the 3-arg form (`cxx:451`).
            self.get_from_entity(v, true, newstat);
        }
    }

    /// `GetFromIter(iter, newstat)` (`cxx:455-475`).
    pub fn get_from_iter(&mut self, iter: &EntityIterator, newstat: i32) {
        if self.stats.is_none() {
            return;
        }
        for &ent in iter.items() {
            let num = self.entity_number(ent);
            if num == 0 {
                continue;
            }
            if self.flags.c_true(num, GRAPH_PRESENT) {
                continue;
            }
            self.set_status(num, newstat);
        }
    }

    /// `GetFromIter` with overlap (`cxx:477-498`).
    pub fn get_from_iter_overlap(
        &mut self,
        iter: &EntityIterator,
        newstat: i32,
        overlapstat: i32,
        cumul: bool,
    ) {
        if self.stats.is_none() {
            return;
        }
        for &ent in iter.items() {
            let num = self.entity_number(ent);
            if num == 0 {
                continue;
            }
            let _ = self.flags.value(num, GRAPH_PRESENT);
            let _ = self.status(num);
            self.get_from_entity_overlap(ent, false, newstat, overlapstat, cumul);
        }
    }

    /// Present entities as iterator (`Interface_GraphContent`).
    pub fn present_entities(&self) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let nb = self.size();
        for i in 1..=nb {
            if self.is_present(i) {
                iter.add_item(i);
            }
        }
        iter
    }

    /// All model entities (`Interface_InterfaceModel::Entities`).
    pub fn model_entities(&self) -> EntityIterator {
        let mut it = EntityIterator::new();
        let nb = self.model.nb_entities();
        for n in 1..=nb {
            it.add_item(n);
        }
        it
    }

    /// `Shareds` (`cxx:550-573`) via `InterfaceModel::fill_shared`.
    pub fn shareds(&self, ent: EntityId) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let num = self.entity_number(ent);
        if num == 0 {
            return iter;
        }
        for id in self.model.fill_shared(num) {
            if id > 0 && id != num {
                iter.add_item(id);
            }
        }
        iter
    }

    /// `Sharings` (`cxx:602-605`) from Evaluate reverse table.
    pub fn sharings(&self, ent: EntityId) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let num = self.entity_number(ent);
        if num == 0 {
            return iter;
        }
        if let Some(list) = self.sharings.get(num as usize) {
            for &id in list {
                iter.add_item(id);
            }
        }
        iter
    }

    /// `HasShareErrors` (`cxx:536-548`).
    pub fn has_share_errors(&self, ent: EntityId) -> bool {
        if self.stats.is_none() {
            return false;
        }
        let num = self.entity_number(ent);
        if num == 0 {
            return true;
        }
        self.flags.value(num, GRAPH_SHARE_ERROR)
    }

    /// `RootEntities` (`cxx:650-663`) — entities with empty sharing list.
    pub fn root_entities(&self) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let nb = self.sharings.len() as i32 - 1;
        for i in 1..=nb {
            if self
                .sharings
                .get(i as usize)
                .map(|l| l.is_empty())
                .unwrap_or(true)
            {
                iter.add_item(i);
            }
        }
        iter
    }

    pub fn bit_map(&self) -> &BitMap {
        &self.flags
    }

    pub fn bit_map_mut(&mut self) -> &mut BitMap {
        &mut self.flags
    }

    /// `GetShareds` residual (`cxx:575-600`) — Shareds with optional status filter.
    pub fn get_shareds(&self, ent: EntityId, only_present: bool) -> EntityIterator {
        let mut iter = self.shareds(ent);
        if !only_present || self.stats.is_none() {
            return iter;
        }
        let mut out = EntityIterator::new();
        for &id in iter.items() {
            if self.is_present(id) {
                out.add_item(id);
            }
        }
        out
    }

    /// `GetSharings` residual — Sharings filtered to present entities.
    pub fn get_sharings(&self, ent: EntityId, only_present: bool) -> EntityIterator {
        let mut iter = self.sharings(ent);
        if !only_present || self.stats.is_none() {
            return iter;
        }
        let mut out = EntityIterator::new();
        for &id in iter.items() {
            if self.is_present(id) {
                out.add_item(id);
            }
        }
        out
    }

    /// `NbShareds` residual.
    pub fn nb_shareds(&self, ent: EntityId) -> i32 {
        self.shareds(ent).nb_entities()
    }

    /// `NbSharings` residual.
    pub fn nb_sharings(&self, ent: EntityId) -> i32 {
        self.sharings(ent).nb_entities()
    }

    /// Re-evaluate sharing table after model mutation (`Evaluate` public).
    pub fn reevaluate(&mut self) {
        self.evaluate();
    }
}
