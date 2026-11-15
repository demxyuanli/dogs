//! `Transfer_TransferIterator` and Process iterators.

use crate::if_select::graph::EntityId;

use super::super::binder::{BinderHandle, SimpleBinderOfTransient};
use super::super::finder::FinderHandle;
use super::super::status::StatusExec;

/// `Transfer_TransferIterator`.
#[derive(Clone, Default)]
pub struct TransferIterator {
    items: Vec<BinderHandle>,
    select: Vec<i32>,
    maxi: i32,
    curr: i32,
}

impl TransferIterator {
    pub fn new() -> Self {
        Self {
            items: Vec::new(),
            select: Vec::new(),
            maxi: 0,
            curr: 1,
        }
    }

    pub fn add_item(&mut self, atr: BinderHandle) {
        self.items.push(atr);
        self.select.push(1);
        self.maxi = self.select.len() as i32;
    }

    pub fn select_item(&mut self, num: i32, keep: bool) {
        if num < 1 || num as usize > self.select.len() {
            return;
        }
        self.select[(num as usize) - 1] = if keep { 1 } else { 0 };
    }

    pub fn select_unique(&mut self, keep: bool) {
        for i in (0..self.items.len()).rev() {
            if self.items[i].is_multiple() == keep {
                self.select[i] = 0;
                if self.maxi == (i as i32) + 1 {
                    self.maxi = i as i32;
                }
            }
        }
    }

    pub fn number(&self) -> i32 {
        self.select
            .iter()
            .take(self.maxi as usize)
            .filter(|&&s| s != 0)
            .count() as i32
    }

    pub fn start(&mut self) {
        self.curr = 0;
        self.next();
    }

    pub fn more(&mut self) -> bool {
        if self.curr > self.maxi {
            return false;
        }
        if self.curr > 0
            && self
                .select
                .get((self.curr as usize) - 1)
                .copied()
                .unwrap_or(0)
                == 0
        {
            self.next();
        }
        if self.curr > self.maxi {
            return false;
        }
        self.select
            .get((self.curr as usize) - 1)
            .copied()
            .unwrap_or(0)
            > 0
    }

    pub fn next(&mut self) {
        self.curr += 1;
        if self.curr > self.maxi {
            return;
        }
        if self
            .select
            .get((self.curr as usize) - 1)
            .copied()
            .unwrap_or(0)
            == 0
        {
            self.next();
        }
    }

    pub fn value(&self) -> Option<&BinderHandle> {
        if self.curr < 1 || self.curr > self.maxi {
            return None;
        }
        if self.select[(self.curr as usize) - 1] == 0 {
            return None;
        }
        self.items.get((self.curr as usize) - 1)
    }

    pub fn has_result(&self) -> bool {
        self.value().map(|b| b.has_result()).unwrap_or(false)
    }

    pub fn has_unique_result(&self) -> bool {
        self.value()
            .map(|b| b.has_result() && !b.is_multiple())
            .unwrap_or(false)
    }

    pub fn has_transient_result(&self) -> bool {
        self.value()
            .and_then(|b| b.as_any().downcast_ref::<SimpleBinderOfTransient>())
            .map(|s| s.result().is_some() || s.shape().is_some())
            .unwrap_or(false)
    }

    pub fn status(&self) -> StatusExec {
        self.value()
            .map(|b| b.status_exec())
            .unwrap_or(StatusExec::Initial)
    }

    pub fn has_fails(&self) -> bool {
        self.value()
            .map(|b| !b.fails().is_empty())
            .unwrap_or(false)
    }

    pub fn has_warnings(&self) -> bool {
        self.value()
            .map(|b| !b.warnings().is_empty())
            .unwrap_or(false)
    }
}

/// `Transfer_IteratorOfProcessForTransient`.
#[derive(Clone, Default)]
pub struct IteratorOfProcessForTransient {
    base: TransferIterator,
    starts: Option<Vec<EntityId>>,
    with_starts: bool,
}

impl IteratorOfProcessForTransient {
    pub fn new(with_starts: bool) -> Self {
        Self {
            base: TransferIterator::new(),
            starts: if with_starts { Some(Vec::new()) } else { None },
            with_starts,
        }
    }

    pub fn add(&mut self, binder: BinderHandle) {
        self.base.add_item(binder);
        if let Some(ref mut s) = self.starts {
            s.push(0);
        }
    }

    pub fn add_with_start(&mut self, binder: BinderHandle, start: EntityId) {
        self.base.add_item(binder);
        if let Some(ref mut s) = self.starts {
            s.push(start);
        }
    }

    pub fn has_starting(&self) -> bool {
        self.with_starts
    }

    pub fn starting(&self) -> EntityId {
        let curr = self.base.curr;
        self.starts
            .as_ref()
            .and_then(|s| s.get((curr as usize).wrapping_sub(1)).copied())
            .unwrap_or(0)
    }

    pub fn filter(&mut self, list: &[EntityId], keep: bool) {
        if !self.with_starts {
            return;
        }
        let Some(ref starts) = self.starts else {
            return;
        };
        for i in (0..starts.len()).rev() {
            let ent = starts[i];
            let in_list = list.contains(&ent);
            if in_list != keep {
                self.base.select_item((i as i32) + 1, false);
            }
        }
    }

    pub fn into_transfer_iterator(self) -> TransferIterator {
        self.base
    }

    pub fn as_transfer_iterator(&self) -> &TransferIterator {
        &self.base
    }

    pub fn as_transfer_iterator_mut(&mut self) -> &mut TransferIterator {
        &mut self.base
    }
}

/// `Transfer_IteratorOfProcessForFinder`.
#[derive(Clone, Default)]
pub struct IteratorOfProcessForFinder {
    base: TransferIterator,
    starts: Option<Vec<FinderHandle>>,
    with_starts: bool,
}

impl IteratorOfProcessForFinder {
    pub fn new(with_starts: bool) -> Self {
        Self {
            base: TransferIterator::new(),
            starts: if with_starts { Some(Vec::new()) } else { None },
            with_starts,
        }
    }

    pub fn add(&mut self, binder: BinderHandle) {
        self.base.add_item(binder);
        if let Some(ref mut s) = self.starts {
            s.push(crate::transfer::finder::TransientMapper::new(0));
        }
    }

    pub fn add_with_start(&mut self, binder: BinderHandle, start: FinderHandle) {
        self.base.add_item(binder);
        if let Some(ref mut s) = self.starts {
            s.push(start);
        }
    }

    pub fn has_starting(&self) -> bool {
        self.with_starts
    }

    pub fn starting(&self) -> Option<FinderHandle> {
        let curr = self.base.curr;
        self.starts
            .as_ref()
            .and_then(|s| s.get((curr as usize).wrapping_sub(1)).cloned())
    }
}
