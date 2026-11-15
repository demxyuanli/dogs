//! `Interface_ShareFlags` (`Interface_ShareFlags.cxx`).

use super::int_list::IntList;

/// Flags which entities are shared / roots (`hxx` / `cxx`).
#[derive(Debug, Clone, Default)]
pub struct ShareFlags {
    flags: Vec<bool>,
    roots: Vec<i32>,
    shares: IntList,
}

impl ShareFlags {
    pub fn new() -> Self {
        Self::default()
    }

    /// Resize for `nb` entities (1-based).
    pub fn recompute(&mut self, nb: i32) {
        let n = nb.max(0) as usize;
        self.flags = vec![false; n + 1];
        self.roots.clear();
        self.shares = IntList::with_entities(nb);
    }

    pub fn nb_entities(&self) -> i32 {
        (self.flags.len().saturating_sub(1)) as i32
    }

    pub fn set_shared(&mut self, num: i32, shared: bool) {
        if num <= 0 {
            return;
        }
        let i = num as usize;
        if i >= self.flags.len() {
            self.flags.resize(i + 1, false);
        }
        self.flags[i] = shared;
    }

    pub fn is_shared(&self, num: i32) -> bool {
        self.flags.get(num as usize).copied().unwrap_or(false)
    }

    pub fn add_root(&mut self, num: i32) {
        if num > 0 && !self.roots.contains(&num) {
            self.roots.push(num);
        }
    }

    pub fn nb_roots(&self) -> i32 {
        self.roots.len() as i32
    }

    pub fn root(&self, num: i32) -> i32 {
        self.roots
            .get((num as usize).checked_sub(1).unwrap_or(usize::MAX))
            .copied()
            .unwrap_or(0)
    }

    pub fn roots(&self) -> &[i32] {
        &self.roots
    }

    /// Mark all referenced entities shared from a sharing table.
    pub fn apply_shares(&mut self, from: i32, shared_list: &[i32]) {
        for &s in shared_list {
            self.set_shared(s, true);
            let _ = from;
        }
    }

    pub fn shares_mut(&mut self) -> &mut IntList {
        &mut self.shares
    }

    pub fn shares(&self) -> &IntList {
        &self.shares
    }

    /// Compute roots = entities not shared.
    pub fn compute_roots(&mut self) {
        self.roots.clear();
        for i in 1..=self.nb_entities() {
            if !self.is_shared(i) {
                self.roots.push(i);
            }
        }
    }
}
