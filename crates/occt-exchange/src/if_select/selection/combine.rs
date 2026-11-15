//! `IFSelect_SelectCombine` / `SelectUnion` / `SelectIntersection`.

use std::collections::HashSet;
use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};

use super::iterator::SelectionIterator;
use super::selection::Selection;

/// `IFSelect_SelectCombine` (`IFSelect_SelectCombine.cxx`).
pub struct SelectCombine {
    list: Vec<Arc<dyn Selection>>,
}

impl SelectCombine {
    pub fn new() -> Self {
        Self { list: Vec::new() }
    }

    pub fn nb_inputs(&self) -> i32 {
        self.list.len() as i32
    }

    /// 1-based `Input`.
    pub fn input(&self, num: i32) -> Option<Arc<dyn Selection>> {
        if num <= 0 || num as usize > self.list.len() {
            return None;
        }
        Some(self.list[(num as usize) - 1].clone())
    }

    pub fn input_rank(&self, sel: &Arc<dyn Selection>) -> i32 {
        for (i, s) in self.list.iter().enumerate() {
            if Arc::ptr_eq(s, sel) {
                return (i + 1) as i32;
            }
        }
        0
    }

    /// `Add` (`cxx:53-63`).
    pub fn add(&mut self, sel: Arc<dyn Selection>, atnum: i32) {
        if atnum <= 0 || atnum as usize > self.list.len() {
            self.list.push(sel);
        } else {
            self.list.insert((atnum as usize) - 1, sel);
        }
    }

    pub fn remove_sel(&mut self, sel: &Arc<dyn Selection>) -> bool {
        let rank = self.input_rank(sel);
        self.remove_rank(rank)
    }

    pub fn remove_rank(&mut self, num: i32) -> bool {
        if num <= 0 || num as usize > self.list.len() {
            return false;
        }
        self.list.remove((num as usize) - 1);
        true
    }

    pub fn fill_iterator(&self, iter: &mut SelectionIterator) {
        iter.add_list(&self.list);
    }
}

impl Default for SelectCombine {
    fn default() -> Self {
        Self::new()
    }
}

/// `IFSelect_SelectUnion` (`IFSelect_SelectUnion.cxx`).
///
/// Uses set-union of input RootResults (same uniqueness as `IFGraph_Cumulate`).
pub struct SelectUnion {
    pub combine: SelectCombine,
}

impl SelectUnion {
    pub fn new() -> Self {
        Self {
            combine: SelectCombine::new(),
        }
    }
}

impl Default for SelectUnion {
    fn default() -> Self {
        Self::new()
    }
}

impl Selection for SelectUnion {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut seen = HashSet::new();
        let mut out = EntityIterator::new();
        let nb = self.combine.nb_inputs();
        for i in 1..=nb {
            if let Some(sel) = self.combine.input(i) {
                let mut ir = sel.root_result(g);
                ir.start();
                while ir.more() {
                    let v = ir.value();
                    if seen.insert(v) {
                        out.add_item(v);
                    }
                    ir.next();
                }
            }
        }
        out
    }

    fn has_unique_result(&self) -> bool {
        true // SelectCombine.cxx:80-83
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.combine.fill_iterator(iter);
    }

    fn label(&self) -> String {
        "Union (OR)".to_string()
    }
}

/// `IFSelect_SelectIntersection` (`IFSelect_SelectIntersection.cxx`).
pub struct SelectIntersection {
    pub combine: SelectCombine,
}

impl SelectIntersection {
    pub fn new() -> Self {
        Self {
            combine: SelectCombine::new(),
        }
    }
}

impl Default for SelectIntersection {
    fn default() -> Self {
        Self::new()
    }
}

impl Selection for SelectIntersection {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let nb = self.combine.nb_inputs();
        if nb == 0 {
            return EntityIterator::new();
        }
        let mut common: Option<HashSet<EntityId>> = None;
        for i in 1..=nb {
            let Some(sel) = self.combine.input(i) else {
                continue;
            };
            let mut set = HashSet::new();
            let mut ir = sel.root_result(g);
            ir.start();
            while ir.more() {
                set.insert(ir.value());
                ir.next();
            }
            common = Some(match common {
                None => set,
                Some(prev) => prev.intersection(&set).copied().collect(),
            });
        }
        let mut out = EntityIterator::new();
        if let Some(set) = common {
            let mut ids: Vec<_> = set.into_iter().collect();
            ids.sort_unstable();
            for id in ids {
                out.add_item(id);
            }
        }
        out
    }

    fn has_unique_result(&self) -> bool {
        true
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.combine.fill_iterator(iter);
    }

    fn label(&self) -> String {
        "Intersection (AND)".to_string()
    }
}
