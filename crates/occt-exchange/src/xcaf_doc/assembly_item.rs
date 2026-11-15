//! `XCAFDoc_AssemblyItemId` / `AssemblyItemRef` / iterators (`XCAFDoc_AssemblyItem*.cxx`).

use super::label::{LabelId, XcafDocument};

/// Path of label entries identifying an assembly item (`XCAFDoc_AssemblyItemId`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct AssemblyItemId {
    pub path: Vec<String>,
}

impl AssemblyItemId {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Init(path list)` (`cxx:33-36`).
    pub fn from_path(path: Vec<String>) -> Self {
        Self { path }
    }

    pub fn from_entry(entry: &str) -> Self {
        Self {
            path: vec![entry.to_string()],
        }
    }

    /// `Init(string)` tokenized on `/` (`cxx:38-52`).
    pub fn init_string(&mut self, s: &str) {
        self.path.clear();
        for part in s.split('/') {
            if !part.is_empty() {
                self.path.push(part.to_string());
            }
        }
    }

    pub fn from_string(s: &str) -> Self {
        let mut id = Self::new();
        id.init_string(s);
        id
    }

    pub fn is_null(&self) -> bool {
        self.path.is_empty()
    }

    /// `Nullify` (`cxx:59-62`).
    pub fn nullify(&mut self) {
        self.path.clear();
    }

    pub fn get_path(&self) -> &[String] {
        &self.path
    }

    pub fn push(&mut self, entry: impl Into<String>) {
        self.path.push(entry.into());
    }

    /// `IsChild` (`cxx:64-81`): this path is longer and shares the other prefix.
    pub fn is_child(&self, other: &AssemblyItemId) -> bool {
        if self.path.len() <= other.path.len() {
            return false;
        }
        self.path
            .iter()
            .zip(other.path.iter())
            .all(|(a, b)| a == b)
    }

    /// `IsDirectChild` (`cxx:83-86`).
    pub fn is_direct_child(&self, other: &AssemblyItemId) -> bool {
        self.path.len() == other.path.len() + 1 && self.is_child(other)
    }

    /// `IsEqual` (`cxx:88-110`).
    pub fn is_equal(&self, other: &AssemblyItemId) -> bool {
        self.path == other.path
    }

    /// `ToString` (`cxx:117-127`) — join with `/`, no leading slash.
    pub fn to_string(&self) -> String {
        self.path.join("/")
    }
}

/// `XCAFDoc_AssemblyItemRef` payload on an annotated-item label.
#[derive(Debug, Clone, Default)]
pub struct AssemblyItemRef {
    pub item: AssemblyItemId,
    pub attr_guid: Option<String>,
    pub extra_ref: LabelId,
}

impl AssemblyItemRef {
    pub fn from_label(doc: &XcafDocument, lab: usize) -> Self {
        Self {
            item: AssemblyItemId::from_entry(&doc.entry(lab)),
            attr_guid: None,
            extra_ref: None,
        }
    }

    pub fn set_item(&mut self, item: AssemblyItemId) {
        self.item = item;
    }

    pub fn has_extra_ref(&self) -> bool {
        self.extra_ref.is_some()
    }
}

/// Depth-first walk of free shapes / components (`XCAFDoc_AssemblyIterator`).
#[derive(Debug, Clone)]
pub struct AssemblyIterator {
    pub stack: Vec<usize>,
    pub current: LabelId,
}

impl AssemblyIterator {
    pub fn new(roots: &[usize]) -> Self {
        let mut stack: Vec<usize> = roots.iter().rev().copied().collect();
        let current = stack.pop();
        Self { stack, current }
    }

    pub fn more(&self) -> bool {
        self.current.is_some()
    }

    pub fn value(&self) -> LabelId {
        self.current
    }

    pub fn next(&mut self, children: &[usize]) {
        for &c in children.iter().rev() {
            self.stack.push(c);
        }
        self.current = self.stack.pop();
    }
}

/// Assembly graph node list (`XCAFDoc_AssemblyGraph` lite).
#[derive(Debug, Clone, Default)]
pub struct AssemblyGraph {
    pub nodes: Vec<usize>,
    pub edges: Vec<(usize, usize)>,
}

impl AssemblyGraph {
    pub fn from_free_shapes(
        free: &[usize],
        components_of: impl Fn(usize) -> Vec<usize>,
        referred_of: impl Fn(usize) -> Option<usize>,
    ) -> Self {
        let mut g = Self::default();
        let mut stack = free.to_vec();
        let mut seen = std::collections::HashSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n) {
                continue;
            }
            g.nodes.push(n);
            for comp in components_of(n) {
                g.edges.push((n, comp));
                stack.push(comp);
                if let Some(r) = referred_of(comp) {
                    g.edges.push((comp, r));
                    stack.push(r);
                }
            }
        }
        g
    }

    pub fn nb_nodes(&self) -> usize {
        self.nodes.len()
    }
}
