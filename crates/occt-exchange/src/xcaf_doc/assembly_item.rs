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

    pub fn from_entry(entry: &str) -> Self {
        Self {
            path: vec![entry.to_string()],
        }
    }

    pub fn from_path(path: Vec<String>) -> Self {
        Self { path }
    }

    pub fn is_null(&self) -> bool {
        self.path.is_empty()
    }

    pub fn get_path(&self) -> &[String] {
        &self.path
    }

    /// `Init(entry)` append path element.
    pub fn push(&mut self, entry: impl Into<String>) {
        self.path.push(entry.into());
    }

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
}
