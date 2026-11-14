//! `BRepGraph_UsagePath` — ordered root-to-entity traversal identity.
//!
//! Source: `BRepGraph_UsagePath.hxx` / `.cxx`.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

use super::node_id::NodeId;
use super::ref_id::RefId;

/// `BRepGraph_UsagePath::Step` (`hxx:55-68`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct UsagePathStep {
    pub node: NodeId,
    pub ref_id: RefId,
    pub step_index: i32,
}

impl Default for UsagePathStep {
    fn default() -> Self {
        Self {
            node: NodeId::default(),
            ref_id: RefId::default(),
            step_index: -1,
        }
    }
}

/// `BRepGraph_UsagePath` (`hxx:49-110`).
#[derive(Debug, Clone, Default)]
pub struct UsagePath {
    steps: Vec<UsagePathStep>,
}

impl UsagePath {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            steps: Vec::with_capacity(capacity),
        }
    }

    pub fn size(&self) -> usize {
        self.steps.len()
    }

    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    pub fn value(&self, idx: usize) -> UsagePathStep {
        self.steps[idx]
    }

    pub fn first(&self) -> UsagePathStep {
        self.steps[0]
    }

    pub fn last(&self) -> UsagePathStep {
        self.steps[self.steps.len() - 1]
    }

    pub fn append(&mut self, step: UsagePathStep) {
        self.steps.push(step);
    }

    pub fn insert_before(&mut self, idx: usize, step: UsagePathStep) {
        self.steps.insert(idx, step);
    }

    pub fn clear(&mut self) {
        self.steps.clear();
    }

    /// `IsEqual` (`cxx:18-32`).
    pub fn is_equal(&self, other: &Self) -> bool {
        self.steps == other.steps
    }

    /// `HashCode` (`cxx:36-61`).
    pub fn hash_code(&self) -> u64 {
        let size = self.steps.len();
        let mut h = DefaultHasher::new();
        size.hash(&mut h);
        if size == 0 {
            return h.finish();
        }
        let first = self.first();
        first.node.hash(&mut h);
        first.ref_id.hash(&mut h);
        first.step_index.hash(&mut h);
        if size == 1 {
            return h.finish();
        }
        let last = self.last();
        last.node.hash(&mut h);
        last.ref_id.hash(&mut h);
        last.step_index.hash(&mut h);
        h.finish()
    }

    pub fn steps(&self) -> &[UsagePathStep] {
        &self.steps
    }
}

impl PartialEq for UsagePath {
    fn eq(&self, other: &Self) -> bool {
        self.is_equal(other)
    }
}

impl Eq for UsagePath {}

impl Hash for UsagePath {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.hash_code().hash(state);
    }
}
