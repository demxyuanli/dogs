//! `XCAFDoc_GraphNode` link storage (`XCAFDoc_GraphNode.cxx`).
//!
//! Full TDF attribute Restore/Paste/DumpJson is UNPORTED (no TDF framework).
//! Father / child sequences used by SHUO, Layer, and GDT links are kept here.

use super::label::LabelId;

/// Oriented multi-parent / multi-child graph edges on one label.
#[derive(Debug, Clone, Default)]
pub struct GraphNodeLinks {
    /// Fathers (`XCAFDoc_GraphNode::Father` sequence).
    pub fathers: Vec<usize>,
    /// Children (`XCAFDoc_GraphNode::Child` sequence).
    pub children: Vec<usize>,
    /// GUID identity this GraphNode was created with (layer / SHUO / GDT, ...).
    pub guid: Option<&'static str>,
}

impl GraphNodeLinks {
    pub fn is_empty(&self) -> bool {
        self.fathers.is_empty() && self.children.is_empty()
    }

    /// `SetFather` / append father if missing (`cxx` Append path).
    pub fn append_father(&mut self, father: usize) {
        if !self.fathers.contains(&father) {
            self.fathers.push(father);
        }
    }

    pub fn append_child(&mut self, child: usize) {
        if !self.children.contains(&child) {
            self.children.push(child);
        }
    }

    pub fn remove_father(&mut self, father: usize) {
        self.fathers.retain(|&f| f != father);
    }

    pub fn remove_child(&mut self, child: usize) {
        self.children.retain(|&c| c != child);
    }

    pub fn first_father(&self) -> LabelId {
        self.fathers.first().copied()
    }

    pub fn nb_fathers(&self) -> usize {
        self.fathers.len()
    }

    pub fn nb_children(&self) -> usize {
        self.children.len()
    }
}

/// Bidirectional link helper used by Layer / SHUO / Note tools.
pub fn link_graph(
    labels: &mut [super::label::LabelData],
    father: usize,
    child: usize,
    guid: &'static str,
) {
    if let Some(f) = labels.get_mut(father) {
        f.graph.guid = Some(guid);
        f.graph.append_child(child);
    }
    if let Some(c) = labels.get_mut(child) {
        c.graph.guid = Some(guid);
        c.graph.append_father(father);
    }
}

pub fn unlink_graph(labels: &mut [super::label::LabelData], father: usize, child: usize) {
    if let Some(f) = labels.get_mut(father) {
        f.graph.remove_child(child);
    }
    if let Some(c) = labels.get_mut(child) {
        c.graph.remove_father(father);
    }
}
