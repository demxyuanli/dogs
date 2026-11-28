//! ShapeTool SHUO graph helpers (`XCAFDoc_ShapeTool.cxx:1497-1980`).

use occt_topo::shape::TopoShape;

use super::super::graph_node::{link_graph, unlink_graph};
use super::super::guids::SHUO_REF_GUID;
use super::super::label::{LabelId, XcafDocument};
use super::ShapeTool;

impl ShapeTool {
    /// `GetSHUO` (`cxx:1497-1501`): GraphNode on the label with SHUO GUID.
    pub fn get_shuo(&self, doc: &XcafDocument, shuo_label: usize) -> bool {
        doc.get(shuo_label)
            .map(|l| l.graph.guid == Some(SHUO_REF_GUID) && !l.graph.is_empty())
            .unwrap_or(false)
    }

    /// `GetAllComponentSHUO` (`cxx:1505-1520`).
    pub fn get_all_component_shuo(&self, doc: &XcafDocument, comp_label: usize) -> Vec<usize> {
        let Some(l) = doc.get(comp_label) else {
            return Vec::new();
        };
        l.children
            .iter()
            .copied()
            .filter(|&c| self.get_shuo(doc, c))
            .collect()
    }

    /// `SetSHUO` (`cxx:1524-1575`): build a SHUO chain across component labels.
    pub fn set_shuo(&mut self, doc: &mut XcafDocument, labels: &[usize]) -> LabelId {
        if labels.len() < 2 {
            return None;
        }
        // Create SHUO attribute labels chained by GraphNode fathers/children.
        let mut prev: Option<usize> = None;
        let mut first = None;
        for &lab in labels {
            let shuo_l = doc.new_child(lab);
            if let Some(l) = doc.get_mut(shuo_l) {
                l.graph.guid = Some(SHUO_REF_GUID);
                l.alive = true;
            }
            if let Some(p) = prev {
                link_graph(&mut doc.labels, p, shuo_l, SHUO_REF_GUID);
            }
            if first.is_none() {
                first = Some(shuo_l);
            }
            prev = Some(shuo_l);
        }
        first
    }

    /// `GetSHUOUpperUsage` (`cxx:1579-1594`).
    pub fn get_shuo_upper_usage(&self, doc: &XcafDocument, next_usage: usize) -> Vec<usize> {
        doc.get(next_usage)
            .map(|l| l.graph.fathers.clone())
            .unwrap_or_default()
    }

    /// `GetSHUONextUsage` (`cxx:1598-1612`).
    pub fn get_shuo_next_usage(&self, doc: &XcafDocument, upper: usize) -> Vec<usize> {
        doc.get(upper)
            .map(|l| l.graph.children.clone())
            .unwrap_or_default()
    }

    /// `RemoveSHUO` (`cxx:1616-1625`).
    pub fn remove_shuo(&mut self, doc: &mut XcafDocument, lab: usize) -> bool {
        let fathers = doc.get(lab).map(|l| l.graph.fathers.clone()).unwrap_or_default();
        let children = doc
            .get(lab)
            .map(|l| l.graph.children.clone())
            .unwrap_or_default();
        for f in fathers {
            unlink_graph(&mut doc.labels, f, lab);
        }
        for c in children {
            unlink_graph(&mut doc.labels, lab, c);
        }
        if let Some(l) = doc.get_mut(lab) {
            l.forget_all();
        }
        true
    }

    /// `FindSHUO` (`cxx:1936-1980`).
    pub fn find_shuo(&self, doc: &XcafDocument, labels: &[usize]) -> LabelId {
        if labels.is_empty() {
            return None;
        }
        let candidates = self.get_all_component_shuo(doc, labels[0]);
        for cand in candidates {
            let mut ok = true;
            let mut cur = cand;
            for &lab in labels.iter().skip(1) {
                let nexts = self.get_shuo_next_usage(doc, cur);
                let Some(n) = nexts.into_iter().find(|&n| {
                    doc.get(n).and_then(|l| l.parent) == Some(lab)
                }) else {
                    ok = false;
                    break;
                };
                cur = n;
            }
            if ok {
                return Some(cand);
            }
        }
        None
    }

    /// `GetSHUOInstance` (`cxx:1800-1868`): resolve the terminal component in
    /// the SHUO chain and compose the locations of every component on its path.
    pub fn get_shuo_instance(&self, doc: &XcafDocument, shuo_label: usize) -> Option<TopoShape> {
        let mut chain = Vec::new();
        let mut current = shuo_label;
        loop {
            let data = doc.get(current)?;
            let component = data.parent?;
            chain.push(component);
            let Some(parent_shuo) = data.graph.fathers.first().copied() else { break };
            current = parent_shuo;
        }
        chain.reverse();
        let terminal = *chain.last()?;
        let definition = self.get_referred_shape(doc, terminal)?;
        let mut instance = self.get_shape(doc, definition)?;
        let mut location = occt_core::toploc::TopLocLocation::identity();
        for component in chain {
            location = location.multiplied(&self.get_location(doc, component));
        }
        instance.move_location(&location);
        Some(instance)
    }
}
