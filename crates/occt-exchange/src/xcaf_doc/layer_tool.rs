//! `XCAFDoc_LayerTool` (`XCAFDoc_LayerTool.cxx`).

use occt_topo::shape::TopoShape;

use super::document_tool::DocumentTool;
use super::graph_node::{link_graph, unlink_graph};
use super::guids::{LAYER_REF_GUID, LAYER_TOOL_ID};
use super::label::{LabelId, XcafDocument};
use super::shape_tool::ShapeTool;

/// Layer table tool.
#[derive(Debug, Clone)]
pub struct LayerTool {
    pub base: usize,
}

impl LayerTool {
    pub fn get_id() -> &'static str {
        LAYER_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::layers_label(doc, access);
        Self { base }
    }

    pub fn base_label(&self) -> usize {
        self.base
    }

    /// `IsLayer` (`cxx:82-86`).
    pub fn is_layer(&self, doc: &XcafDocument, lab: usize) -> bool {
        self.get_layer(doc, lab).is_some()
    }

    /// `GetLayer` (`cxx:90-110`): name of a layer-table child.
    pub fn get_layer(&self, doc: &XcafDocument, lab: usize) -> Option<String> {
        let l = doc.get(lab)?;
        if l.parent != Some(self.base) {
            return None;
        }
        l.name.clone()
    }

    /// `FindLayer` (`cxx` FindLayer by name).
    pub fn find_layer(&self, doc: &XcafDocument, name: &str) -> LabelId {
        let Some(base) = doc.get(self.base) else {
            return None;
        };
        for &c in &base.children {
            if doc.name(c) == Some(name) {
                return Some(c);
            }
        }
        None
    }

    /// `AddLayer` (`cxx` AddLayer).
    pub fn add_layer(&self, doc: &mut XcafDocument, name: &str) -> usize {
        if let Some(existing) = self.find_layer(doc, name) {
            return existing;
        }
        let lab = doc.new_child(self.base);
        doc.set_name(lab, name);
        if let Some(l) = doc.get_mut(lab) {
            l.graph.guid = Some(LAYER_REF_GUID);
            l.alive = true;
        }
        lab
    }

    /// `RemoveLayer` (`cxx`).
    pub fn remove_layer(&self, doc: &mut XcafDocument, lab: usize) {
        let users = doc
            .get(lab)
            .map(|l| l.layer_users.clone())
            .unwrap_or_default();
        for u in users {
            unlink_graph(&mut doc.labels, lab, u);
            if let Some(ul) = doc.get_mut(u) {
                ul.layer_links.retain(|&x| x != lab);
            }
        }
        if let Some(l) = doc.get_mut(lab) {
            l.forget_all();
        }
    }

    /// `GetLayerLabels` (`cxx`).
    pub fn get_layer_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| self.is_layer(doc, c))
            .collect()
    }

    /// `SetLayer(L, layerL)` (`cxx` GraphNode link).
    pub fn set_layer(&self, doc: &mut XcafDocument, lab: usize, layer_l: usize) {
        link_graph(&mut doc.labels, layer_l, lab, LAYER_REF_GUID);
        if let Some(l) = doc.get_mut(lab) {
            if !l.layer_links.contains(&layer_l) {
                l.layer_links.push(layer_l);
            }
        }
        if let Some(layer) = doc.get_mut(layer_l) {
            if !layer.layer_users.contains(&lab) {
                layer.layer_users.push(lab);
            }
        }
    }

    pub fn set_layer_by_name(&self, doc: &mut XcafDocument, lab: usize, name: &str) {
        let layer_l = self.add_layer(doc, name);
        self.set_layer(doc, lab, layer_l);
    }

    /// `UnSetLayers` / `UnSetOneLayer`.
    pub fn unset_one_layer(&self, doc: &mut XcafDocument, lab: usize, layer_l: usize) {
        unlink_graph(&mut doc.labels, layer_l, lab);
        if let Some(l) = doc.get_mut(lab) {
            l.layer_links.retain(|&x| x != layer_l);
        }
        if let Some(layer) = doc.get_mut(layer_l) {
            layer.layer_users.retain(|&x| x != lab);
        }
    }

    pub fn unset_layers(&self, doc: &mut XcafDocument, lab: usize) {
        let layers = doc
            .get(lab)
            .map(|l| l.layer_links.clone())
            .unwrap_or_default();
        for layer_l in layers {
            self.unset_one_layer(doc, lab, layer_l);
        }
    }

    /// `IsSet` / `GetLayers`.
    pub fn is_set(&self, doc: &XcafDocument, lab: usize, layer_l: usize) -> bool {
        doc.get(lab)
            .map(|l| l.layer_links.contains(&layer_l))
            .unwrap_or(false)
    }

    pub fn get_layers(&self, doc: &XcafDocument, lab: usize) -> Vec<usize> {
        doc.get(lab)
            .map(|l| l.layer_links.clone())
            .unwrap_or_default()
    }

    pub fn get_shapes_of_layer(&self, doc: &XcafDocument, layer_l: usize) -> Vec<usize> {
        doc.get(layer_l)
            .map(|l| l.layer_users.clone())
            .unwrap_or_default()
    }

    /// Shape overloads via ShapeTool::Search.
    pub fn set_layer_on_shape(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        shape: &TopoShape,
        layer_l: usize,
    ) -> bool {
        let Some(lab) = shape_tool.search(doc, shape, true, true, true) else {
            return false;
        };
        self.set_layer(doc, lab, layer_l);
        true
    }
}
