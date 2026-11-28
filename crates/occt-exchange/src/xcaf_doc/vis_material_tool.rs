//! `XCAFDoc_VisMaterialTool` (`XCAFDoc_VisMaterialTool.cxx`).

use crate::xcaf_doc_vis_material::XcafDocVisMaterial;

use super::document_tool::DocumentTool;
use super::label::{LabelId, XcafDocument};

#[derive(Debug, Clone)]
pub struct VisMaterialTool {
    pub base: usize,
}

impl VisMaterialTool {
    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        Self { base: DocumentTool::vis_material_label(doc, access) }
    }

    pub fn is_material(&self, doc: &XcafDocument, label: usize) -> bool {
        doc.get(label).and_then(|l| l.vis_material_attr.as_ref()).is_some()
    }

    pub fn get_material_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        doc.get(self.base).map(|l| l.children.iter().copied().filter(|&c| self.is_material(doc, c)).collect()).unwrap_or_default()
    }

    pub fn add_material(&self, doc: &mut XcafDocument, mut material: XcafDocVisMaterial, name: Option<&str>) -> usize {
        let label = doc.new_child(self.base);
        material.set_label_name(name.map(str::to_string));
        if let Some(l) = doc.get_mut(label) { l.vis_material_attr = Some(material); }
        if let Some(name) = name { doc.set_name(label, name); }
        label
    }

    /// `SetShapeMaterial` — bind a shape label to a material-table label.
    pub fn set_shape_material(&self, doc: &mut XcafDocument, shape: usize, material: usize) {
        if let Some(l) = doc.get_mut(shape) { l.vis_material_link = Some(material); }
        if let Some(l) = doc.get_mut(material) { if !l.vis_material_users.contains(&shape) { l.vis_material_users.push(shape); } }
    }

    pub fn get_shape_material(&self, doc: &XcafDocument, shape: usize) -> Option<XcafDocVisMaterial> {
        let mat = doc.get(shape)?.vis_material_link?;
        doc.get(mat)?.vis_material_attr.clone()
    }

    pub fn material_link_of(&self, doc: &XcafDocument, shape: usize) -> LabelId {
        doc.get(shape).and_then(|l| l.vis_material_link)
    }
}
