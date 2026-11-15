//! `XCAFDoc_ViewTool` (`XCAFDoc_ViewTool.cxx`).

use super::document_tool::DocumentTool;
use super::graph_node::link_graph;
use super::guids::{
    VIEW_REF_GDT_GUID, VIEW_REF_GUID, VIEW_REF_NOTE_GUID, VIEW_REF_PLANE_GUID, VIEW_REF_SHAPE_GUID,
};
use super::label::{LabelId, XcafDocument};

pub const VIEW_TOOL_ID: &str = "efd213e4-6dfd-11d4-b9c8-0060b0ee281b";

/// Named view table entry.
#[derive(Debug, Clone, Default)]
pub struct ViewData {
    pub name: Option<String>,
    pub shape_links: Vec<usize>,
    pub gdt_links: Vec<usize>,
    pub plane_links: Vec<usize>,
    pub note_links: Vec<usize>,
    pub clipping_plane_links: Vec<usize>,
}

/// View section tool.
#[derive(Debug, Clone)]
pub struct ViewTool {
    pub base: usize,
    pub views: Vec<(usize, ViewData)>,
}

impl ViewTool {
    pub fn get_id() -> &'static str {
        VIEW_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::views_label(doc, access);
        Self {
            base,
            views: Vec::new(),
        }
    }

    pub fn base_label(&self) -> usize {
        self.base
    }

    /// `AddView` (`cxx`).
    pub fn add_view(&mut self, doc: &mut XcafDocument, name: Option<String>) -> usize {
        let lab = doc.new_child(self.base);
        if let Some(ref n) = name {
            doc.set_name(lab, n.clone());
        }
        if let Some(l) = doc.get_mut(lab) {
            l.alive = true;
            l.graph.guid = Some(VIEW_REF_GUID);
        }
        self.views.push((
            lab,
            ViewData {
                name,
                ..Default::default()
            },
        ));
        lab
    }

    pub fn get_view_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        doc.get(self.base)
            .map(|b| b.children.clone())
            .unwrap_or_default()
    }

    pub fn is_view(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).and_then(|l| l.parent) == Some(self.base)
    }

    pub fn set_view_name(&mut self, doc: &mut XcafDocument, view_l: usize, name: &str) {
        doc.set_name(view_l, name);
        if let Some((_, v)) = self.views.iter_mut().find(|(l, _)| *l == view_l) {
            v.name = Some(name.to_string());
        }
    }

    pub fn set_shapes_of_view(&mut self, doc: &mut XcafDocument, view_l: usize, shapes: &[usize]) {
        for &s in shapes {
            link_graph(&mut doc.labels, view_l, s, VIEW_REF_SHAPE_GUID);
        }
        if let Some((_, v)) = self.views.iter_mut().find(|(l, _)| *l == view_l) {
            v.shape_links = shapes.to_vec();
        }
    }

    pub fn set_gdt_of_view(&mut self, doc: &mut XcafDocument, view_l: usize, gdts: &[usize]) {
        for &g in gdts {
            link_graph(&mut doc.labels, view_l, g, VIEW_REF_GDT_GUID);
        }
        if let Some((_, v)) = self.views.iter_mut().find(|(l, _)| *l == view_l) {
            v.gdt_links = gdts.to_vec();
        }
    }

    pub fn set_planes_of_view(&mut self, doc: &mut XcafDocument, view_l: usize, planes: &[usize]) {
        for &p in planes {
            link_graph(&mut doc.labels, view_l, p, VIEW_REF_PLANE_GUID);
        }
        if let Some((_, v)) = self.views.iter_mut().find(|(l, _)| *l == view_l) {
            v.plane_links = planes.to_vec();
        }
    }

    pub fn set_notes_of_view(&mut self, doc: &mut XcafDocument, view_l: usize, notes: &[usize]) {
        for &n in notes {
            link_graph(&mut doc.labels, view_l, n, VIEW_REF_NOTE_GUID);
        }
        if let Some((_, v)) = self.views.iter_mut().find(|(l, _)| *l == view_l) {
            v.note_links = notes.to_vec();
        }
    }

    pub fn get_shapes_of_view(&self, view_l: usize) -> Vec<usize> {
        self.views
            .iter()
            .find(|(l, _)| *l == view_l)
            .map(|(_, v)| v.shape_links.clone())
            .unwrap_or_default()
    }

    pub fn remove_view(&mut self, doc: &mut XcafDocument, view_l: usize) {
        if let Some(l) = doc.get_mut(view_l) {
            l.forget_all();
        }
        self.views.retain(|(l, _)| *l != view_l);
    }

    pub fn find_view(&self, name: &str) -> LabelId {
        self.views
            .iter()
            .find(|(_, v)| v.name.as_deref() == Some(name))
            .map(|(l, _)| *l)
    }
}
