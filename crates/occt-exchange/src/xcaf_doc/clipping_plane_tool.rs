//! `XCAFDoc_ClippingPlaneTool` (`XCAFDoc_ClippingPlaneTool.cxx`).

use occt_core::gp::{GpDir, GpPnt};

use super::document_tool::DocumentTool;
use super::label::{LabelId, XcafDocument};

pub const CLIPPING_PLANE_TOOL_ID: &str = "efd213ea-6dfd-11d4-b9c8-0060b0ee281b";

/// Clipping plane entry.
#[derive(Debug, Clone)]
pub struct ClippingPlane {
    pub name: Option<String>,
    pub origin: GpPnt,
    pub normal: GpDir,
    pub capping: bool,
}

/// Clipping-plane section tool.
#[derive(Debug, Clone)]
pub struct ClippingPlaneTool {
    pub base: usize,
    pub planes: Vec<(usize, ClippingPlane)>,
}

impl ClippingPlaneTool {
    pub fn get_id() -> &'static str {
        CLIPPING_PLANE_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::clipping_planes_label(doc, access);
        Self {
            base,
            planes: Vec::new(),
        }
    }

    pub fn add_clipping_plane(
        &mut self,
        doc: &mut XcafDocument,
        origin: GpPnt,
        normal: GpDir,
        name: Option<String>,
        capping: bool,
    ) -> usize {
        let lab = doc.new_child(self.base);
        if let Some(ref n) = name {
            doc.set_name(lab, n.clone());
        }
        if let Some(l) = doc.get_mut(lab) {
            l.alive = true;
        }
        self.planes.push((
            lab,
            ClippingPlane {
                name,
                origin,
                normal,
                capping,
            },
        ));
        lab
    }

    pub fn get_clipping_planes(&self) -> Vec<usize> {
        self.planes.iter().map(|(l, _)| *l).collect()
    }

    pub fn get_clipping_plane(&self, lab: usize) -> Option<&ClippingPlane> {
        self.planes.iter().find(|(l, _)| *l == lab).map(|(_, p)| p)
    }

    pub fn remove_clipping_plane(&mut self, doc: &mut XcafDocument, lab: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.forget_all();
        }
        self.planes.retain(|(l, _)| *l != lab);
    }

    pub fn find_clipping_plane(&self, name: &str) -> LabelId {
        self.planes
            .iter()
            .find(|(_, p)| p.name.as_deref() == Some(name))
            .map(|(l, _)| *l)
    }

    pub fn update_clipping_plane(
        &mut self,
        lab: usize,
        origin: GpPnt,
        normal: GpDir,
        capping: bool,
    ) -> bool {
        if let Some((_, p)) = self.planes.iter_mut().find(|(l, _)| *l == lab) {
            p.origin = origin;
            p.normal = normal;
            p.capping = capping;
            true
        } else {
            false
        }
    }
}
