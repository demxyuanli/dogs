//! `BRepGraph_LayerTopoSupplement` — runtime supplemental TopoDS attachments.
//!
//! Source: `BRepGraph_LayerTopoSupplement.hxx` / `.cxx` (AddAttachment path).
//! Reconstruct replays attachments via `replay_supplement_attachments`.

use std::collections::HashMap;

use crate::shape::TopoShape;

use super::copy_remap::CopyRemap;
use super::layer::{Layer, LAYER_TOPO_SUPPLEMENT_ID};
use super::layer_lock::OwnerId;
use super::node_id::{NodeId, NodeKind};

/// `BRepGraph_LayerTopoSupplement::AttachmentKind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AttachmentKind {
    VertexSupplementShape,
    EdgeInternalVertex,
    FaceDirectVertex,
    SolidAuxShape,
    ShellAuxShape,
    CompSolidAuxShape,
    CompoundAuxShape,
    GenericSupplementShape,
}

/// `BRepGraph_LayerTopoSupplement::Entry`.
#[derive(Clone)]
pub struct SupplementEntry {
    pub base_owner: NodeId,
    pub local_uid: u64,
    pub kind: AttachmentKind,
    pub shape: TopoShape,
}

/// Runtime-only storage for supplemental TopoDS fragments.
#[derive(Clone)]
pub struct LayerTopoSupplement {
    entries: HashMap<u64, SupplementEntry>,
    owner_to_uids: HashMap<NodeId, Vec<u64>>,
    next_uid: u64,
}

impl Default for LayerTopoSupplement {
    fn default() -> Self {
        Self::new()
    }
}

impl LayerTopoSupplement {
    pub fn new() -> Self {
        Self {
            entries: HashMap::new(),
            owner_to_uids: HashMap::new(),
            next_uid: 1,
        }
    }

    pub fn clear(&mut self) {
        self.entries.clear();
        self.owner_to_uids.clear();
        self.next_uid = 1;
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn nb_attachments(&self) -> usize {
        self.entries.len()
    }

    /// `FindByUid`.
    pub fn find_by_uid(&self, uid: u64) -> Option<&SupplementEntry> {
        self.entries.get(&uid)
    }

    /// `AttachedTo`.
    pub fn attached_to(&self, owner: NodeId) -> &[u64] {
        self.owner_to_uids
            .get(&owner)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    /// `AddAttachment` (`cxx:118-128`) — returns 0 on rejection.
    pub fn add_attachment(
        &mut self,
        owner: NodeId,
        kind: AttachmentKind,
        shape: &TopoShape,
    ) -> u64 {
        let uid = self.next_uid;
        if !self.add_attachment_with_uid(owner, uid, kind, shape) {
            return 0;
        }
        uid
    }

    /// `AddAttachmentWithUid` (`cxx:132-173`).
    pub fn add_attachment_with_uid(
        &mut self,
        owner: NodeId,
        uid: u64,
        kind: AttachmentKind,
        shape: &TopoShape,
    ) -> bool {
        if !owner.is_valid()
            || !is_supported_owner_kind(owner.kind)
            || shape.is_null()
            || !is_attachment_kind_compatible(owner.kind, kind)
            || uid == 0
            || self.entries.contains_key(&uid)
        {
            return false;
        }
        let entry = SupplementEntry {
            base_owner: owner,
            local_uid: uid,
            kind,
            shape: shape.clone(),
        };
        self.entries.insert(uid, entry);
        self.owner_to_uids.entry(owner).or_default().push(uid);
        if uid >= self.next_uid {
            self.next_uid = uid + 1;
        }
        true
    }

    /// `RemoveAttachment` (`cxx:177-215`).
    pub fn remove_attachment(&mut self, uid: u64) -> bool {
        let Some(entry) = self.entries.remove(&uid) else {
            return false;
        };
        if let Some(list) = self.owner_to_uids.get_mut(&entry.base_owner) {
            if let Some(pos) = list.iter().position(|u| *u == uid) {
                list.remove(pos);
            }
            if list.is_empty() {
                self.owner_to_uids.remove(&entry.base_owner);
            }
        }
        true
    }

    /// Typed `CopyTo` (`LayerTopoSupplement.cxx:312-351`).
    pub fn copy_to(&self, copy: &mut CopyRemap<'_>, target: &mut LayerTopoSupplement) {
        if self.entries.is_empty() {
            return;
        }
        // OCCT walks DataMap order (`cxx:324-327`); HashMap order is equivalent.
        let source_entries: Vec<SupplementEntry> = self.entries.values().cloned().collect();
        for entry in source_entries {
            let target_item =
                copy.target_item(super::item_id::ItemId::from_node(entry.base_owner));
            if !target_item.is_node() {
                continue;
            }
            let target_owner = target_item.node_id();
            if !target_owner.is_valid() {
                continue;
            }
            let has_uid_collision = target.entries.contains_key(&entry.local_uid);
            let was_added = if has_uid_collision {
                target.add_attachment(target_owner, entry.kind, &entry.shape) != 0
            } else {
                target.add_attachment_with_uid(
                    target_owner,
                    entry.local_uid,
                    entry.kind,
                    &entry.shape,
                )
            };
            debug_assert!(
                was_added,
                "LayerTopoSupplement::CopyTo: failed to copy attachment"
            );
            let _ = was_added;
        }
    }
}

fn is_supported_owner_kind(kind: NodeKind) -> bool {
    matches!(
        kind,
        NodeKind::Vertex
            | NodeKind::Edge
            | NodeKind::Face
            | NodeKind::Shell
            | NodeKind::Solid
            | NodeKind::CompSolid
            | NodeKind::Compound
    )
}

fn is_attachment_kind_compatible(owner_kind: NodeKind, kind: AttachmentKind) -> bool {
    match kind {
        AttachmentKind::GenericSupplementShape => is_supported_owner_kind(owner_kind),
        AttachmentKind::VertexSupplementShape => owner_kind == NodeKind::Vertex,
        AttachmentKind::EdgeInternalVertex => owner_kind == NodeKind::Edge,
        AttachmentKind::FaceDirectVertex => owner_kind == NodeKind::Face,
        AttachmentKind::SolidAuxShape => owner_kind == NodeKind::Solid,
        AttachmentKind::ShellAuxShape => owner_kind == NodeKind::Shell,
        AttachmentKind::CompSolidAuxShape => owner_kind == NodeKind::CompSolid,
        AttachmentKind::CompoundAuxShape => owner_kind == NodeKind::Compound,
    }
}

/// `containerSupplementKind` (`Populate.cxx:415-431`).
pub fn container_supplement_kind(owner_type: crate::abs::ShapeType) -> AttachmentKind {
    use crate::abs::ShapeType;
    match owner_type {
        ShapeType::Compound => AttachmentKind::CompoundAuxShape,
        ShapeType::CompSolid => AttachmentKind::CompSolidAuxShape,
        ShapeType::Solid => AttachmentKind::SolidAuxShape,
        ShapeType::Shell => AttachmentKind::ShellAuxShape,
        _ => AttachmentKind::GenericSupplementShape,
    }
}

impl Layer for LayerTopoSupplement {
    fn id(&self) -> OwnerId {
        LAYER_TOPO_SUPPLEMENT_ID
    }

    fn name(&self) -> &str {
        "TopoSupplement"
    }

    fn clear(&mut self) {
        LayerTopoSupplement::clear(self);
    }

    fn invalidate_all(&mut self) {}

    fn copy_to(&self, copy: &mut CopyRemap<'_>) {
        // `LayerTopoSupplement.cxx:312-351` — Ensure on target then typed remap.
        if self.entries.is_empty() {
            return;
        }
        let mut target = LayerTopoSupplement::new();
        LayerTopoSupplement::copy_to(self, copy, &mut target);
        *copy.target_graph().layer_topo_supplement_mut() = target;
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Layer> {
        Box::new(self.clone())
    }
}
