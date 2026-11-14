//! Supplement attachments during Populate (`attachNonCore` / `attachSupplement`).

use crate::abs::{Orientation, ShapeType};
use crate::shape::TopoShape;

use super::super::layer_topo_supplement::{
    container_supplement_kind, AttachmentKind, LayerTopoSupplement,
};
use super::super::node_id::{NodeId, NodeKind};
use super::{raw_children, BuildContext};

/// `attachNonCoreContainerChild` (`cxx:741-754`).
pub(super) fn attach_non_core_container_child(
    build: &mut BuildContext<'_>,
    owner: NodeId,
    owner_type: ShapeType,
    child: &TopoShape,
) -> bool {
    build
        .supplement
        .add_attachment(owner, container_supplement_kind(owner_type), child)
        != 0
}

/// `extractEdgeSupplementAttachments` (`cxx:89-138`).
fn extract_edge_supplement_attachments(
    supplement: &mut LayerTopoSupplement,
    owner: NodeId,
    owner_shape: &TopoShape,
) {
    let children = raw_children(owner_shape);
    let mut last_forward_idx = 0usize;
    let mut last_reversed_idx = 0usize;
    let mut has_forward = false;
    let mut has_reversed = false;
    for (idx, child) in children.iter().enumerate() {
        if child.shape_type() == ShapeType::Vertex {
            match child.orientation() {
                Orientation::Forward => {
                    last_forward_idx = idx;
                    has_forward = true;
                }
                Orientation::Reversed => {
                    last_reversed_idx = idx;
                    has_reversed = true;
                }
                _ => {}
            }
        }
    }
    for (idx, child) in children.iter().enumerate() {
        if child.shape_type() != ShapeType::Vertex {
            let _ = supplement.add_attachment(
                owner,
                AttachmentKind::GenericSupplementShape,
                child,
            );
            continue;
        }
        let is_boundary_forward = has_forward
            && child.orientation() == Orientation::Forward
            && idx == last_forward_idx;
        let is_boundary_reversed = has_reversed
            && child.orientation() == Orientation::Reversed
            && idx == last_reversed_idx;
        if !is_boundary_forward && !is_boundary_reversed {
            let _ = supplement.add_attachment(
                owner,
                AttachmentKind::EdgeInternalVertex,
                child,
            );
        }
    }
}

/// `extractOwnerSupplementAttachments` / `attachSupplement` (`cxx:140-179`).
pub(super) fn attach_supplement(
    build: &mut BuildContext<'_>,
    owner: NodeId,
    owner_shape: &TopoShape,
) {
    match owner.kind {
        NodeKind::Edge => {
            extract_edge_supplement_attachments(build.supplement, owner, owner_shape);
        }
        NodeKind::Face => {
            for child in raw_children(owner_shape) {
                if child.shape_type() == ShapeType::Wire {
                    continue;
                }
                let kind = if child.shape_type() == ShapeType::Vertex {
                    AttachmentKind::FaceDirectVertex
                } else {
                    AttachmentKind::GenericSupplementShape
                };
                let _ = build.supplement.add_attachment(owner, kind, &child);
            }
        }
        _ => {}
    }
}
