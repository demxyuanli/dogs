//! Structure / ownership / cycle / isolation checks for BRepGraph_Validate.

use std::collections::HashSet;

use super::super::editor::BoundaryIssue;
use super::super::graph::BRepGraph;
use super::super::node_id::{NodeId, NodeKind};
use super::super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    WireId,
};
use super::{push_error, ValidateIssue};

/// Ref ownership matrix (`Validate.cxx:1635-1897`).
pub(crate) fn check_ref_ownership(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    let append_owner = |issues: &mut Vec<ValidateIssue>, node: NodeId, count: u32, kind: &str| {
        if count == 0 {
            push_error(
                issues,
                node,
                format!("Orphan {kind}: no live parent owns it"),
            );
        } else if count > 1 {
            push_error(
                issues,
                node,
                format!("Shared {kind}: more than one live parent slot owns it"),
            );
        }
    };

    for i in 0..storage.nb_child_refs() {
        let ref_id = ChildRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for c in 0..storage.nb(NodeKind::Compound) {
            let compound = CompoundId::new(c);
            if storage.is_node_removed(compound.to_node_id()) {
                continue;
            }
            owners += storage
                .compound_relations(compound)
                .child_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage.child_ref(ref_id).child_node_id,
            owners,
            "ChildRef",
        );
    }

    for i in 0..storage.nb_solid_refs() {
        let ref_id = SolidRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for c in 0..storage.nb(NodeKind::CompSolid) {
            let cs = CompSolidId::new(c);
            if storage.is_node_removed(cs.to_node_id()) {
                continue;
            }
            owners += storage
                .compsolid_relations(cs)
                .solid_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage.solid_ref(ref_id).child_solid_id.to_node_id(),
            owners,
            "SolidRef",
        );
    }

    for i in 0..storage.nb_shell_refs() {
        let ref_id = ShellRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for s in 0..storage.nb(NodeKind::Solid) {
            let solid = SolidId::new(s);
            if storage.is_node_removed(solid.to_node_id()) {
                continue;
            }
            owners += storage
                .solid_relations(solid)
                .shell_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage.shell_ref(ref_id).child_shell_id.to_node_id(),
            owners,
            "ShellRef",
        );
    }

    for i in 0..storage.nb_face_refs() {
        let ref_id = FaceRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for s in 0..storage.nb(NodeKind::Shell) {
            let shell = ShellId::new(s);
            if storage.is_node_removed(shell.to_node_id()) {
                continue;
            }
            owners += storage
                .shell_relations(shell)
                .face_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage.face_ref(ref_id).child_face_id.to_node_id(),
            owners,
            "FaceRef",
        );
    }

    for i in 0..storage.nb_wire_refs() {
        let ref_id = WireRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for f in 0..storage.nb(NodeKind::Face) {
            let face = FaceId::new(f);
            if storage.is_node_removed(face.to_node_id()) {
                continue;
            }
            owners += storage
                .face_relations(face)
                .wire_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage.wire_ref(ref_id).child_wire_id.to_node_id(),
            owners,
            "WireRef",
        );
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        if storage.is_node_removed(coedge_id.to_node_id()) {
            continue;
        }
        let wire_id = storage.coedge(coedge_id).parent_wire_id;
        let has_live = wire_id.is_valid_in(storage.nb(NodeKind::Wire))
            && !storage.is_node_removed(wire_id.to_node_id());
        if !has_live {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "Orphan CoEdge: not owned by any live Wire",
            );
        }
    }

    for i in 0..storage.nb_vertex_refs() {
        let ref_id = VertexRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for e in 0..storage.nb(NodeKind::Edge) {
            let edge_id = EdgeId::new(e);
            if storage.is_node_removed(edge_id.to_node_id()) {
                continue;
            }
            let edge = storage.edge(edge_id);
            if edge.start_vertex_ref_id == ref_id {
                owners += 1;
            }
            if edge.end_vertex_ref_id == ref_id {
                owners += 1;
            }
        }
        append_owner(
            issues,
            storage.vertex_ref(ref_id).child_vertex_id.to_node_id(),
            owners,
            "VertexRef",
        );
    }

    for i in 0..storage.nb_occurrence_refs() {
        let ref_id = OccurrenceRefId::new(i);
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let mut owners = 0u32;
        for p in 0..storage.nb(NodeKind::Product) {
            let product = ProductId::new(p);
            if storage.is_node_removed(product.to_node_id()) {
                continue;
            }
            owners += storage
                .product_relations(product)
                .occurrence_ref_ids
                .iter()
                .filter(|r| **r == ref_id)
                .count() as u32;
        }
        append_owner(
            issues,
            storage
                .occurrence_ref(ref_id)
                .child_occurrence_id
                .to_node_id(),
            owners,
            "OccurrenceRef",
        );
    }

    for i in 0..storage.nb(NodeKind::Occurrence) {
        let occ_id = OccurrenceId::new(i);
        if storage.is_node_removed(occ_id.to_node_id()) {
            continue;
        }
        let mut owners = 0u32;
        for r in 0..storage.nb_occurrence_refs() {
            let ref_id = OccurrenceRefId::new(r);
            if storage.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            if storage.occurrence_ref(ref_id).child_occurrence_id == occ_id {
                owners += 1;
            }
        }
        append_owner(issues, occ_id.to_node_id(), owners, "OccurrenceDef");
    }
}

/// Assembly DAG cycle detection (`Validate.cxx:1463-1551`).
pub(crate) fn check_assembly_dag_cycles(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Product) {
        let prod_id = ProductId::new(i);
        if storage.is_node_removed(prod_id.to_node_id()) {
            continue;
        }
        let mut visited = HashSet::new();
        let mut queue = Vec::new();
        let mut head = 0usize;
        let mut direct_self = false;

        for &ref_id in &storage.product_relations(prod_id).occurrence_ref_ids {
            if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if !occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                || storage.is_node_removed(occ_id.to_node_id())
            {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if child.kind != NodeKind::Product
                || !child.is_valid_in(storage.nb(NodeKind::Product))
            {
                continue;
            }
            let child_prod = ProductId::new(child.index);
            if child_prod == prod_id {
                push_error(
                    issues,
                    prod_id.to_node_id(),
                    "Assembly cycle: Product directly references itself via occurrence",
                );
                direct_self = true;
                break;
            }
            if visited.insert(child_prod) {
                queue.push(child_prod);
            }
        }
        if direct_self {
            continue;
        }

        let mut cycle_found = false;
        while head < queue.len() && !cycle_found {
            let child_prod = queue[head];
            head += 1;
            if storage.is_node_removed(child_prod.to_node_id()) {
                continue;
            }
            for &ref_id in &storage.product_relations(child_prod).occurrence_ref_ids {
                if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
                if !occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                    || storage.is_node_removed(occ_id.to_node_id())
                {
                    continue;
                }
                let child = storage.occurrence(occ_id).child_node_id;
                if child.kind != NodeKind::Product
                    || !child.is_valid_in(storage.nb(NodeKind::Product))
                {
                    continue;
                }
                let desc = ProductId::new(child.index);
                if desc == prod_id {
                    push_error(
                        issues,
                        prod_id.to_node_id(),
                        "Assembly cycle: Product reaches itself through occurrence chain",
                    );
                    cycle_found = true;
                    break;
                }
                if visited.insert(desc) {
                    queue.push(desc);
                }
            }
        }
    }
}

/// Compound structural cycle detection (`Validate.cxx:1553-1633`).
pub(crate) fn check_compound_cycles(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Compound) {
        let root = CompoundId::new(i);
        if storage.is_node_removed(root.to_node_id()) {
            continue;
        }
        let mut visited = HashSet::new();
        let mut queue = Vec::new();
        let mut head = 0usize;
        let mut direct_self = false;

        for &ref_id in &storage.compound_relations(root).child_ref_ids {
            if !ref_id.is_valid_in(storage.nb_child_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let child = storage.child_ref(ref_id).child_node_id;
            if child.kind != NodeKind::Compound
                || !child.is_valid()
                || !child.is_valid_in(storage.nb(NodeKind::Compound))
            {
                continue;
            }
            let child_comp = CompoundId::new(child.index);
            if child_comp == root {
                push_error(
                    issues,
                    root.to_node_id(),
                    "Compound cycle: Compound directly references itself via ChildRef",
                );
                direct_self = true;
                break;
            }
            if visited.insert(child_comp) {
                queue.push(child_comp);
            }
        }
        if direct_self {
            continue;
        }

        let mut cycle_found = false;
        while head < queue.len() && !cycle_found {
            let child_comp = queue[head];
            head += 1;
            if storage.is_node_removed(child_comp.to_node_id()) {
                continue;
            }
            for &ref_id in &storage.compound_relations(child_comp).child_ref_ids {
                if !ref_id.is_valid_in(storage.nb_child_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.child_ref(ref_id).child_node_id;
                if child.kind != NodeKind::Compound
                    || !child.is_valid()
                    || !child.is_valid_in(storage.nb(NodeKind::Compound))
                {
                    continue;
                }
                let desc = CompoundId::new(child.index);
                if desc == root {
                    push_error(
                        issues,
                        root.to_node_id(),
                        "Compound cycle: Compound reaches itself through ChildRef chain",
                    );
                    cycle_found = true;
                    break;
                }
                if visited.insert(desc) {
                    queue.push(desc);
                }
            }
        }
    }
}

/// UID integrity (`Validate.cxx:1414-1460`) — active nodes must round-trip.
pub(crate) fn check_uid_integrity(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    let uids = graph.uids();
    let check_kind = |kind: NodeKind, issues: &mut Vec<ValidateIssue>| {
        for i in 0..storage.nb(kind) {
            let node = NodeId::new(kind, i);
            if storage.is_node_removed(node) {
                continue;
            }
            let uid = uids.of_node(node);
            if !uid.is_valid() {
                push_error(
                    issues,
                    node,
                    "Node has missing or invalid UID in deep audit",
                );
                continue;
            }
            if !uids.has(uid) {
                push_error(
                    issues,
                    node,
                    "Node UID is not present in UIDs view for this generation",
                );
                continue;
            }
            if uids.node_id_from(uid) != node {
                push_error(
                    issues,
                    node,
                    "Node UID does not round-trip to originating NodeId",
                );
            }
        }
    };
    check_kind(NodeKind::Vertex, issues);
    check_kind(NodeKind::Edge, issues);
    check_kind(NodeKind::CoEdge, issues);
    check_kind(NodeKind::Wire, issues);
    check_kind(NodeKind::Face, issues);
    check_kind(NodeKind::Shell, issues);
    check_kind(NodeKind::Solid, issues);
    check_kind(NodeKind::Compound, issues);
    check_kind(NodeKind::CompSolid, issues);
    check_kind(NodeKind::Product, issues);
    check_kind(NodeKind::Occurrence, issues);
}

pub(crate) fn append_mutation_boundary_issues(
    boundary_issues: &[BoundaryIssue],
    issues: &mut Vec<ValidateIssue>,
) {
    for issue in boundary_issues {
        push_error(issues, issue.node_id, issue.description.clone());
    }
}

pub(crate) fn is_entity_removed(graph: &BRepGraph, id: NodeId) -> bool {
    id.is_valid() && graph.storage().is_node_removed(id)
}

/// `checkRemovedNodeIsolation` (`Validate.cxx:1016-1093`).
pub(crate) fn check_removed_node_isolation(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();

    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        if storage.is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        let edge = storage.edge(edge_id);
        if edge.start_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.start_vertex_ref_id);
            let start = vref.child_vertex_id.to_node_id();
            if start.is_valid() && is_entity_removed(graph, start) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "Non-removed EdgeDef references removed StartVertexEntity",
                );
            }
        }
        if edge.end_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.end_vertex_ref_id);
            let end = vref.child_vertex_id.to_node_id();
            if end.is_valid() && is_entity_removed(graph, end) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "Non-removed EdgeDef references removed EndVertexEntity",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(i);
        if storage.is_node_removed(wire_id.to_node_id()) {
            continue;
        }
        let mut has_removed_edge = false;
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
                continue;
            }
            if storage.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let edge_id = storage.coedge(coedge_id).child_edge_id.to_node_id();
            if edge_id.is_valid() && is_entity_removed(graph, edge_id) {
                has_removed_edge = true;
                break;
            }
        }
        if has_removed_edge {
            push_error(
                issues,
                wire_id.to_node_id(),
                "Non-removed WireDef references removed EdgeDef",
            );
        }
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        if storage.is_node_removed(coedge_id.to_node_id()) {
            continue;
        }
        let face_id = storage.coedge(coedge_id).face_id.to_node_id();
        if face_id.is_valid() && is_entity_removed(graph, face_id) {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "Non-removed CoEdgeDef.FaceId references removed FaceDef",
            );
        }
    }
}

/// `checkDocumentRootProducts` (`Validate.cxx:1288-1334`).
pub(crate) fn check_document_root_products(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    let mut seen = HashSet::new();
    for &root_product_id in graph.root_product_ids() {
        if !root_product_id.is_valid_in(storage.nb(NodeKind::Product)) {
            push_error(
                issues,
                root_product_id.to_node_id(),
                "Document root Product is out of bounds",
            );
            continue;
        }
        if storage.is_node_removed(root_product_id.to_node_id()) {
            push_error(
                issues,
                root_product_id.to_node_id(),
                "Document root Product is removed",
            );
            continue;
        }
        if !seen.insert(root_product_id) {
            push_error(
                issues,
                root_product_id.to_node_id(),
                "Document root Product is listed more than once",
            );
        }

        let product_node = root_product_id.to_node_id();
        for i in 0..storage.nb(NodeKind::Occurrence) {
            let occ_id = OccurrenceId::new(i);
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            if storage.occurrence(occ_id).child_node_id == product_node {
                push_error(
                    issues,
                    product_node,
                    "Document root Product is referenced by an active Occurrence",
                );
                break;
            }
        }
    }
}
