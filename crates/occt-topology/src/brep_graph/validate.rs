//! `BRepGraph_Validate` — structural invariant checker.
//!
//! Source: `BRepGraph_Validate.hxx` / `.cxx` (`Perform` `:1358+`,
//! `checkCrossReferenceBounds` `:102+`). Mutation-boundary Editor checks and
//! full Audit matrix remain partial.

use std::collections::{HashMap, HashSet};

use super::derived_state;
use super::editor::BoundaryIssue;
use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    WireId,
};

/// `BRepGraph_Validate::Severity`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ValidateSeverity {
    Warning,
    Error,
}

/// `BRepGraph_Validate::Mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ValidateMode {
    #[default]
    Lightweight,
    Audit,
}

/// `BRepGraph_Validate::Issue`.
#[derive(Debug, Clone)]
pub struct ValidateIssue {
    pub severity: ValidateSeverity,
    pub node_id: NodeId,
    pub description: String,
}

/// `BRepGraph_Validate::Result`.
#[derive(Debug, Clone, Default)]
pub struct ValidateResult {
    pub issues: Vec<ValidateIssue>,
}

impl ValidateResult {
    pub fn is_valid(&self) -> bool {
        !self
            .issues
            .iter()
            .any(|i| i.severity == ValidateSeverity::Error)
    }

    pub fn nb_issues(&self, sev: ValidateSeverity) -> usize {
        self.issues.iter().filter(|i| i.severity == sev).count()
    }
}

/// `BRepGraph_Validate::Options`.
#[derive(Debug, Clone, Copy, Default)]
pub struct ValidateOptions {
    pub mode: ValidateMode,
}

impl ValidateOptions {
    pub fn lightweight() -> Self {
        Self {
            mode: ValidateMode::Lightweight,
        }
    }

    pub fn audit() -> Self {
        Self {
            mode: ValidateMode::Audit,
        }
    }
}

fn push_error(issues: &mut Vec<ValidateIssue>, node: NodeId, description: impl Into<String>) {
    issues.push(ValidateIssue {
        severity: ValidateSeverity::Error,
        node_id: node,
        description: description.into(),
    });
}

fn push_warning(issues: &mut Vec<ValidateIssue>, node: NodeId, description: impl Into<String>) {
    issues.push(ValidateIssue {
        severity: ValidateSeverity::Warning,
        node_id: node,
        description: description.into(),
    });
}

fn is_valid_node_id(graph: &BRepGraph, id: NodeId) -> bool {
    if !id.is_valid() {
        return false;
    }
    id.is_valid_in(graph.storage().nb(id.kind))
}

/// `BRepGraph_Validate::Perform` default = Lightweight (`cxx:1341-1344`).
pub fn validate_perform(graph: &BRepGraph) -> ValidateResult {
    validate_perform_with(graph, ValidateOptions::lightweight())
}

/// `Perform(graph, Options)` (`cxx:1358-1412` subset).
pub fn validate_perform_with(graph: &BRepGraph, options: ValidateOptions) -> ValidateResult {
    let mut result = ValidateResult::default();
    if graph.is_empty() {
        return result;
    }

    let mut boundary_issues = Vec::<BoundaryIssue>::new();
    if !graph
        .editor()
        .validate_mutation_boundary(Some(&mut boundary_issues))
    {
        append_mutation_boundary_issues(&boundary_issues, &mut result.issues);
    }

    if options.mode == ValidateMode::Lightweight {
        check_removed_node_isolation(graph, &mut result.issues);
        check_document_root_products(graph, &mut result.issues);
        return result;
    }

    check_cross_reference_bounds(graph, &mut result.issues);
    check_relation_consistency(graph, &mut result.issues);
    check_relation_face_count_cache(graph, &mut result.issues);
    check_incidence_ref_consistency(graph, &mut result.issues);
    check_geometry_references(graph, &mut result.issues);
    check_owned_use_references(graph, &mut result.issues);
    check_removed_node_isolation(graph, &mut result.issues);
    check_wire_connectivity(graph, &mut result.issues);
    // checkActiveCounts covered by ValidateMutationBoundary NbActive vs count.
    check_document_root_products(graph, &mut result.issues);
    // LayerTopoSupplement::Validate bookkeeping — entries already gated on Add.
    check_uid_integrity(graph, &mut result.issues);
    check_assembly_dag_cycles(graph, &mut result.issues);
    check_compound_cycles(graph, &mut result.issues);
    check_ref_ownership(graph, &mut result.issues);
    result
}

/// Ref ownership matrix (`Validate.cxx:1635-1897`).
fn check_ref_ownership(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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
fn check_assembly_dag_cycles(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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
fn check_compound_cycles(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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
fn check_uid_integrity(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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

fn append_mutation_boundary_issues(
    boundary_issues: &[BoundaryIssue],
    issues: &mut Vec<ValidateIssue>,
) {
    for issue in boundary_issues {
        push_error(issues, issue.node_id, issue.description.clone());
    }
}

fn is_entity_removed(graph: &BRepGraph, id: NodeId) -> bool {
    id.is_valid() && graph.storage().is_node_removed(id)
}

/// `checkRemovedNodeIsolation` (`Validate.cxx:1016-1093`).
fn check_removed_node_isolation(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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
fn check_document_root_products(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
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

/// `checkCrossReferenceBounds` subset (`cxx:102-293`).
fn check_cross_reference_bounds(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();

    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        let edge = storage.edge(edge_id);
        if edge.start_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.start_vertex_ref_id);
            let child = vref.child_vertex_id.to_node_id();
            if child.is_valid() && !is_valid_node_id(graph, child) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "EdgeDef.StartVertexRefId resolves to out-of-bounds ChildVertexId",
                );
            }
        }
        if edge.end_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.end_vertex_ref_id);
            let child = vref.child_vertex_id.to_node_id();
            if child.is_valid() && !is_valid_node_id(graph, child) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "EdgeDef.EndVertexRefId resolves to out-of-bounds ChildVertexId",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        if coedge.face_id.is_valid() && !is_valid_node_id(graph, coedge.face_id.to_node_id()) {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.FaceId out of bounds",
            );
        }
        if coedge.child_edge_id.is_valid()
            && !is_valid_node_id(graph, coedge.child_edge_id.to_node_id())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.ChildEdgeId out of bounds",
            );
        }
        if coedge.child_edge_id.is_valid() && coedge.face_id.is_valid() {
            let mut same_face = 0u32;
            let mut has_opposite = false;
            for &other_id in &storage.edge_relations(coedge.child_edge_id).coedge_ids {
                let other = storage.coedge(other_id);
                if other.face_id != coedge.face_id {
                    continue;
                }
                same_face += 1;
                if other_id != coedge_id && other.orientation != coedge.orientation {
                    has_opposite = true;
                }
            }
            if same_face > 2 {
                push_error(
                    issues,
                    coedge_id.to_node_id(),
                    "More than 2 CoEdges share the same (ChildEdgeId, FaceId)",
                );
            } else if same_face == 2 && !has_opposite {
                push_error(
                    issues,
                    coedge_id.to_node_id(),
                    "Seam pair CoEdges have the same Orientation",
                );
            }
        }
        if coedge.curve2d_rep_id.is_valid()
            && !coedge
                .curve2d_rep_id
                .is_valid_in(storage.nb_coedge_curves2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Curve2DRepId out of bounds",
            );
        }
    }

    for i in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(i);
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            if !is_valid_node_id(graph, coedge_id.to_node_id()) {
                push_error(
                    issues,
                    wire_id.to_node_id(),
                    "WireDef.CoEdgeUsage CoEdgeIdx out of bounds",
                );
            } else {
                let child = storage.coedge(coedge_id).child_edge_id;
                if child.is_valid() && !is_valid_node_id(graph, child.to_node_id()) {
                    push_error(
                        issues,
                        wire_id.to_node_id(),
                        "WireDef.CoEdgeUsage EdgeIdx out of bounds",
                    );
                }
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Shell) {
        let shell_id = ShellId::new(i);
        for &ref_id in &storage.shell_relations(shell_id).face_ref_ids {
            let face_id = storage.face_ref(ref_id).child_face_id;
            if face_id.is_valid() && !is_valid_node_id(graph, face_id.to_node_id()) {
                push_error(
                    issues,
                    shell_id.to_node_id(),
                    "ShellDef.FaceUsage FaceIdx out of bounds",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Solid) {
        let solid_id = SolidId::new(i);
        for &ref_id in &storage.solid_relations(solid_id).shell_ref_ids {
            let shell_id = storage.shell_ref(ref_id).child_shell_id;
            if shell_id.is_valid() && !is_valid_node_id(graph, shell_id.to_node_id()) {
                push_error(
                    issues,
                    solid_id.to_node_id(),
                    "SolidDef.ShellUsage ShellIdx out of bounds",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        for &ref_id in &storage.face_relations(face_id).wire_ref_ids {
            let wire_id = storage.wire_ref(ref_id).child_wire_id;
            if wire_id.is_valid() && !is_valid_node_id(graph, wire_id.to_node_id()) {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "FaceDef.WireUsage WireIdx out of bounds",
                );
            }
        }
    }
}

/// `checkRelationFaceCountCache` (`Validate.cxx:454-503`).
fn check_relation_face_count_cache(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    use super::derived_state::edge_nb_faces;
    use std::collections::HashSet;

    let storage = graph.storage();
    for e in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(e);
        if storage.is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        let mut unique_faces: HashSet<u32> = HashSet::new();
        for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
            if storage.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let face_id = storage.coedge(coedge_id).face_id;
            if !face_id.is_valid() {
                continue;
            }
            unique_faces.insert(face_id.index);
        }
        let cached = edge_nb_faces(graph, edge_id);
        let actual = unique_faces.len() as u32;
        if cached != actual {
            push_error(
                issues,
                edge_id.to_node_id(),
                format!(
                    "Relation face-count cache mismatch: cached={cached} actual={actual} edge={}",
                    edge_id.index
                ),
            );
        }
    }
}

/// `checkRelationConsistency` (`cxx:353-449`) — Edges.Wires vs wire-owned coedges.
fn check_relation_consistency(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    let mut expected: HashMap<u32, HashSet<u32>> = HashMap::new();
    for w in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(w);
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            let edge_id = storage.coedge(coedge_id).child_edge_id;
            if !edge_id.is_valid() {
                continue;
            }
            expected
                .entry(edge_id.index)
                .or_default()
                .insert(wire_id.index);
        }
    }

    for e in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(e);
        let expected_wires = expected.get(&e);
        let expected_count = expected_wires.map(|s| s.len()).unwrap_or(0);

        let mut actual: HashSet<u32> = HashSet::new();
        for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
            let parent = storage.coedge(coedge_id).parent_wire_id;
            if parent.is_valid() {
                actual.insert(parent.index);
            }
        }

        if actual.len() != expected_count {
            push_error(
                issues,
                edge_id.to_node_id(),
                format!(
                    "Relation Edges.Wires size mismatch: expected={expected_count}, actual={}, edge={e}",
                    actual.len()
                ),
            );
            continue;
        }
        if let Some(exp) = expected_wires {
            for wire_idx in exp {
                if !actual.contains(wire_idx) {
                    push_error(
                        issues,
                        edge_id.to_node_id(),
                        "Relation Edges.Wires missing wire entry",
                    );
                    break;
                }
            }
        }
    }
}

/// `checkIncidenceRefConsistency` (`cxx:513-569`) — face/shell/solid refs.
fn check_incidence_ref_consistency(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        for &ref_id in &storage.face_relations(face_id).wire_ref_ids {
            let wire_id = storage.wire_ref(ref_id).child_wire_id;
            if wire_id.is_valid() && !is_valid_node_id(graph, wire_id.to_node_id()) {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "FaceDef.WireUsage WireIdx out of bounds",
                );
            }
        }
    }
    // Shell/Solid "references removed *" branches are no-ops until SoftRemove.
}

/// `checkWireConnectivity` (`cxx:1098-1168`) — adjacent coedge vertex join.
fn check_wire_connectivity(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for w in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(w);
        let coedges = &storage.wire_relations(wire_id).coedge_ids;
        if coedges.len() < 2 {
            continue;
        }
        for idx in 1..coedges.len() {
            let prev_id = coedges[idx - 1];
            let curr_id = coedges[idx];
            if !prev_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || !curr_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            {
                continue;
            }
            let prev_co = storage.coedge(prev_id);
            let curr_co = storage.coedge(curr_id);
            if !prev_co.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
                || !curr_co.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            {
                continue;
            }
            let prev_edge = storage.edge(prev_co.child_edge_id);
            let curr_edge = storage.edge(curr_co.child_edge_id);

            let prev_end_ref = if prev_co.orientation == ParityOrientation::forward() {
                prev_edge.end_vertex_ref_id
            } else {
                prev_edge.start_vertex_ref_id
            };
            let curr_start_ref = if curr_co.orientation == ParityOrientation::forward() {
                curr_edge.start_vertex_ref_id
            } else {
                curr_edge.end_vertex_ref_id
            };

            let prev_end = if prev_end_ref.is_valid() {
                Some(storage.vertex_ref(prev_end_ref).child_vertex_id)
            } else {
                None
            };
            let curr_start = if curr_start_ref.is_valid() {
                Some(storage.vertex_ref(curr_start_ref).child_vertex_id)
            } else {
                None
            };

            if let (Some(a), Some(b)) = (prev_end, curr_start) {
                if a.is_valid() && b.is_valid() && a != b {
                    push_warning(
                        issues,
                        wire_id.to_node_id(),
                        format!(
                            "Wire edges not connected: edge[{}] end != edge[{}] start",
                            idx - 1,
                            idx
                        ),
                    );
                }
            }
        }
    }
}

/// `checkGeometryReferences` subset — Curve3D / FaceSurface / Polygon3D /
/// Triangulation / CoEdge polygon bounds + HasCurve (`Validate.cxx:572+`).
fn check_geometry_references(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        let edge = storage.edge(edge_id);
        let rep = edge.curve3d_rep_id;
        if rep.is_valid() && !rep.is_valid_in(storage.nb_edge_curves3d()) {
            push_error(
                issues,
                edge_id.to_node_id(),
                "EdgeDef.Curve3DRepId out of bounds",
            );
        }
        let poly_rep = edge.polygon3d_rep_id;
        if poly_rep.is_valid() && !poly_rep.is_valid_in(storage.nb_edge_polygons3d()) {
            push_error(
                issues,
                edge_id.to_node_id(),
                "EdgeDef.Polygon3DRepId out of bounds",
            );
        }
        let has_curve = rep.is_valid_in(storage.nb_edge_curves3d())
            && storage.edge_curve3d_rep(rep).curve.is_some();
        if !derived_state::edge_is_degenerated(graph, edge_id) && !has_curve {
            // Mirror OCCT needsCurve3D simplification: require curve when any
            // incident face has an active surface (or no faces at all).
            let mut needs_curve = true;
            let mut saw_face = false;
            for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
                let face_id = storage.coedge(coedge_id).face_id;
                if !face_id.is_valid() {
                    continue;
                }
                saw_face = true;
                let surf_rep = storage.faces[face_id.index as usize].surface_rep_id;
                if surf_rep.is_valid_in(storage.nb_face_surfaces())
                    && storage.face_surface_rep(surf_rep).surface.is_some()
                {
                    needs_curve = true;
                    break;
                }
                needs_curve = false;
            }
            if !saw_face {
                needs_curve = true;
            }
            if needs_curve {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "Non-degenerate EdgeDef has no Curve3D representation",
                );
            }
        }
    }
    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        if coedge.curve2d_rep_id.is_valid()
            && !coedge
                .curve2d_rep_id
                .is_valid_in(storage.nb_coedge_curves2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Curve2DRepId out of bounds",
            );
        }
        if coedge.polygon2d_rep_id.is_valid()
            && !coedge
                .polygon2d_rep_id
                .is_valid_in(storage.nb_coedge_polygons2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Polygon2DRepId out of bounds",
            );
        }
        if coedge.polygon_on_tri_rep_id.is_valid()
            && !coedge
                .polygon_on_tri_rep_id
                .is_valid_in(storage.nb_coedge_polygons_on_tri())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.PolygonOnTriRepId out of bounds",
            );
        }
    }
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let rep = face.surface_rep_id;
        if rep.is_valid() && !rep.is_valid_in(storage.nb_face_surfaces()) {
            push_error(
                issues,
                face_id.to_node_id(),
                "FaceDef.SurfaceRepId out of bounds",
            );
        }
        let tri_rep = face.triangulation_rep_id;
        if tri_rep.is_valid() && !tri_rep.is_valid_in(storage.nb_face_triangulations()) {
            push_error(
                issues,
                face_id.to_node_id(),
                "FaceDef.TriangulationRepId out of bounds",
            );
        }
        // `CacheMesh.FaceMesh.Triangulation is null` (`Validate.cxx:662-670`).
        // Uses raw slot: FindFaceMesh hides cleared representations via IsPresent.
        if let Some(entry) = graph.cache_mesh().find_face_entry_raw(face_id) {
            if entry.node.is_bound() && entry.triangulation.is_none() {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "CacheMesh.FaceMesh.Triangulation is null",
                );
            }
        }
    }

    // Surfaced face without wire refs (`cxx:674-688`) — diagnostic Warning.
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let surf_rep = face.surface_rep_id;
        if !surf_rep.is_valid_in(storage.nb_face_surfaces()) {
            continue;
        }
        if storage.face_surface_rep(surf_rep).surface.is_none() {
            continue;
        }
        let has_wire = !storage.face_relations(face_id).wire_ref_ids.is_empty();
        if !has_wire {
            push_warning(
                issues,
                face_id.to_node_id(),
                "Surfaced face has no wire refs",
            );
        }
    }
}

/// `CheckOwnedUseReferences` (`Validate.cxx:743-1007`) — parent / null /
/// single-owner invariants for geometry use-records.
fn check_owned_use_references(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();

    let mut surface_owners = vec![0u32; storage.nb_face_surfaces() as usize];
    let mut surface_owner = vec![NodeId::default(); storage.nb_face_surfaces() as usize];
    let mut triangulation_owners = vec![0u32; storage.nb_face_triangulations() as usize];
    let mut triangulation_owner =
        vec![NodeId::default(); storage.nb_face_triangulations() as usize];
    let mut curve3d_owners = vec![0u32; storage.nb_edge_curves3d() as usize];
    let mut curve3d_owner = vec![NodeId::default(); storage.nb_edge_curves3d() as usize];
    let mut polygon3d_owners = vec![0u32; storage.nb_edge_polygons3d() as usize];
    let mut polygon3d_owner = vec![NodeId::default(); storage.nb_edge_polygons3d() as usize];
    let mut curve2d_owners = vec![0u32; storage.nb_coedge_curves2d() as usize];
    let mut curve2d_owner = vec![NodeId::default(); storage.nb_coedge_curves2d() as usize];
    let mut polygon2d_owners = vec![0u32; storage.nb_coedge_polygons2d() as usize];
    let mut polygon2d_owner = vec![NodeId::default(); storage.nb_coedge_polygons2d() as usize];
    let mut polygon_on_tri_owners = vec![0u32; storage.nb_coedge_polygons_on_tri() as usize];
    let mut polygon_on_tri_owner =
        vec![NodeId::default(); storage.nb_coedge_polygons_on_tri() as usize];

    let remember =
        |counts: &mut [u32], owners: &mut [NodeId], index: u32, owner: NodeId| {
            let idx = index as usize;
            counts[idx] += 1;
            if !owners[idx].is_valid() {
                owners[idx] = owner;
            }
        };

    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        if storage.is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        let edge = storage.edge(edge_id);
        let node = edge_id.to_node_id();
        if edge.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d()) {
            let use_rec = storage.edge_curve3d_rep(edge.curve3d_rep_id);
            remember(
                &mut curve3d_owners,
                &mut curve3d_owner,
                edge.curve3d_rep_id.index,
                node,
            );
            if use_rec.parent_edge_id != edge_id {
                push_error(issues, node, "EdgeCurve3DRep.ParentEdgeId mismatch");
            }
            if use_rec.curve.is_none() {
                push_error(issues, node, "EdgeCurve3DRep.Curve is null");
            }
        }
        if edge.polygon3d_rep_id.is_valid_in(storage.nb_edge_polygons3d()) {
            let use_rec = storage.edge_polygon3d_rep(edge.polygon3d_rep_id);
            remember(
                &mut polygon3d_owners,
                &mut polygon3d_owner,
                edge.polygon3d_rep_id.index,
                node,
            );
            if use_rec.parent_edge_id != edge_id {
                push_error(issues, node, "EdgePolygon3DRep.ParentEdgeId mismatch");
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "EdgePolygon3DRep.Polygon is null");
            }
        }
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        let node = coedge_id.to_node_id();
        if coedge.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d()) {
            let use_rec = storage.coedge_curve2d_rep(coedge.curve2d_rep_id);
            remember(
                &mut curve2d_owners,
                &mut curve2d_owner,
                coedge.curve2d_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(issues, node, "CoEdgeCurve2DRep.ParentCoEdgeId mismatch");
            }
            if use_rec.curve.is_none() {
                push_error(issues, node, "CoEdgeCurve2DRep.Curve is null");
            }
        }
        if coedge.polygon2d_rep_id.is_valid_in(storage.nb_coedge_polygons2d()) {
            let use_rec = storage.coedge_polygon2d_rep(coedge.polygon2d_rep_id);
            remember(
                &mut polygon2d_owners,
                &mut polygon2d_owner,
                coedge.polygon2d_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(issues, node, "CoEdgePolygon2DRep.ParentCoEdgeId mismatch");
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "CoEdgePolygon2DRep.Polygon is null");
            }
        }
        if coedge
            .polygon_on_tri_rep_id
            .is_valid_in(storage.nb_coedge_polygons_on_tri())
        {
            let use_rec = storage.coedge_polygon_on_tri_rep(coedge.polygon_on_tri_rep_id);
            remember(
                &mut polygon_on_tri_owners,
                &mut polygon_on_tri_owner,
                coedge.polygon_on_tri_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(
                    issues,
                    node,
                    "CoEdgePolygonOnTriRep.ParentCoEdgeId mismatch",
                );
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "CoEdgePolygonOnTriRep.Polygon is null");
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let node = face_id.to_node_id();
        if face.surface_rep_id.is_valid_in(storage.nb_face_surfaces()) {
            let use_rec = storage.face_surface_rep(face.surface_rep_id);
            remember(
                &mut surface_owners,
                &mut surface_owner,
                face.surface_rep_id.index,
                node,
            );
            if use_rec.parent_face_id != face_id {
                push_error(issues, node, "FaceSurfaceRep.ParentFaceId mismatch");
            }
            if use_rec.surface.is_none() {
                push_error(issues, node, "FaceSurfaceRep.Surface is null");
            }
        }
        if face
            .triangulation_rep_id
            .is_valid_in(storage.nb_face_triangulations())
        {
            let use_rec = storage.face_triangulation_rep(face.triangulation_rep_id);
            remember(
                &mut triangulation_owners,
                &mut triangulation_owner,
                face.triangulation_rep_id.index,
                node,
            );
            if use_rec.parent_face_id != face_id {
                push_error(issues, node, "FaceTriangulationRep.ParentFaceId mismatch");
            }
            if use_rec.triangulation.is_none() {
                push_error(issues, node, "FaceTriangulationRep.Triangulation is null");
            }
        }
    }

    check_store_owners(issues, "FaceSurfaceRep", &surface_owners, &surface_owner);
    check_store_owners(
        issues,
        "FaceTriangulationRep",
        &triangulation_owners,
        &triangulation_owner,
    );
    check_store_owners(issues, "EdgeCurve3DRep", &curve3d_owners, &curve3d_owner);
    check_store_owners(
        issues,
        "EdgePolygon3DRep",
        &polygon3d_owners,
        &polygon3d_owner,
    );
    check_store_owners(issues, "CoEdgeCurve2DRep", &curve2d_owners, &curve2d_owner);
    check_store_owners(
        issues,
        "CoEdgePolygon2DRep",
        &polygon2d_owners,
        &polygon2d_owner,
    );
    check_store_owners(
        issues,
        "CoEdgePolygonOnTriRep",
        &polygon_on_tri_owners,
        &polygon_on_tri_owner,
    );
}

fn check_store_owners(
    issues: &mut Vec<ValidateIssue>,
    name: &str,
    owner_counts: &[u32],
    owners: &[NodeId],
) {
    for (idx, &count) in owner_counts.iter().enumerate() {
        if count == 0 {
            push_error(
                issues,
                NodeId::default(),
                format!("Active {name} has no owner"),
            );
        } else if count > 1 {
            push_error(
                issues,
                owners[idx],
                format!("Active {name} has multiple owners"),
            );
        }
    }
}
