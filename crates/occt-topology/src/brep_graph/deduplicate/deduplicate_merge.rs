//! Entity-merge phases for `BRepGraph_Deduplicate` (`cxx:291-1111`).
//!
//! Vertex / Edge / Wire / Face merge when `MergeEntitiesWhenSafe`.
//! KDTree range search (`cxx:332-344`) is replaced by an O(n^2) scan with the
//! same acceptance distance `max(baseTol, candTol)`; results match for the
//! same input order (vertices sorted by descending tolerance).

use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

use occt_core::gp::GpPnt;

use super::{canonicalize_wire_orders, Options, Result as DeduplicateResult};
use crate::brep_graph::graph::BRepGraph;
use crate::brep_graph::node_id::NodeKind;
use crate::brep_graph::tool;
use crate::brep_graph::{
    ChildRefId, CoEdgeId, CompoundId, EdgeId, FaceId, FaceRefId, NodeId, OccurrenceRefId, VertexId,
    WireId,
};

/// `redirectOccurrenceChildren` (`cxx:47-80`).
fn redirect_occurrence_children(graph: &mut BRepGraph, old_node: NodeId, new_node: NodeId) {
    let snapshot: Vec<OccurrenceRefId> = graph
        .storage()
        .node_to_occurrences
        .get(&old_node)
        .cloned()
        .unwrap_or_default();
    for occ_ref_id in snapshot {
        if !occ_ref_id.is_valid_in(graph.storage().nb_occurrence_refs())
            || graph.storage().is_ref_removed(occ_ref_id.to_ref_id())
        {
            continue;
        }
        let occ_id = graph.storage().occurrence_ref(occ_ref_id).child_occurrence_id;
        if !occ_id.is_valid_in(graph.storage().nb(NodeKind::Occurrence))
            || graph.storage().is_node_removed(occ_id.to_node_id())
        {
            continue;
        }
        if graph.storage().occurrence(occ_id).child_node_id == old_node {
            graph
                .editor_gen()
                .occurrences()
                .set_child_node_id(occ_id, new_node);
        }
    }
}

/// Redirect compound child refs from `old_id` to `canon_id` (`cxx:439-460` pattern).
fn redirect_compound_children(graph: &mut BRepGraph, old_id: NodeId, canon_id: NodeId) {
    let nb = graph.storage().nb(NodeKind::Compound);
    for i in 0..nb {
        let comp_id = CompoundId::new(i);
        if graph.storage().is_node_removed(comp_id.to_node_id()) {
            continue;
        }
        let child_refs: Vec<ChildRefId> = graph
            .storage()
            .compound_relations(comp_id)
            .child_ref_ids
            .clone();
        for ref_id in child_refs {
            if !ref_id.is_valid_in(graph.storage().nb_child_refs())
                || graph.storage().is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            if graph.storage().child_ref(ref_id).child_node_id == old_id {
                graph
                    .editor_gen()
                    .set_child_ref_child_node_id(ref_id, canon_id);
            }
        }
    }
}

/// Phase 1–4 merge (`cxx:301-1107`).
pub(super) fn merge_entities(
    graph: &mut BRepGraph,
    options: &Options,
    result: &mut DeduplicateResult,
) {
    merge_vertices(graph, options, result);
    if !options.analyze_only {
        canonicalize_wire_orders(graph, result);
    }
    merge_edges(graph, options, result);
    merge_wires(graph, options, result);
    merge_faces(graph, options, result);

    result.is_entity_merge_applied = !options.analyze_only
        && (result.nb_merged_vertices > 0
            || result.nb_merged_edges > 0
            || result.nb_merged_wires > 0
            || result.nb_merged_faces > 0);
}

/// Vertex merge (`cxx:301-477`) — O(n^2) stand-in for KDTree ForEachInRange.
fn merge_vertices(graph: &mut BRepGraph, options: &Options, result: &mut DeduplicateResult) {
    let tol = options.hash_tolerance;
    let nb_vertices = graph.storage().nb(NodeKind::Vertex);
    let mut active: Vec<(GpPnt, VertexId)> = Vec::new();
    for i in 0..nb_vertices {
        let vid = VertexId::new(i);
        if graph.storage().is_node_removed(vid.to_node_id()) {
            continue;
        }
        active.push((tool::vertex::pnt(graph, vid), vid));
    }
    active.sort_by(|a, b| {
        let ta = tool::vertex::tolerance(graph, a.1);
        let tb = tool::vertex::tolerance(graph, b.1);
        tb.partial_cmp(&ta).unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut canonical: HashMap<VertexId, VertexId> = HashMap::new();
    for local_idx in 0..active.len() {
        let base_id = active[local_idx].1;
        if canonical.contains_key(&base_id) {
            continue;
        }
        let base_pnt = tool::vertex::pnt(graph, base_id);
        let base_tol = tool::vertex::tolerance(graph, base_id);
        let search_r = tol.max(base_tol);

        for cand_idx in (local_idx + 1)..active.len() {
            let cand_id = active[cand_idx].1;
            let mut effective = cand_id;
            for _ in 0..64 {
                match canonical.get(&effective) {
                    Some(&next) if next != effective => effective = next,
                    _ => break,
                }
            }
            if effective == base_id {
                continue;
            }
            let cand_pnt = tool::vertex::pnt(graph, effective);
            if base_pnt.distance(&cand_pnt) > search_r {
                continue;
            }
            let cand_tol = tool::vertex::tolerance(graph, effective);
            let max_tol = base_tol.max(cand_tol);
            if base_pnt.distance(&cand_pnt) <= max_tol {
                canonical.insert(cand_id, base_id);
            }
        }
    }

    if options.analyze_only {
        result.nb_merged_vertices = canonical.len() as u32;
        return;
    }

    let pairs: Vec<(VertexId, VertexId)> = canonical.into_iter().collect();
    for (old_vertex, canon_vertex) in pairs {
        let old_id = old_vertex.to_node_id();
        let canon_id = canon_vertex.to_node_id();

        let nb_edges = graph.storage().nb(NodeKind::Edge);
        for ei in 0..nb_edges {
            let edge_id = EdgeId::new(ei);
            if graph.storage().is_node_removed(edge_id.to_node_id()) {
                continue;
            }
            let edge = *graph.storage().edge(edge_id);
            if edge.start_vertex_ref_id.is_valid() {
                let child = graph
                    .storage()
                    .vertex_ref(edge.start_vertex_ref_id)
                    .child_vertex_id;
                if child == old_vertex {
                    graph
                        .editor_gen()
                        .vertices()
                        .set_ref_child_vertex_id(edge.start_vertex_ref_id, canon_vertex);
                }
            }
            if edge.end_vertex_ref_id.is_valid() {
                let child = graph
                    .storage()
                    .vertex_ref(edge.end_vertex_ref_id)
                    .child_vertex_id;
                if child == old_vertex {
                    graph
                        .editor_gen()
                        .vertices()
                        .set_ref_child_vertex_id(edge.end_vertex_ref_id, canon_vertex);
                }
            }
        }

        redirect_compound_children(graph, old_id, canon_id);
        redirect_occurrence_children(graph, old_id, canon_id);
        graph.editor_gen().replace_node(old_id, canon_id);
        // `aHistory.RecordReplaced("Dedup:MergeVertex", ...)` (`cxx:467`).
        graph
            .layer_history_mut()
            .record_replaced("Dedup:MergeVertex", old_id, canon_id);
        result.nb_history_records += 1;
        result.nb_merged_vertices += 1;
    }
}

#[derive(Clone)]
struct EdgeKey {
    curve_ptr: *const (),
    start: VertexId,
    end: VertexId,
}

impl PartialEq for EdgeKey {
    fn eq(&self, other: &Self) -> bool {
        self.curve_ptr == other.curve_ptr && self.start == other.start && self.end == other.end
    }
}
impl Eq for EdgeKey {}
impl Hash for EdgeKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.curve_ptr.hash(state);
        self.start.index.hash(state);
        self.end.index.hash(state);
    }
}

/// Edge merge (`cxx:486-700`).
fn merge_edges(graph: &mut BRepGraph, options: &Options, result: &mut DeduplicateResult) {
    let mut groups: HashMap<EdgeKey, Vec<EdgeId>> = HashMap::new();
    let nb_edges = graph.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if graph.storage().is_node_removed(edge_id.to_node_id())
            || !tool::edge::has_curve(graph, edge_id)
        {
            continue;
        }
        let Some(curve) = tool::edge::curve(graph, edge_id) else {
            continue;
        };
        let start_ref = tool::edge::start_vertex_id(graph, edge_id);
        let end_ref = tool::edge::end_vertex_id(graph, edge_id);
        let start = if start_ref.is_valid() {
            graph.storage().vertex_ref(start_ref).child_vertex_id
        } else {
            VertexId::invalid()
        };
        let end = if end_ref.is_valid() {
            graph.storage().vertex_ref(end_ref).child_vertex_id
        } else {
            VertexId::invalid()
        };
        let mut key = EdgeKey {
            curve_ptr: Arc::as_ptr(&curve) as *const (),
            start,
            end,
        };
        if key.start.index > key.end.index {
            std::mem::swap(&mut key.start, &mut key.end);
        }
        groups.entry(key).or_default().push(edge_id);
    }

    let mut canonical: HashMap<EdgeId, EdgeId> = HashMap::new();
    for group in groups.values() {
        if group.len() < 2 {
            continue;
        }
        let canon_edge_id = group[0];
        let canon_tol = graph.storage().edge(canon_edge_id).tolerance;
        let (canon_first, canon_last) = tool::edge::range(graph, canon_edge_id);
        for &cand_edge_id in &group[1..] {
            let cand_tol = graph.storage().edge(cand_edge_id).tolerance;
            let (cand_first, cand_last) = tool::edge::range(graph, cand_edge_id);
            if (canon_first - cand_first).abs() > options.comp_tolerance {
                continue;
            }
            if (canon_last - cand_last).abs() > options.comp_tolerance {
                continue;
            }
            if cand_tol > canon_tol * 10.0 {
                continue;
            }
            canonical.insert(cand_edge_id, canon_edge_id);
        }
    }

    if options.analyze_only {
        result.nb_merged_edges = canonical.len() as u32;
        return;
    }

    let pairs: Vec<(EdgeId, EdgeId)> = canonical.into_iter().collect();
    for (old_edge, canon_edge) in pairs {
        let old_id = old_edge.to_node_id();
        let canon_id = canon_edge.to_node_id();

        let canon_start_ref = tool::edge::start_vertex_id(graph, canon_edge);
        let canon_end_ref = tool::edge::end_vertex_id(graph, canon_edge);
        let old_start_ref = tool::edge::start_vertex_id(graph, old_edge);
        let old_end_ref = tool::edge::end_vertex_id(graph, old_edge);
        let canon_start = if canon_start_ref.is_valid() {
            graph
                .storage()
                .vertex_ref(canon_start_ref)
                .child_vertex_id
                .to_node_id()
        } else {
            NodeId::default()
        };
        let canon_end = if canon_end_ref.is_valid() {
            graph
                .storage()
                .vertex_ref(canon_end_ref)
                .child_vertex_id
                .to_node_id()
        } else {
            NodeId::default()
        };
        let old_start = if old_start_ref.is_valid() {
            graph
                .storage()
                .vertex_ref(old_start_ref)
                .child_vertex_id
                .to_node_id()
        } else {
            NodeId::default()
        };
        let old_end = if old_end_ref.is_valid() {
            graph
                .storage()
                .vertex_ref(old_end_ref)
                .child_vertex_id
                .to_node_id()
        } else {
            NodeId::default()
        };
        let mut is_reversed = false;
        if !(canon_start == canon_end || old_start == old_end) {
            is_reversed = canon_start == old_end && canon_end == old_start;
        }

        // WiresOfEdge stand-in: collect unique parent wires from coedges of the edge
        // (`TopoView.cxx:213-238` WiresOf not ported; same incidence via CoEdgeDef).
        let mut wires: Vec<WireId> = Vec::new();
        let coedges = graph.storage().edge_relations(old_edge).coedge_ids.clone();
        for ce_id in coedges {
            if !ce_id.is_valid_in(graph.storage().nb(NodeKind::CoEdge))
                || graph.storage().is_node_removed(ce_id.to_node_id())
            {
                continue;
            }
            let parent = graph.storage().coedge(ce_id).parent_wire_id;
            if parent.is_valid_in(graph.storage().nb(NodeKind::Wire))
                && !wires.iter().any(|w| *w == parent)
            {
                wires.push(parent);
            }
        }
        for wire_id in wires {
            // Replace CoEdge child-edge pointers on this wire (Wires().ReplaceEdge stand-in).
            let wire_coedges = graph.storage().wire_relations(wire_id).coedge_ids.clone();
            for ce_id in wire_coedges {
                if !ce_id.is_valid_in(graph.storage().nb(NodeKind::CoEdge))
                    || graph.storage().is_node_removed(ce_id.to_node_id())
                {
                    continue;
                }
                if graph.storage().coedge(ce_id).child_edge_id != old_edge {
                    continue;
                }
                graph.storage_mut().coedge_mut(ce_id).child_edge_id = canon_edge;
                if is_reversed {
                    let ori = graph.storage().coedge(ce_id).orientation;
                    graph.storage_mut().coedge_mut(ce_id).orientation = if ori.is_reversed {
                        crate::brep_graph::ParityOrientation::forward()
                    } else {
                        crate::brep_graph::ParityOrientation::reversed()
                    };
                }
                graph.mark_node_modified(ce_id.to_node_id());
            }
            let _ = wire_id;
        }

        redirect_compound_children(graph, old_id, canon_id);
        redirect_occurrence_children(graph, old_id, canon_id);
        graph.editor_gen().replace_node(old_id, canon_id);
        // `aHistory.RecordReplaced("Dedup:MergeEdge", ...)` (`cxx:690`).
        graph
            .layer_history_mut()
            .record_replaced("Dedup:MergeEdge", old_id, canon_id);
        result.nb_history_records += 1;
        result.nb_merged_edges += 1;
    }
}

fn wire_coedge_hash(graph: &BRepGraph, wire_id: WireId) -> u64 {
    let mut hash: u64 = 0;
    for &ce_id in &graph.storage().wire_relations(wire_id).coedge_ids {
        if !ce_id.is_valid_in(graph.storage().nb(NodeKind::CoEdge)) {
            continue;
        }
        let coedge = graph.storage().coedge(ce_id);
        let mut h = std::collections::hash_map::DefaultHasher::new();
        coedge.child_edge_id.index.hash(&mut h);
        coedge.orientation.is_reversed.hash(&mut h);
        let entry = h.finish();
        hash ^= entry
            .wrapping_add(0x9e3779b9)
            .wrapping_add(hash << 6)
            .wrapping_add(hash >> 2);
    }
    hash
}

fn wires_equal(graph: &BRepGraph, a: WireId, b: WireId) -> bool {
    let a_ids = &graph.storage().wire_relations(a).coedge_ids;
    let b_ids = &graph.storage().wire_relations(b).coedge_ids;
    if a_ids.len() != b_ids.len() {
        return false;
    }
    for i in 0..a_ids.len() {
        let ca = graph.storage().coedge(a_ids[i]);
        let cb = graph.storage().coedge(b_ids[i]);
        if ca.child_edge_id != cb.child_edge_id || ca.orientation != cb.orientation {
            return false;
        }
    }
    true
}

/// Wire merge (`cxx:704-880`).
fn merge_wires(graph: &mut BRepGraph, options: &Options, result: &mut DeduplicateResult) {
    let mut buckets: HashMap<u64, Vec<WireId>> = HashMap::new();
    let nb_wires = graph.storage().nb(NodeKind::Wire);
    for i in 0..nb_wires {
        let wire_id = WireId::new(i);
        if graph.storage().is_node_removed(wire_id.to_node_id()) {
            continue;
        }
        let h = wire_coedge_hash(graph, wire_id);
        buckets.entry(h).or_default().push(wire_id);
    }

    let mut canonical: HashMap<WireId, WireId> = HashMap::new();
    for bucket in buckets.values() {
        for base_idx in 0..bucket.len() {
            let base = bucket[base_idx];
            if canonical.contains_key(&base) {
                continue;
            }
            for &cand in &bucket[base_idx + 1..] {
                if canonical.contains_key(&cand) {
                    continue;
                }
                if wires_equal(graph, base, cand) {
                    canonical.insert(cand, base);
                }
            }
        }
    }

    if options.analyze_only {
        result.nb_merged_wires = canonical.len() as u32;
        return;
    }

    let pairs: Vec<(WireId, WireId)> = canonical.into_iter().collect();
    for (old_wire, canon_wire) in pairs {
        let old_id = old_wire.to_node_id();
        let canon_id = canon_wire.to_node_id();

        let nb_faces = graph.storage().nb(NodeKind::Face);
        for fi in 0..nb_faces {
            let face_id = FaceId::new(fi);
            if graph.storage().is_node_removed(face_id.to_node_id()) {
                continue;
            }
            let wire_refs: Vec<_> = graph.storage().face_relations(face_id).wire_ref_ids.clone();
            for wire_ref_id in wire_refs {
                if !wire_ref_id.is_valid_in(graph.storage().nb_wire_refs())
                    || graph.storage().is_ref_removed(wire_ref_id.to_ref_id())
                {
                    continue;
                }
                if graph.storage().wire_ref(wire_ref_id).child_wire_id == old_wire {
                    graph
                        .editor_gen()
                        .wires()
                        .set_ref_child_wire_id(wire_ref_id, canon_wire);
                }
            }
        }

        redirect_compound_children(graph, old_id, canon_id);
        redirect_occurrence_children(graph, old_id, canon_id);
        graph.editor_gen().replace_node(old_id, canon_id);
        // `aHistory.RecordReplaced("Dedup:MergeWire", ...)` (`cxx:870`).
        graph
            .layer_history_mut()
            .record_replaced("Dedup:MergeWire", old_id, canon_id);
        result.nb_history_records += 1;
        result.nb_merged_wires += 1;
    }
}

#[derive(Clone)]
struct FaceKey {
    surf_ptr: *const (),
    wire_hash: u64,
}

impl PartialEq for FaceKey {
    fn eq(&self, other: &Self) -> bool {
        self.surf_ptr == other.surf_ptr && self.wire_hash == other.wire_hash
    }
}
impl Eq for FaceKey {}
impl Hash for FaceKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.surf_ptr.hash(state);
        self.wire_hash.hash(state);
    }
}

fn face_wire_hash(graph: &BRepGraph, face_id: FaceId) -> u64 {
    let mut hash: u64 = 0;
    for &wire_ref_id in &graph.storage().face_relations(face_id).wire_ref_ids {
        if !wire_ref_id.is_valid_in(graph.storage().nb_wire_refs()) {
            continue;
        }
        let wid = graph.storage().wire_ref(wire_ref_id).child_wire_id;
        let mut h = std::collections::hash_map::DefaultHasher::new();
        wid.index.hash(&mut h);
        hash ^= h.finish();
    }
    hash
}

fn face_wires_equal(graph: &BRepGraph, a: FaceId, b: FaceId) -> bool {
    let mut a_wires: Vec<WireId> = Vec::new();
    let mut b_wires: Vec<WireId> = Vec::new();
    for &wr in &graph.storage().face_relations(a).wire_ref_ids {
        if !wr.is_valid_in(graph.storage().nb_wire_refs()) {
            continue;
        }
        let wid = graph.storage().wire_ref(wr).child_wire_id;
        if wid.is_valid_in(graph.storage().nb(NodeKind::Wire))
            && !graph.storage().is_node_removed(wid.to_node_id())
        {
            a_wires.push(wid);
        }
    }
    for &wr in &graph.storage().face_relations(b).wire_ref_ids {
        if !wr.is_valid_in(graph.storage().nb_wire_refs()) {
            continue;
        }
        let wid = graph.storage().wire_ref(wr).child_wire_id;
        if wid.is_valid_in(graph.storage().nb(NodeKind::Wire))
            && !graph.storage().is_node_removed(wid.to_node_id())
        {
            b_wires.push(wid);
        }
    }
    a_wires.sort_by_key(|w| w.index);
    b_wires.sort_by_key(|w| w.index);
    a_wires == b_wires
}

/// Face merge (`cxx:884-1107`).
fn merge_faces(graph: &mut BRepGraph, options: &Options, result: &mut DeduplicateResult) {
    let mut groups: HashMap<FaceKey, Vec<FaceId>> = HashMap::new();
    let nb_faces = graph.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        if graph.storage().is_node_removed(face_id.to_node_id())
            || !tool::face::has_surface(graph, face_id)
        {
            continue;
        }
        let Some(surf) = tool::face::surface(graph, face_id) else {
            continue;
        };
        let key = FaceKey {
            surf_ptr: Arc::as_ptr(&surf) as *const (),
            wire_hash: face_wire_hash(graph, face_id),
        };
        groups.entry(key).or_default().push(face_id);
    }

    let mut canonical: HashMap<FaceId, FaceId> = HashMap::new();
    for group in groups.values() {
        if group.len() < 2 {
            continue;
        }
        let canon_face = group[0];
        let canon_tol = graph.storage().face(canon_face).tolerance;
        for &cand_face in &group[1..] {
            let cand_tol = graph.storage().face(cand_face).tolerance;
            if cand_tol > canon_tol * 10.0 {
                continue;
            }
            if !face_wires_equal(graph, canon_face, cand_face) {
                continue;
            }
            canonical.insert(cand_face, canon_face);
        }
    }

    if options.analyze_only {
        result.nb_merged_faces = canonical.len() as u32;
        return;
    }

    let pairs: Vec<(FaceId, FaceId)> = canonical.into_iter().collect();
    for (old_face, canon_face) in pairs {
        let old_id = old_face.to_node_id();
        let canon_id = canon_face.to_node_id();

        let nb_face_refs = graph.storage().nb_face_refs();
        for i in 0..nb_face_refs {
            let face_ref_id = FaceRefId::new(i);
            if graph.storage().is_ref_removed(face_ref_id.to_ref_id()) {
                continue;
            }
            if graph.storage().face_ref(face_ref_id).child_face_id == old_face {
                graph.storage_mut().face_refs[face_ref_id.index as usize].child_face_id =
                    canon_face;
                graph
                    .storage_mut()
                    .mark_ref_modified(face_ref_id.to_ref_id());
            }
        }

        let nb_coedges = graph.storage().nb(NodeKind::CoEdge);
        for i in 0..nb_coedges {
            let ce_id = CoEdgeId::new(i);
            if graph.storage().is_node_removed(ce_id.to_node_id()) {
                continue;
            }
            if graph.storage().coedge(ce_id).face_id == old_face {
                graph.storage_mut().coedge_mut(ce_id).face_id = canon_face;
                graph.mark_node_modified(ce_id.to_node_id());
            }
        }

        redirect_compound_children(graph, old_id, canon_id);
        redirect_occurrence_children(graph, old_id, canon_id);
        graph.editor_gen().replace_node(old_id, canon_id);
        // `aHistory.RecordReplaced("Dedup:MergeFace", ...)` (`cxx:1097`).
        graph
            .layer_history_mut()
            .record_replaced("Dedup:MergeFace", old_id, canon_id);
        result.nb_history_records += 1;
        result.nb_merged_faces += 1;
    }
}
