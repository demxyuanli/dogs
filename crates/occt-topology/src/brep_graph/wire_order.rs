//! `BRepGraphInc_WireOrder` — canonicalize wire coedge chains.
//!
//! Source: `BRepGraphInc_WireOrder.pxx` (`BuildCoEdgeOrder` `:684-749`).
//! KD-tree acceleration for large endpoint sets is replaced by the O(n^2)
//! branch (`pxx:528-546`); behavior matches for NbVertices < threshold and
//! remains correct (just slower) above it.

use occt_core::precision::CONFUSION;

use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::storage::Storage;
use super::{CoEdgeId, VertexId, WireId};

/// `BRepGraphInc_Storage::WireCoEdgeOrderStatus`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WireCoEdgeOrderStatus {
    Connected,
    Reordered,
    ToleranceOrdered,
    Partial,
    InvalidInput,
}

struct CoEdgeEndpointData {
    coedge_id: CoEdgeId,
    start_vertex: VertexId,
    end_vertex: VertexId,
    start_tolerance: f64,
    end_tolerance: f64,
}

fn coedge_ids_are_unique(ids: &[CoEdgeId]) -> bool {
    for i in 0..ids.len() {
        for j in (i + 1)..ids.len() {
            if ids[i] == ids[j] {
                return false;
            }
        }
    }
    true
}

fn coedge_oriented_vertices(
    storage: &Storage,
    coedge_id: CoEdgeId,
) -> Option<(VertexId, VertexId)> {
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
        return None;
    }
    let coedge = storage.coedge(coedge_id);
    if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return None;
    }
    let edge = storage.edge(coedge.child_edge_id);
    let (start_ref, end_ref) = if coedge.orientation == ParityOrientation::forward() {
        (edge.start_vertex_ref_id, edge.end_vertex_ref_id)
    } else {
        (edge.end_vertex_ref_id, edge.start_vertex_ref_id)
    };
    if !start_ref.is_valid() || !end_ref.is_valid() {
        return None;
    }
    let start = storage.vertex_ref(start_ref).child_vertex_id;
    let end = storage.vertex_ref(end_ref).child_vertex_id;
    if !start.is_valid_in(storage.nb(NodeKind::Vertex))
        || !end.is_valid_in(storage.nb(NodeKind::Vertex))
    {
        return None;
    }
    Some((start, end))
}

fn collect_coedge_endpoint_data(
    storage: &Storage,
    expected_wire: WireId,
    input: &[CoEdgeId],
) -> Option<Vec<CoEdgeEndpointData>> {
    let mut data = Vec::with_capacity(input.len());
    for &coedge_id in input {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return None;
        }
        let coedge = storage.coedge(coedge_id);
        if (expected_wire.is_valid() && coedge.parent_wire_id != expected_wire)
            || !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        {
            return None;
        }
        let edge = storage.edge(coedge.child_edge_id);
        let (start, end) = coedge_oriented_vertices(storage, coedge_id)?;
        let start_tol = storage
            .vertex(start)
            .tolerance
            .max(edge.tolerance)
            .max(CONFUSION);
        let end_tol = storage
            .vertex(end)
            .tolerance
            .max(edge.tolerance)
            .max(CONFUSION);
        data.push(CoEdgeEndpointData {
            coedge_id,
            start_vertex: start,
            end_vertex: end,
            start_tolerance: start_tol,
            end_tolerance: end_tol,
        });
    }
    Some(data)
}

fn contains_class(classes: &[VertexId], class: VertexId) -> bool {
    classes.iter().any(|c| *c == class)
}

fn build_connected_wire_order_by_classes(
    input: &[CoEdgeId],
    starts: &[VertexId],
    ends: &[VertexId],
) -> Option<Vec<CoEdgeId>> {
    if input.is_empty() {
        return Some(Vec::new());
    }
    if starts.len() != input.len() || ends.len() != input.len() {
        return None;
    }
    let n = input.len();
    let mut classes = Vec::new();
    for i in 0..n {
        if !contains_class(&classes, starts[i]) {
            classes.push(starts[i]);
        }
        if !contains_class(&classes, ends[i]) {
            classes.push(ends[i]);
        }
    }

    let mut start_class = starts[0];
    let mut nb_open_starts = 0usize;
    let mut nb_open_ends = 0usize;
    for &class in &classes {
        let mut nb_out = 0usize;
        let mut nb_in = 0usize;
        for i in 0..n {
            if starts[i] == class {
                nb_out += 1;
            }
            if ends[i] == class {
                nb_in += 1;
            }
        }
        if nb_out == nb_in + 1 {
            nb_open_starts += 1;
            start_class = class;
        } else if nb_in == nb_out + 1 {
            nb_open_ends += 1;
        } else if nb_out != nb_in {
            return None;
        }
    }
    if (nb_open_starts != 0 || nb_open_ends != 0) && (nb_open_starts != 1 || nb_open_ends != 1) {
        return None;
    }

    let mut used = vec![false; n];
    let mut class_stack = vec![start_class];
    let mut edge_stack = Vec::new();
    let mut circuit = Vec::new();

    while let Some(&current) = class_stack.last() {
        let mut next = None;
        for i in 0..n {
            if !used[i] && starts[i] == current {
                next = Some(i);
                break;
            }
        }
        if let Some(idx) = next {
            used[idx] = true;
            edge_stack.push(idx);
            class_stack.push(ends[idx]);
            continue;
        }
        class_stack.pop();
        if let Some(idx) = edge_stack.pop() {
            circuit.push(idx);
        }
    }

    if circuit.len() != n {
        return None;
    }
    let mut ordered = Vec::with_capacity(n);
    for &idx in circuit.iter().rev() {
        ordered.push(input[idx]);
    }
    Some(ordered)
}

fn class_order_is_connected(starts: &[VertexId], ends: &[VertexId]) -> bool {
    if starts.len() != ends.len() {
        return false;
    }
    let mut prev_end = None;
    for i in 0..starts.len() {
        if let Some(pe) = prev_end {
            if starts[i] != pe {
                return false;
            }
        }
        prev_end = Some(ends[i]);
    }
    true
}

fn vertex_class_index(vertices: &[VertexId], vertex: VertexId) -> Option<usize> {
    vertices.iter().position(|v| *v == vertex)
}

fn root_class(vertices: &[VertexId], parents: &mut [VertexId], class: VertexId) -> VertexId {
    let n = vertices.len();
    let mut root = class;
    let mut hops = 0usize;
    while hops < n {
        let Some(root_idx) = vertex_class_index(vertices, root) else {
            return class;
        };
        if parents[root_idx] == root {
            break;
        }
        root = parents[root_idx];
        hops += 1;
    }
    if hops == n {
        return class;
    }

    let mut current = class;
    hops = 0;
    while hops < n {
        let Some(cur_idx) = vertex_class_index(vertices, current) else {
            break;
        };
        if parents[cur_idx] == root {
            break;
        }
        let next = parents[cur_idx];
        parents[cur_idx] = root;
        current = next;
        hops += 1;
    }
    root
}

fn unite_classes(
    vertices: &[VertexId],
    parents: &mut [VertexId],
    first: VertexId,
    second: VertexId,
) {
    let first_root = root_class(vertices, parents, first);
    let second_root = root_class(vertices, parents, second);
    if first_root != second_root {
        if let Some(idx) = vertex_class_index(vertices, second_root) {
            parents[idx] = first_root;
        }
    }
}

fn add_or_update_vertex_class(
    storage: &Storage,
    vertex: VertexId,
    tolerance: f64,
    vertices: &mut Vec<VertexId>,
    tolerances: &mut Vec<f64>,
    parents: &mut Vec<VertexId>,
) -> Option<VertexId> {
    for (idx, v) in vertices.iter().enumerate() {
        if *v == vertex {
            tolerances[idx] = tolerances[idx].max(tolerance);
            return Some(vertex);
        }
    }
    vertices.push(vertex);
    tolerances.push(tolerance.max(storage.vertex(vertex).tolerance));
    parents.push(vertex);
    Some(vertex)
}

fn build_tolerance_vertex_classes(
    storage: &Storage,
    data: &[CoEdgeEndpointData],
) -> Option<(Vec<VertexId>, Vec<VertexId>)> {
    if data.is_empty() {
        return Some((Vec::new(), Vec::new()));
    }
    let mut vertices = Vec::new();
    let mut tolerances = Vec::new();
    let mut parents = Vec::new();
    let mut starts = Vec::with_capacity(data.len());
    let mut ends = Vec::with_capacity(data.len());

    for d in data {
        let start = add_or_update_vertex_class(
            storage,
            d.start_vertex,
            d.start_tolerance,
            &mut vertices,
            &mut tolerances,
            &mut parents,
        )?;
        let end = add_or_update_vertex_class(
            storage,
            d.end_vertex,
            d.end_tolerance,
            &mut vertices,
            &mut tolerances,
            &mut parents,
        )?;
        if !start.is_valid_in(storage.nb(NodeKind::Vertex))
            || !end.is_valid_in(storage.nb(NodeKind::Vertex))
        {
            return None;
        }
        starts.push(start);
        ends.push(end);
    }

    let n = vertices.len();
    for outer in 0..n {
        let p_outer = storage.vertex(vertices[outer]).point;
        for inner in (outer + 1)..n {
            let tol = tolerances[outer].max(tolerances[inner]);
            let p_inner = storage.vertex(vertices[inner]).point;
            if p_outer.distance(&p_inner) <= tol {
                unite_classes(&vertices, &mut parents, vertices[outer], vertices[inner]);
            }
        }
    }

    for i in 0..data.len() {
        starts[i] = root_class(&vertices, &mut parents, starts[i]);
        ends[i] = root_class(&vertices, &mut parents, ends[i]);
    }
    Some((starts, ends))
}

fn build_best_effort_runs(
    input: &[CoEdgeId],
    starts: &[VertexId],
    ends: &[VertexId],
) -> Vec<CoEdgeId> {
    let mut ordered = Vec::new();
    if starts.len() != input.len() || ends.len() != input.len() {
        return ordered;
    }
    let n = input.len();
    let mut used = vec![false; n];
    let mut run_start_offsets = Vec::new();
    let mut run_lengths = Vec::new();
    let mut run_first_edges = Vec::new();
    let mut flat_run_edges = Vec::new();
    let mut nb_used = 0usize;

    while nb_used < n {
        let mut run_start = None;
        for i in 0..n {
            if used[i] {
                continue;
            }
            let mut has_incoming = false;
            for j in 0..n {
                if !used[j] && j != i && ends[j] == starts[i] {
                    has_incoming = true;
                    break;
                }
            }
            if !has_incoming {
                run_start = Some(i);
                break;
            }
        }
        if run_start.is_none() {
            for i in 0..n {
                if !used[i] {
                    run_start = Some(i);
                    break;
                }
            }
        }
        let Some(mut current) = run_start else {
            break;
        };
        run_start_offsets.push(flat_run_edges.len());
        run_first_edges.push(current);
        let mut run_len = 0usize;
        loop {
            used[current] = true;
            nb_used += 1;
            run_len += 1;
            flat_run_edges.push(current);
            let current_end = ends[current];
            let mut next = None;
            for i in 0..n {
                if !used[i] && starts[i] == current_end {
                    next = Some(i);
                    break;
                }
            }
            match next {
                Some(i) => current = i,
                None => break,
            }
        }
        run_lengths.push(run_len);
    }

    let nb_runs = run_lengths.len();
    let mut run_used = vec![false; nb_runs];
    for _ in 0..nb_runs {
        let mut best = None;
        for r in 0..nb_runs {
            if run_used[r] {
                continue;
            }
            let better = match best {
                None => true,
                Some(b) => {
                    run_lengths[r] > run_lengths[b]
                        || (run_lengths[r] == run_lengths[b]
                            && run_first_edges[r] < run_first_edges[b])
                }
            };
            if better {
                best = Some(r);
            }
        }
        let Some(best_run) = best else {
            break;
        };
        run_used[best_run] = true;
        let offset = run_start_offsets[best_run];
        let len = run_lengths[best_run];
        for k in 0..len {
            ordered.push(input[flat_run_edges[offset + k]]);
        }
    }
    ordered
}

/// `BuildCoEdgeOrder` (`pxx:684-749`).
pub fn build_coedge_order(
    storage: &Storage,
    expected_wire: WireId,
    input: &[CoEdgeId],
) -> (WireCoEdgeOrderStatus, Vec<CoEdgeId>) {
    if !coedge_ids_are_unique(input) {
        return (WireCoEdgeOrderStatus::InvalidInput, Vec::new());
    }
    if input.is_empty() {
        return (WireCoEdgeOrderStatus::Connected, Vec::new());
    }
    let Some(data) = collect_coedge_endpoint_data(storage, expected_wire, input) else {
        return (WireCoEdgeOrderStatus::InvalidInput, Vec::new());
    };

    let exact_starts: Vec<_> = data.iter().map(|d| d.start_vertex).collect();
    let exact_ends: Vec<_> = data.iter().map(|d| d.end_vertex).collect();
    if class_order_is_connected(&exact_starts, &exact_ends) {
        return (
            WireCoEdgeOrderStatus::Connected,
            data.iter().map(|d| d.coedge_id).collect(),
        );
    }
    if let Some(ordered) =
        build_connected_wire_order_by_classes(input, &exact_starts, &exact_ends)
    {
        return (WireCoEdgeOrderStatus::Reordered, ordered);
    }

    let Some((tol_starts, tol_ends)) = build_tolerance_vertex_classes(storage, &data) else {
        return (WireCoEdgeOrderStatus::InvalidInput, Vec::new());
    };
    if class_order_is_connected(&tol_starts, &tol_ends) {
        return (
            WireCoEdgeOrderStatus::ToleranceOrdered,
            data.iter().map(|d| d.coedge_id).collect(),
        );
    }
    if let Some(ordered) =
        build_connected_wire_order_by_classes(input, &tol_starts, &tol_ends)
    {
        return (WireCoEdgeOrderStatus::ToleranceOrdered, ordered);
    }

    let ordered = build_best_effort_runs(input, &tol_starts, &tol_ends);
    if ordered.len() == input.len() {
        (WireCoEdgeOrderStatus::Partial, ordered)
    } else {
        (WireCoEdgeOrderStatus::InvalidInput, ordered)
    }
}

pub fn is_wire_order_warning(status: WireCoEdgeOrderStatus) -> bool {
    matches!(
        status,
        WireCoEdgeOrderStatus::ToleranceOrdered
            | WireCoEdgeOrderStatus::Partial
            | WireCoEdgeOrderStatus::InvalidInput
    )
}
