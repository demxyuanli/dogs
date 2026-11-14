//! `BRepGraph_Deduplicate` — deep geometry deduplication over an existing graph.
//!
//! Source: `BRepGraph_Deduplicate.hxx` / `.cxx` (~1115 lines).
//! Entity-merge phases live in `deduplicate_merge.rs`.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::{ANGULAR, CONFUSION};
use occt_geom::{Curve, CurveHasher, Surface, SurfaceHasher};

use super::deferred_scope::DeferredScope;
use super::graph::BRepGraph;
use super::layer_history::HistoryKind;
use super::node_id::NodeKind;
use super::wire_order::WireCoEdgeOrderStatus;
use super::{EdgeId, FaceId, WireId};

mod deduplicate_merge;

/// `BRepGraph_Deduplicate::Options` (`hxx:36-43`).
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub analyze_only: bool,
    pub history_mode: bool,
    pub merge_entities_when_safe: bool,
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            analyze_only: false,
            history_mode: true,
            merge_entities_when_safe: false,
            comp_tolerance: ANGULAR,
            hash_tolerance: CONFUSION,
        }
    }
}

/// `BRepGraph_Deduplicate::Result` (`hxx:46-68`).
#[derive(Debug, Clone, Default)]
pub struct Result {
    pub nb_canonical_surfaces: u32,
    pub nb_canonical_curves: u32,
    pub nb_surface_rewrites: u32,
    pub nb_curve_rewrites: u32,
    pub nb_nullified_surfaces: u32,
    pub nb_nullified_curves: u32,
    pub nb_history_records: u32,
    pub is_entity_merge_applied: bool,
    pub nb_merged_vertices: u32,
    pub nb_merged_edges: u32,
    pub nb_merged_wires: u32,
    pub nb_merged_faces: u32,
    pub nb_reordered_wires: u32,
    pub nb_tolerance_ordered_wires: u32,
    pub nb_partial_ordered_wires: u32,
    pub affected_faces: Vec<FaceId>,
    pub affected_edges: Vec<EdgeId>,
}

/// `BRepGraph_Deduplicate::Perform(graph)` (`cxx:120-123`).
pub fn perform(graph: &mut BRepGraph) -> Result {
    perform_with(graph, Options::default())
}

/// `BRepGraph_Deduplicate::Perform(graph, Options)` (`cxx:127-1114`).
pub fn perform_with(graph: &mut BRepGraph, options: Options) -> Result {
    let mut result = Result::default();
    if graph.is_empty() {
        return result;
    }

    // `BRepGraph_DeferredScope` (`cxx:135`).
    let mut deferred = DeferredScope::new(graph);
    let graph = deferred.graph_mut();

    // `LayerRegistry().Ensure<LayerHistory>` + `SetEnabled(HistoryMode)` (`cxx:137-139`).
    graph
        .layer_history_mut()
        .set_enabled(options.history_mode);

    // Geometry dedup scope (`cxx:150-292`).
    // `GeomHash_SurfaceHasher` / `GeomHash_CurveHasher` (`cxx:141-142`,
    // `:154-158`, `:189-195`).
    let surf_hasher = SurfaceHasher::new(options.comp_tolerance, options.hash_tolerance);
    let curve_hasher = CurveHasher::new(options.comp_tolerance, options.hash_tolerance);

    // Bucket by geometric hash; equality via GeomHash (`NCollection_DataMap`
    // with GeomHash_*Hasher).
    let mut surf_to_canonical: HashMap<u64, Vec<(Arc<dyn Surface>, FaceId)>> = HashMap::new();
    let mut surf_rewrite: HashMap<FaceId, FaceId> = HashMap::new();

    let nb_faces = graph.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        if graph.storage().is_node_removed(face_id.to_node_id()) {
            continue;
        }
        if !super::tool::face::has_surface(graph, face_id) {
            continue;
        }
        let Some(face_surf) = super::tool::face::surface(graph, face_id) else {
            continue;
        };
        let h = surf_hasher.hash(&face_surf);
        let bucket = surf_to_canonical.entry(h).or_default();
        if let Some((_, canon)) = bucket
            .iter()
            .find(|(s, _)| surf_hasher.eq(s, &face_surf))
        {
            if *canon != face_id {
                surf_rewrite.insert(face_id, *canon);
            }
        } else {
            bucket.push((face_surf, face_id));
        }
    }

    let mut curve_to_canonical: HashMap<u64, Vec<(Arc<dyn Curve>, EdgeId)>> = HashMap::new();
    let mut curve_rewrite: HashMap<EdgeId, EdgeId> = HashMap::new();

    let nb_edges = graph.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if graph.storage().is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        if !super::tool::edge::has_curve(graph, edge_id) {
            continue;
        }
        let Some(edge_curve) = super::tool::edge::curve(graph, edge_id) else {
            continue;
        };
        let h = curve_hasher.hash(&edge_curve);
        let bucket = curve_to_canonical.entry(h).or_default();
        if let Some((_, canon)) = bucket
            .iter()
            .find(|(c, _)| curve_hasher.eq(c, &edge_curve))
        {
            if *canon != edge_id {
                curve_rewrite.insert(edge_id, *canon);
            }
        } else {
            bucket.push((edge_curve, edge_id));
        }
    }

    result.nb_canonical_surfaces = nb_faces.saturating_sub(surf_rewrite.len() as u32);
    result.nb_canonical_curves = nb_edges.saturating_sub(curve_rewrite.len() as u32);

    if options.analyze_only && !options.merge_entities_when_safe {
        return result;
    }

    if !options.analyze_only {
        let rewrite_faces: Vec<(FaceId, FaceId)> = surf_rewrite.into_iter().collect();
        for (face_id, canon_face_id) in rewrite_faces {
            let Some(canon_surf) = super::tool::face::surface(graph, canon_face_id) else {
                continue;
            };
            graph
                .editor_gen()
                .faces()
                .set_surface(face_id, Some(canon_surf));
            result.nb_surface_rewrites += 1;
            result.affected_faces.push(face_id);
            // `aHistory.Record("Dedup:CanonicalizeSurface", ...)` (`cxx:253-257`).
            graph.layer_history_mut().record(
                "Dedup:CanonicalizeSurface",
                face_id.to_node_id(),
                &[canon_face_id.to_node_id()],
                HistoryKind::Modified,
            );
            result.nb_history_records += 1;
        }

        let rewrite_edges: Vec<(EdgeId, EdgeId)> = curve_rewrite.into_iter().collect();
        for (edge_id, canon_edge_id) in rewrite_edges {
            let Some(canon_curve) = super::tool::edge::curve(graph, canon_edge_id) else {
                continue;
            };
            let (first, last) = super::tool::edge::range(graph, edge_id);
            graph
                .editor_gen()
                .edges()
                .set_curve(edge_id, Some(canon_curve), first, last);
            result.nb_curve_rewrites += 1;
            result.affected_edges.push(edge_id);
            // `aHistory.Record("Dedup:CanonicalizeCurve", ...)` (`cxx:280-284`).
            graph.layer_history_mut().record(
                "Dedup:CanonicalizeCurve",
                edge_id.to_node_id(),
                &[canon_edge_id.to_node_id()],
                HistoryKind::Modified,
            );
            result.nb_history_records += 1;
        }
    }

    if !options.merge_entities_when_safe {
        result.is_entity_merge_applied = false;
        return result;
    }

    deduplicate_merge::merge_entities(graph, &options, &mut result);
    result
}

/// `CanonicalizeWireOrders` (`cxx:86-116`).
pub(crate) fn canonicalize_wire_orders(graph: &mut BRepGraph, result: &mut Result) {
    let nb_wires = graph.storage().nb(NodeKind::Wire);
    for i in 0..nb_wires {
        let wire_id = WireId::new(i);
        if graph.storage().is_node_removed(wire_id.to_node_id()) {
            continue;
        }
        let status = graph
            .storage_mut()
            .canonicalize_wire_coedge_order_status(wire_id);
        match status {
            WireCoEdgeOrderStatus::Reordered => {
                result.nb_reordered_wires += 1;
                graph.mark_node_modified(wire_id.to_node_id());
            }
            WireCoEdgeOrderStatus::ToleranceOrdered => {
                result.nb_tolerance_ordered_wires += 1;
                graph.mark_node_modified(wire_id.to_node_id());
            }
            WireCoEdgeOrderStatus::Partial => {
                result.nb_partial_ordered_wires += 1;
                graph.mark_node_modified(wire_id.to_node_id());
            }
            _ => {}
        }
    }
}

