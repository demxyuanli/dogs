//! Topology bottom-up rebuild for `BRepGraph_Compact::Perform`.
//!
//! Source: `BRepGraph_Compact.cxx:360-909` (Vertex through CompSolid +
//! RebuildDerivedRelations).

use super::compact::CompactMaps;
use super::definition::{CompSolidDef, WireDef};
use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::ref_id::RefKind;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, ShellId, SolidId, VertexId, WireId,
};

/// Rebuild topology defs into `new_graph` (`cxx:360-909`).
///
/// Returns false only on unexpected identity assert failure (maps out of sync).
pub(crate) fn rebuild_topology(
    old: &BRepGraph,
    new: &mut BRepGraph,
    maps: &mut CompactMaps,
) -> bool {
    if !rebuild_vertices(old, new, maps) {
        return false;
    }
    rebuild_edges(old, new, maps);
    if !rebuild_wires(old, new, maps) {
        return false;
    }
    rebuild_faces(old, new, maps);
    remap_free_coedges(old, new, maps);
    transfer_coedge_attributes(old, new, maps);
    rebuild_shells(old, new, maps);
    rebuild_solids(old, new, maps);
    if !rebuild_compounds(old, new, maps) {
        return false;
    }
    rebuild_compsolids(old, new, maps);
    new.storage_mut().rebuild_derived_relations();
    true
}

/// Vertices (`cxx:361-390`).
fn rebuild_vertices(old: &BRepGraph, new: &mut BRepGraph, maps: &CompactMaps) -> bool {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Vertex) {
        let old_id = VertexId::new(i);
        let Some(&expected) = maps.vertices.get(&old_id) else {
            continue;
        };
        let old_def = storage.vertex(old_id);
        let new_id = new
            .editor_gen()
            .vertices()
            .add(old_def.point, old_def.tolerance);
        if new_id != expected {
            return false;
        }
    }
    for i in 0..storage.nb(NodeKind::Vertex) {
        let old_id = VertexId::new(i);
        let Some(&new_id) = maps.vertices.get(&old_id) else {
            continue;
        };
        let old_def = storage.vertex(old_id);
        let dst = new.storage_mut().vertex_mut(new_id);
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
    true
}

/// Edges (`cxx:392-469`).
fn rebuild_edges(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Edge) {
        let old_edge_id = EdgeId::new(i);
        if !maps.edges.contains_key(&old_edge_id) {
            continue;
        }
        let old_edge = storage.edge(old_edge_id);

        let (new_start, old_start_ref) = remap_edge_vertex_end(
            storage,
            maps,
            old_edge.start_vertex_ref_id,
        );
        let (new_end, old_end_ref) =
            remap_edge_vertex_end(storage, maps, old_edge.end_vertex_ref_id);

        let (curve, first, last) = edge_curve_range(storage, old_edge_id);
        let new_edge_id = new.editor_gen().edges().add(
            new_start,
            new_end,
            curve,
            first,
            last,
            old_edge.tolerance,
        );

        let (new_start_ref, new_end_ref) = {
            let e = new.storage().edge(new_edge_id);
            (e.start_vertex_ref_id, e.end_vertex_ref_id)
        };
        if old_edge.start_vertex_ref_id.is_valid() && new_start_ref.is_valid() {
            if let Some(old_ref) = old_start_ref {
                let ori = storage.vertex_ref(old_ref).orientation;
                new.storage_mut().vertex_refs[new_start_ref.index as usize].orientation = ori;
                maps.vertex_refs.insert(old_ref, new_start_ref);
            }
        }
        if old_edge.end_vertex_ref_id.is_valid() && new_end_ref.is_valid() {
            if let Some(old_ref) = old_end_ref {
                let ori = storage.vertex_ref(old_ref).orientation;
                new.storage_mut().vertex_refs[new_end_ref.index as usize].orientation = ori;
                maps.vertex_refs.insert(old_ref, new_end_ref);
            }
        }
    }
    for i in 0..storage.nb(NodeKind::Edge) {
        let old_id = EdgeId::new(i);
        let Some(&new_id) = maps.edges.get(&old_id) else {
            continue;
        };
        let old_def = storage.edge(old_id);
        let dst = new.storage_mut().edge_mut(new_id);
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}

fn remap_edge_vertex_end(
    storage: &super::storage::Storage,
    maps: &CompactMaps,
    ref_id: super::ref_id::VertexRefId,
) -> (VertexId, Option<super::ref_id::VertexRefId>) {
    if !ref_id.is_valid_in(storage.nb_vertex_refs()) {
        return (VertexId::invalid(), None);
    }
    let old_vtx = storage.vertex_ref(ref_id).child_vertex_id;
    let new_vtx = if old_vtx.is_valid() {
        maps.vertices
            .get(&old_vtx)
            .copied()
            .unwrap_or_else(VertexId::invalid)
    } else {
        VertexId::invalid()
    };
    (new_vtx, Some(ref_id))
}

fn edge_curve_range(
    storage: &super::storage::Storage,
    edge_id: EdgeId,
) -> (Option<std::sync::Arc<dyn occt_geom::Curve>>, f64, f64) {
    let rep_id = storage.edge(edge_id).curve3d_rep_id;
    if !rep_id.is_valid_in(storage.nb_edge_curves3d())
        || storage.is_rep_removed(super::rep_id::RepKind::EdgeCurve3D, rep_id.index)
    {
        return (None, 0.0, 0.0);
    }
    let rep = storage.edge_curve3d_rep(rep_id);
    (rep.curve.clone(), rep.param_first, rep.param_last)
}

/// Wires (`cxx:474-530`).
fn rebuild_wires(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) -> bool {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Wire) {
        let old_wire_id = WireId::new(i);
        if !maps.wires.contains_key(&old_wire_id) {
            continue;
        }
        let new_wire_id = {
            let dst = new.storage_mut();
            let id = dst.append_wire(WireDef::default());
            let _ = dst.allocate_node_uid(id.to_node_id());
            id
        };
        let Some(&expected) = maps.wires.get(&old_wire_id) else {
            return false;
        };
        if new_wire_id != expected {
            return false;
        }

        let mut old_coedges = Vec::new();
        let mut new_coedges = Vec::new();
        for &coedge_id in &storage.wire_relations(old_wire_id).coedge_ids {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || storage.is_node_removed(coedge_id.to_node_id())
            {
                continue;
            }
            let old_ce = storage.coedge(coedge_id);
            let new_edge = maps
                .edges
                .get(&old_ce.child_edge_id)
                .copied()
                .unwrap_or_else(EdgeId::invalid);
            if !new_edge.is_valid() {
                continue;
            }
            let new_ce = new.storage_mut().create_coedge_use(
                new_wire_id,
                new_edge,
                FaceId::invalid(),
                old_ce.orientation,
            );
            let _ = new.storage_mut().allocate_node_uid(new_ce.to_node_id());
            // Preserve coedge UID from old (`allocateUID` then OwnGen/UID copy later).
            new.storage_mut().coedge_mut(new_ce).base.uid = old_ce.base.uid;
            new.storage_mut().coedge_mut(new_ce).base.own_gen = old_ce.base.own_gen;
            new.storage_mut().coedge_mut(new_ce).base.subtree_gen = old_ce.base.subtree_gen;
            old_coedges.push(coedge_id);
            new_coedges.push(new_ce);
        }
        for (old_ce, new_ce) in old_coedges.iter().zip(new_coedges.iter()) {
            maps.coedges.insert(*old_ce, *new_ce);
        }
    }
    for i in 0..storage.nb(NodeKind::Wire) {
        let old_id = WireId::new(i);
        let Some(&new_id) = maps.wires.get(&old_id) else {
            continue;
        };
        let old_def = storage.wires[old_id.index as usize];
        let dst = &mut new.storage_mut().wires[new_id.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
    true
}

/// Faces (`cxx:532-609`).
fn rebuild_faces(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Face) {
        let old_face_id = FaceId::new(i);
        if !maps.faces.contains_key(&old_face_id) {
            continue;
        }
        let old_face = storage.face(old_face_id);
        let surface = face_surface(storage, old_face_id);

        let mut first_wire = WireId::invalid();
        let mut next_wires = Vec::new();
        let mut old_wire_refs = Vec::new();
        for &ref_id in &storage.face_relations(old_face_id).wire_ref_ids {
            if !ref_id.is_valid_in(storage.nb_wire_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let child = storage.wire_ref(ref_id).child_wire_id;
            let remapped = maps
                .wires
                .get(&child)
                .copied()
                .unwrap_or_else(WireId::invalid);
            if !remapped.is_valid() {
                continue;
            }
            if !first_wire.is_valid() {
                first_wire = remapped;
            } else {
                next_wires.push(remapped);
            }
            old_wire_refs.push(ref_id);
        }

        let new_face_id = new.editor_gen().faces().add(
            surface,
            first_wire,
            &next_wires,
            old_face.tolerance,
        );

        let new_wire_refs = new
            .storage()
            .face_relations(new_face_id)
            .wire_ref_ids
            .clone();
        for (idx, &old_ref) in old_wire_refs.iter().enumerate() {
            if idx >= new_wire_refs.len() {
                break;
            }
            let new_ref = new_wire_refs[idx];
            let ori = storage.wire_ref(old_ref).orientation;
            new.storage_mut().wire_refs[new_ref.index as usize].orientation = ori;
            maps.wire_refs.insert(old_ref, new_ref);
        }
    }
    for i in 0..storage.nb(NodeKind::Face) {
        let old_id = FaceId::new(i);
        let Some(&new_id) = maps.faces.get(&old_id) else {
            continue;
        };
        let old_def = storage.face(old_id);
        let dst = new.storage_mut().face_mut(new_id);
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}

fn face_surface(
    storage: &super::storage::Storage,
    face_id: FaceId,
) -> Option<std::sync::Arc<dyn occt_geom::Surface>> {
    let rep_id = storage.face(face_id).surface_rep_id;
    if !rep_id.is_valid_in(storage.nb_face_surfaces())
        || storage.is_rep_removed(super::rep_id::RepKind::FaceSurface, rep_id.index)
    {
        return None;
    }
    storage.face_surface_rep(rep_id).surface.clone()
}

/// Free coedge remap by (ChildEdgeId, FaceId) (`cxx:611-650`).
fn remap_free_coedges(old: &BRepGraph, new: &BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::CoEdge) {
        let old_ce_id = CoEdgeId::new(i);
        if maps.coedges.contains_key(&old_ce_id) {
            continue;
        }
        if storage.is_node_removed(old_ce_id.to_node_id()) {
            continue;
        }
        let old_ce = storage.coedge(old_ce_id);
        let remapped_edge = maps
            .edges
            .get(&old_ce.child_edge_id)
            .copied()
            .unwrap_or_else(EdgeId::invalid);
        let remapped_face = maps
            .faces
            .get(&old_ce.face_id)
            .copied()
            .unwrap_or_else(FaceId::invalid);
        if !remapped_edge.is_valid() || !remapped_face.is_valid() {
            continue;
        }
        let new_storage = new.storage();
        for j in 0..new_storage.nb(NodeKind::CoEdge) {
            let new_ce_id = CoEdgeId::new(j);
            if new_storage.is_node_removed(new_ce_id.to_node_id()) {
                continue;
            }
            if maps.coedges.values().any(|&v| v == new_ce_id) {
                continue;
            }
            let new_ce = new_storage.coedge(new_ce_id);
            if new_ce.child_edge_id == remapped_edge && new_ce.face_id == remapped_face {
                maps.coedges.insert(old_ce_id, new_ce_id);
                break;
            }
        }
    }
}

/// Transfer face/PCurve onto remapped coedges (`cxx:652-702`).
fn transfer_coedge_attributes(old: &BRepGraph, new: &mut BRepGraph, maps: &CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::CoEdge) {
        let old_ce_id = CoEdgeId::new(i);
        let Some(&new_ce_id) = maps.coedges.get(&old_ce_id) else {
            continue;
        };
        let old_ce = storage.coedge(old_ce_id);
        let new_face = maps
            .faces
            .get(&old_ce.face_id)
            .copied()
            .unwrap_or_else(FaceId::invalid);
        new.storage_mut().coedge_mut(new_ce_id).face_id = new_face;
        new.editor_gen()
            .coedges()
            .set_orientation(new_ce_id, old_ce.orientation);

        if !new_face.is_valid() {
            new.editor_gen().coedges().reset_pcurve_binding(new_ce_id);
            continue;
        }

        if old_ce.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
            && !storage.is_rep_removed(
                super::rep_id::RepKind::CoEdgeCurve2D,
                old_ce.curve2d_rep_id.index,
            )
        {
            let rep = storage.coedge_curve2d_rep(old_ce.curve2d_rep_id);
            if let Some(curve) = rep.curve.clone() {
                new.editor_gen().coedges().set_pcurve(
                    new_ce_id,
                    Some(curve),
                    rep.param_first,
                    rep.param_last,
                );
            }
        } else if !old_ce.curve2d_rep_id.is_valid() {
            // SetParamRange for coedges without PCurve (`cxx:695-701`).
            // Without a curve2d rep, param range lives only if later created;
            // leave as no-op when no old range storage exists beyond Curve2DRep.
            let _ = (0.0_f64, 0.0_f64);
        }
    }
}

/// Shells (`cxx:704-745`).
fn rebuild_shells(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Shell) {
        let old_shell_id = ShellId::new(i);
        if !maps.shells.contains_key(&old_shell_id) {
            continue;
        }
        let new_shell_id = new.editor_gen().shells().add();
        for &ref_id in &storage.shell_relations(old_shell_id).face_ref_ids {
            if !ref_id.is_valid_in(storage.nb_face_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let fr = storage.face_ref(ref_id);
            let new_face = maps
                .faces
                .get(&fr.child_face_id)
                .copied()
                .unwrap_or_else(FaceId::invalid);
            if !new_face.is_valid() {
                continue;
            }
            let new_ref =
                new.editor_gen()
                    .shells()
                    .append_face(new_shell_id, new_face, fr.orientation);
            if new_ref.is_valid() {
                maps.face_refs.insert(ref_id, new_ref);
            }
        }
    }
    for i in 0..storage.nb(NodeKind::Shell) {
        let old_id = ShellId::new(i);
        let Some(&new_id) = maps.shells.get(&old_id) else {
            continue;
        };
        let old_def = storage.shells[old_id.index as usize];
        let dst = &mut new.storage_mut().shells[new_id.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}

/// Solids (`cxx:747-787`).
fn rebuild_solids(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Solid) {
        let old_solid_id = SolidId::new(i);
        if !maps.solids.contains_key(&old_solid_id) {
            continue;
        }
        let new_solid_id = new.editor_gen().solids().add();
        for &ref_id in &storage.solid_relations(old_solid_id).shell_ref_ids {
            if !ref_id.is_valid_in(storage.nb_shell_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let sr = storage.shell_ref(ref_id);
            let new_shell = maps
                .shells
                .get(&sr.child_shell_id)
                .copied()
                .unwrap_or_else(ShellId::invalid);
            if !new_shell.is_valid() {
                continue;
            }
            let new_ref =
                new.editor_gen()
                    .solids()
                    .append_shell(new_solid_id, new_shell, sr.orientation);
            if new_ref.is_valid() {
                maps.shell_refs.insert(ref_id, new_ref);
            }
        }
    }
    for i in 0..storage.nb(NodeKind::Solid) {
        let old_id = SolidId::new(i);
        let Some(&new_id) = maps.solids.get(&old_id) else {
            continue;
        };
        let old_def = storage.solids[old_id.index as usize];
        let dst = &mut new.storage_mut().solids[new_id.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}

/// Compounds (`cxx:789-847`).
fn rebuild_compounds(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) -> bool {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Compound) {
        let old_id = CompoundId::new(i);
        let Some(&expected) = maps.compounds.get(&old_id) else {
            continue;
        };
        let new_id = new.editor_gen().compounds().add(&[]);
        if new_id != expected {
            return false;
        }
    }
    for i in 0..storage.nb(NodeKind::Compound) {
        let old_id = CompoundId::new(i);
        let Some(&new_id) = maps.compounds.get(&old_id) else {
            continue;
        };
        for &ref_id in &storage.compound_relations(old_id).child_ref_ids {
            if !ref_id.is_valid_in(storage.nb_child_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let cr = storage.child_ref(ref_id);
            let new_child = maps.remap_node(cr.child_node_id);
            if !new_child.is_valid() {
                continue;
            }
            let new_ref =
                new.editor_gen()
                    .compounds()
                    .append(new_id, new_child, cr.orientation);
            if new_ref.is_valid() {
                new.storage_mut().child_refs[new_ref.index as usize].local_location =
                    cr.local_location.clone();
                maps.child_refs.insert(ref_id, new_ref);
            }
        }
    }
    for i in 0..storage.nb(NodeKind::Compound) {
        let old_id = CompoundId::new(i);
        let Some(&new_id) = maps.compounds.get(&old_id) else {
            continue;
        };
        let old_def = storage.compounds[old_id.index as usize];
        let dst = &mut new.storage_mut().compounds[new_id.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
    true
}

/// CompSolids (`cxx:849-906`).
fn rebuild_compsolids(old: &BRepGraph, new: &mut BRepGraph, maps: &mut CompactMaps) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::CompSolid) {
        let old_id = CompSolidId::new(i);
        if !maps.compsolids.contains_key(&old_id) {
            continue;
        }
        let mut solids = Vec::new();
        let mut old_solid_refs = Vec::new();
        for &ref_id in &storage.compsolid_relations(old_id).solid_ref_ids {
            if !ref_id.is_valid_in(storage.nb_solid_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let sr = storage.solid_ref(ref_id);
            let new_solid = maps
                .solids
                .get(&sr.child_solid_id)
                .copied()
                .unwrap_or_else(SolidId::invalid);
            if new_solid.is_valid() {
                solids.push(new_solid);
                old_solid_refs.push(ref_id);
            }
        }
        let new_id = {
            let dst = new.storage_mut();
            let id = dst.append_compsolid(CompSolidDef::default());
            let _ = dst.allocate_node_uid(id.to_node_id());
            for &solid_id in &solids {
                let new_ref =
                    dst.attach_solid_to_compsolid(id, solid_id, ParityOrientation::forward());
                let _ = dst.allocate_ref_uid(RefKind::Solid, new_ref.index);
            }
            id
        };
        let new_refs = new.storage().compsolid_relations(new_id).solid_ref_ids.clone();
        for (idx, &old_ref) in old_solid_refs.iter().enumerate() {
            if idx >= new_refs.len() {
                break;
            }
            let ori = storage.solid_ref(old_ref).orientation;
            new.storage_mut().solid_refs[new_refs[idx].index as usize].orientation = ori;
            maps.solid_refs.insert(old_ref, new_refs[idx]);
        }
    }
    for i in 0..storage.nb(NodeKind::CompSolid) {
        let old_id = CompSolidId::new(i);
        let Some(&new_id) = maps.compsolids.get(&old_id) else {
            continue;
        };
        let old_def = storage.compsolids[old_id.index as usize];
        let dst = &mut new.storage_mut().compsolids[new_id.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}
