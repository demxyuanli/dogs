//! `EdgeOps::Split` (`BRepGraph_EditorView.cxx:3501-3919`).

use super::editor_setters::EdgeOps;
use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::{CoEdgeId, EdgeId, VertexId};

impl EdgeOps<'_> {
    /// `EdgeOps::Split` (`EditorView.cxx:3501-3919`).
    pub fn split(
        &mut self,
        edge_id: EdgeId,
        split_vertex: VertexId,
        split_param: f64,
    ) -> (EdgeId, EdgeId) {
        use super::definition::{CoEdgeDef, EdgeDef};
        use super::item_id::ItemId;
        use super::parity_orientation::ParityOrientation;
        use super::rep_id::RepKind;

        let item = ItemId::from_node(edge_id.to_node_id());
        let unlocked = {
            let gen = super::editor::EditorGen::new(self.graph);
            gen.require_unlocked(item) && gen.require_no_active_guard(item)
        };
        if !unlocked {
            return (EdgeId::default(), EdgeId::default());
        }

        let storage = self.graph.storage();
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || !split_vertex.is_valid_in(storage.nb(NodeKind::Vertex))
            || storage.is_node_removed(split_vertex.to_node_id())
            || storage.is_node_removed(edge_id.to_node_id())
        {
            return (EdgeId::default(), EdgeId::default());
        }

        let orig = *storage.edge(edge_id);
        let (orig_first, orig_last) = if orig.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
            && !storage.is_rep_removed(RepKind::EdgeCurve3D, orig.curve3d_rep_id.index)
        {
            let use_rec = storage.edge_curve3d_rep(orig.curve3d_rep_id);
            (use_rec.param_first, use_rec.param_last)
        } else {
            (0.0, 0.0)
        };
        if !(orig_first < split_param && split_param < orig_last) {
            return (EdgeId::default(), EdgeId::default());
        }

        let orig_curve_rep = orig.curve3d_rep_id;
        let orig_poly_rep = orig.polygon3d_rep_id;
        let orig_tol = orig.tolerance;
        let orig_start_ref = orig.start_vertex_ref_id;
        let orig_end_ref = orig.end_vertex_ref_id;
        let orig_start_child = if orig_start_ref.is_valid_in(storage.nb_vertex_refs()) {
            storage.vertex_ref(orig_start_ref).child_vertex_id
        } else {
            VertexId::default()
        };
        let orig_end_child = if orig_end_ref.is_valid_in(storage.nb_vertex_refs()) {
            storage.vertex_ref(orig_end_ref).child_vertex_id
        } else {
            VertexId::default()
        };

        let mut orig_wires = Vec::new();
        {
            let mut wires = self.graph.topo().edges().wires_of(edge_id);
            while wires.more() {
                orig_wires.push(wires.current_id());
                wires.next();
            }
        }

        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let sub_a = storage.append_edge(EdgeDef::default());
        let sub_b = storage.append_edge(EdgeDef::default());

        let copy_curve = |storage: &mut super::storage::Storage,
                          parent: EdgeId,
                          first: f64,
                          last: f64| {
            if !orig_curve_rep.is_valid_in(storage.nb_edge_curves3d())
                || storage.is_rep_removed(RepKind::EdgeCurve3D, orig_curve_rep.index)
            {
                return super::rep_id::EdgeCurve3DRepId::default();
            }
            let curve = storage.edge_curve3d_rep(orig_curve_rep).curve.clone();
            let rid = storage.append_edge_curve3d_rep();
            let use_rec = storage.edge_curve3d_rep_mut(rid);
            use_rec.parent_edge_id = parent;
            use_rec.curve = curve;
            use_rec.param_first = first;
            use_rec.param_last = last;
            rid
        };
        let copy_poly = |storage: &mut super::storage::Storage, parent: EdgeId| {
            if !orig_poly_rep.is_valid_in(storage.nb_edge_polygons3d())
                || storage.is_rep_removed(RepKind::EdgePolygon3D, orig_poly_rep.index)
            {
                return super::rep_id::EdgePolygon3DRepId::default();
            }
            let polygon = storage.edge_polygon3d_rep(orig_poly_rep).polygon.clone();
            let rid = storage.append_edge_polygon3d_rep();
            let use_rec = storage.edge_polygon3d_rep_mut(rid);
            use_rec.parent_edge_id = parent;
            use_rec.polygon = polygon;
            rid
        };

        let mut sub_a_start = super::ref_id::VertexRefId::default();
        if orig_start_ref.is_valid_in(storage.nb_vertex_refs()) {
            let ori = storage.vertex_ref(orig_start_ref).orientation;
            let vid = storage.vertex_ref(orig_start_ref).child_vertex_id;
            sub_a_start = storage.append_vertex_ref_filled(vid, ori, sub_a);
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, sub_a_start.index);
        }
        let sub_a_end = if split_vertex.is_valid() {
            let rid = storage.append_vertex_ref_filled(
                split_vertex,
                ParityOrientation::reversed(),
                sub_a,
            );
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, rid.index);
            rid
        } else {
            super::ref_id::VertexRefId::default()
        };
        let sub_b_start = if split_vertex.is_valid() {
            let rid = storage.append_vertex_ref_filled(
                split_vertex,
                ParityOrientation::forward(),
                sub_b,
            );
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, rid.index);
            rid
        } else {
            super::ref_id::VertexRefId::default()
        };
        let mut sub_b_end = super::ref_id::VertexRefId::default();
        if orig_end_ref.is_valid_in(storage.nb_vertex_refs()) {
            let ori = storage.vertex_ref(orig_end_ref).orientation;
            let vid = storage.vertex_ref(orig_end_ref).child_vertex_id;
            sub_b_end = storage.append_vertex_ref_filled(vid, ori, sub_b);
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, sub_b_end.index);
        }

        let sub_a_curve = copy_curve(storage, sub_a, orig_first, split_param);
        let sub_a_poly = copy_poly(storage, sub_a);
        {
            let e = storage.edge_mut(sub_a);
            e.curve3d_rep_id = sub_a_curve;
            e.tolerance = orig_tol;
            e.start_vertex_ref_id = sub_a_start;
            e.end_vertex_ref_id = sub_a_end;
            e.polygon3d_rep_id = sub_a_poly;
        }
        if sub_a_start.is_valid_in(storage.nb_vertex_refs()) {
            let v = storage.vertex_ref(sub_a_start).child_vertex_id;
            storage.attach_edge_to_vertex(sub_a, v);
        }
        if sub_a_end.is_valid_in(storage.nb_vertex_refs()) {
            let v = storage.vertex_ref(sub_a_end).child_vertex_id;
            storage.attach_edge_to_vertex(sub_a, v);
        }

        let sub_b_curve = copy_curve(storage, sub_b, split_param, orig_last);
        let sub_b_poly = copy_poly(storage, sub_b);
        {
            let e = storage.edge_mut(sub_b);
            e.curve3d_rep_id = sub_b_curve;
            e.tolerance = orig_tol;
            e.start_vertex_ref_id = sub_b_start;
            e.end_vertex_ref_id = sub_b_end;
            e.polygon3d_rep_id = sub_b_poly;
        }
        if sub_b_start.is_valid_in(storage.nb_vertex_refs()) {
            let v = storage.vertex_ref(sub_b_start).child_vertex_id;
            storage.attach_edge_to_vertex(sub_b, v);
        }
        if sub_b_end.is_valid_in(storage.nb_vertex_refs()) {
            let v = storage.vertex_ref(sub_b_end).child_vertex_id;
            storage.attach_edge_to_vertex(sub_b, v);
        }

        let _ = storage.allocate_node_uid(sub_a.to_node_id());
        let _ = storage.allocate_node_uid(sub_b.to_node_id());

        let orig_coedges = storage.edge_relations(edge_id).coedge_ids.clone();
        let split_ratio = (split_param - orig_first) / (orig_last - orig_first);
        let mut new_a = Vec::with_capacity(orig_coedges.len());
        let mut new_b = Vec::with_capacity(orig_coedges.len());
        let mut idx_of: Vec<(CoEdgeId, usize)> = Vec::new();

        for (i, &old_id) in orig_coedges.iter().enumerate() {
            if !old_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
                new_a.push(CoEdgeId::default());
                new_b.push(CoEdgeId::default());
                continue;
            }
            let old = *storage.coedge(old_id);
            let copy_pc = |storage: &mut super::storage::Storage,
                           orig_rep: super::rep_id::CoEdgeCurve2DRepId,
                           parent: CoEdgeId,
                           first_part: bool| {
                if !orig_rep.is_valid_in(storage.nb_coedge_curves2d())
                    || storage.is_rep_removed(RepKind::CoEdgeCurve2D, orig_rep.index)
                {
                    return super::rep_id::CoEdgeCurve2DRepId::default();
                }
                let use_rec = storage.coedge_curve2d_rep(orig_rep);
                let curve = use_rec.curve.clone();
                let param_split =
                    use_rec.param_first + (use_rec.param_last - use_rec.param_first) * split_ratio;
                let (pf, pl) = if first_part {
                    (use_rec.param_first, param_split)
                } else {
                    (param_split, use_rec.param_last)
                };
                let rid = storage.append_coedge_curve2d_rep();
                let dest = storage.coedge_curve2d_rep_mut(rid);
                dest.parent_coedge_id = parent;
                dest.curve = curve;
                dest.param_first = pf;
                dest.param_last = pl;
                rid
            };
            let copy_p2d = |storage: &mut super::storage::Storage,
                            orig_rep: super::rep_id::CoEdgePolygon2DRepId,
                            parent: CoEdgeId| {
                if !orig_rep.is_valid_in(storage.nb_coedge_polygons2d())
                    || storage.is_rep_removed(RepKind::CoEdgePolygon2D, orig_rep.index)
                {
                    return super::rep_id::CoEdgePolygon2DRepId::default();
                }
                let polygon = storage.coedge_polygon2d_rep(orig_rep).polygon.clone();
                let rid = storage.append_coedge_polygon2d_rep();
                let dest = storage.coedge_polygon2d_rep_mut(rid);
                dest.parent_coedge_id = parent;
                dest.polygon = polygon;
                rid
            };
            let copy_on_tri = |storage: &mut super::storage::Storage,
                               orig_rep: super::rep_id::CoEdgePolygonOnTriRepId,
                               parent: CoEdgeId| {
                if !orig_rep.is_valid_in(storage.nb_coedge_polygons_on_tri())
                    || storage.is_rep_removed(RepKind::CoEdgePolygonOnTri, orig_rep.index)
                {
                    return super::rep_id::CoEdgePolygonOnTriRepId::default();
                }
                let polygon = storage.coedge_polygon_on_tri_rep(orig_rep).polygon.clone();
                let rid = storage.append_coedge_polygon_on_tri_rep();
                let dest = storage.coedge_polygon_on_tri_rep_mut(rid);
                dest.parent_coedge_id = parent;
                dest.polygon = polygon;
                rid
            };

            let mut def_a = CoEdgeDef::default();
            def_a.child_edge_id = sub_a;
            def_a.face_id = old.face_id;
            def_a.orientation = old.orientation;
            let new_a_id = storage.append_coedge(def_a);
            let pc_a = copy_pc(storage, old.curve2d_rep_id, new_a_id, true);
            storage.coedge_mut(new_a_id).curve2d_rep_id = pc_a;
            storage.coedge_mut(new_a_id).polygon2d_rep_id =
                copy_p2d(storage, old.polygon2d_rep_id, new_a_id);
            storage.coedge_mut(new_a_id).polygon_on_tri_rep_id =
                copy_on_tri(storage, old.polygon_on_tri_rep_id, new_a_id);
            let _ = storage.allocate_node_uid(new_a_id.to_node_id());

            let mut def_b = CoEdgeDef::default();
            def_b.child_edge_id = sub_b;
            def_b.face_id = old.face_id;
            def_b.orientation = old.orientation;
            let new_b_id = storage.append_coedge(def_b);
            let pc_b = copy_pc(storage, old.curve2d_rep_id, new_b_id, false);
            storage.coedge_mut(new_b_id).curve2d_rep_id = pc_b;
            storage.coedge_mut(new_b_id).polygon2d_rep_id =
                copy_p2d(storage, old.polygon2d_rep_id, new_b_id);
            storage.coedge_mut(new_b_id).polygon_on_tri_rep_id =
                copy_on_tri(storage, old.polygon_on_tri_rep_id, new_b_id);
            let _ = storage.allocate_node_uid(new_b_id.to_node_id());

            new_a.push(new_a_id);
            new_b.push(new_b_id);
            idx_of.push((old_id, i));
        }

        for &wire_id in &orig_wires {
            let snapshot = storage.wire_relations(wire_id).coedge_ids.clone();
            for old_ce in snapshot {
                if storage.is_node_removed(old_ce.to_node_id()) {
                    continue;
                }
                let Some((_, j)) = idx_of.iter().find(|(id, _)| *id == old_ce) else {
                    continue;
                };
                let _ = storage.replace_coedge_use_with_pair(
                    wire_id,
                    old_ce,
                    new_a[*j],
                    new_b[*j],
                );
            }
            let _ = storage.canonicalize_wire_coedge_order_status(wire_id);
        }

        for &old_id in &orig_coedges {
            if !old_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
                continue;
            }
            let old = *storage.coedge(old_id);
            if old.curve2d_rep_id.is_valid() {
                storage.mark_rep_removed(RepKind::CoEdgeCurve2D, old.curve2d_rep_id.index);
            }
            if old.polygon2d_rep_id.is_valid() {
                storage.mark_rep_removed(RepKind::CoEdgePolygon2D, old.polygon2d_rep_id.index);
            }
            if old.polygon_on_tri_rep_id.is_valid() {
                storage.mark_rep_removed(
                    RepKind::CoEdgePolygonOnTri,
                    old.polygon_on_tri_rep_id.index,
                );
            }
            let _ = storage.mark_node_removed(old_id.to_node_id());
        }

        if orig_start_ref.is_valid() {
            let _ = storage.mark_removed_ref(orig_start_ref.to_ref_id());
        }
        if orig_end_ref.is_valid() {
            let _ = storage.mark_removed_ref(orig_end_ref.to_ref_id());
        }
        if orig_curve_rep.is_valid() {
            storage.mark_rep_removed(RepKind::EdgeCurve3D, orig_curve_rep.index);
        }
        if orig_poly_rep.is_valid() {
            storage.mark_rep_removed(RepKind::EdgePolygon3D, orig_poly_rep.index);
        }
        let _ = storage.mark_node_removed(edge_id.to_node_id());

        for &wire_id in &orig_wires {
            BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
        }
        storage.rebind_vertex_edge(
            orig_start_child,
            VertexId::default(),
            edge_id,
            super::ref_id::VertexRefId::default(),
        );
        storage.rebind_vertex_edge(
            orig_end_child,
            VertexId::default(),
            edge_id,
            super::ref_id::VertexRefId::default(),
        );
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, sub_a.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, sub_b.to_node_id());
        let _ = super::editor::validate_relations(storage);
        (sub_a, sub_b)
    }
}
