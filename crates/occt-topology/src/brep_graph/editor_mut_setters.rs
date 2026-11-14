//! MutGuard overload setters (`BRepGraph_EditorView_Setters.cxx`).
//!
//! Source: Mut-taking Set* overloads (`:166-261`, `:322-355`, `:406-485`,
//! `:1010-1022`). Writes go through the guard (no `requireUnlocked`); dirty is
//! marked so Drop applies `markModified` / `markRefModified`.

use occt_core::gp::GpPnt;
use occt_core::toploc::TopLocLocation;

use super::mut_guard::{NodeMutGuard, RefMutGuard};
use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::ref_id::{ChildRefId, RefKind};
use super::rep_id::RepKind;
use super::{CoEdgeId, EdgeId, FaceId, VertexId};

impl NodeMutGuard<'_> {
    /// `VertexOps::SetPoint(Mut)` (`cxx:166-170`).
    pub fn set_point(&mut self, point: GpPnt) {
        if self.id().kind != NodeKind::Vertex {
            return;
        }
        let vertex_id = VertexId::from_node_id(self.id());
        self.graph_mut().storage.vertex_mut(vertex_id).point = point;
    }

    /// `VertexOps::SetTolerance(Mut)` (`cxx:445-449`).
    pub fn set_vertex_tolerance(&mut self, tolerance: f64) {
        if self.id().kind != NodeKind::Vertex {
            return;
        }
        let vertex_id = VertexId::from_node_id(self.id());
        self.graph_mut().storage.vertex_mut(vertex_id).tolerance = tolerance;
    }

    /// `EdgeOps::SetTolerance(Mut)` (`cxx:184-188`).
    pub fn set_edge_tolerance(&mut self, tolerance: f64) {
        if self.id().kind != NodeKind::Edge {
            return;
        }
        let edge_id = EdgeId::from_node_id(self.id());
        self.graph_mut().storage.edge_mut(edge_id).tolerance = tolerance;
    }

    /// `EdgeOps::SetParamRange(Mut)` (`cxx:322-335`).
    pub fn set_edge_param_range(&mut self, first: f64, last: f64) {
        if self.id().kind != NodeKind::Edge {
            return;
        }
        let edge_id = EdgeId::from_node_id(self.id());
        let storage = &mut self.graph_mut().storage;
        let rep_id = storage.edge(edge_id).curve3d_rep_id;
        if rep_id.is_valid_in(storage.nb_edge_curves3d()) {
            let use_rec = storage.edge_curve3d_rep_mut(rep_id);
            use_rec.param_first = first;
            use_rec.param_last = last;
        }
    }

    /// `FaceOps::SetTolerance(Mut)` (`cxx:237-241`).
    pub fn set_face_tolerance(&mut self, tolerance: f64) {
        if self.id().kind != NodeKind::Face {
            return;
        }
        let face_id = FaceId::from_node_id(self.id());
        self.graph_mut().storage.face_mut(face_id).tolerance = tolerance;
    }

    /// `CoEdgeOps::SetParamRange(Mut)` (`cxx:210-223`).
    pub fn set_coedge_param_range(&mut self, first: f64, last: f64) {
        if self.id().kind != NodeKind::CoEdge {
            return;
        }
        let coedge_id = CoEdgeId::from_node_id(self.id());
        let storage = &mut self.graph_mut().storage;
        let rep_id = storage.coedge(coedge_id).curve2d_rep_id;
        if rep_id.is_valid_in(storage.nb_coedge_curves2d()) {
            let use_rec = storage.coedge_curve2d_rep_mut(rep_id);
            use_rec.param_first = first;
            use_rec.param_last = last;
        }
    }

    /// `CoEdgeOps::SetOrientation(Mut)` (`cxx:350-355`).
    pub fn set_coedge_orientation(&mut self, orientation: ParityOrientation) {
        if self.id().kind != NodeKind::CoEdge {
            return;
        }
        let coedge_id = CoEdgeId::from_node_id(self.id());
        self.graph_mut().storage.coedge_mut(coedge_id).orientation = orientation;
    }

    /// `CoEdgeOps::ResetPCurveBinding(Mut)` (`cxx:377-390`).
    pub fn reset_coedge_pcurve_binding(&mut self) {
        if self.id().kind != NodeKind::CoEdge {
            return;
        }
        let coedge_id = CoEdgeId::from_node_id(self.id());
        let storage = &mut self.graph_mut().storage;
        let old_id = storage.coedge(coedge_id).curve2d_rep_id;
        storage.coedge_mut(coedge_id).curve2d_rep_id =
            super::rep_id::CoEdgeCurve2DRepId::invalid();
        if old_id.is_valid_in(storage.nb_coedge_curves2d())
            && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, old_id.index)
        {
            let use_rec = storage.coedge_curve2d_rep_mut(old_id);
            use_rec.param_first = 0.0;
            use_rec.param_last = 0.0;
        }
    }

    /// `OccurrenceOps::SetChildNodeId(Mut)` (`cxx:521-540` subset).
    pub fn set_occurrence_child_node_id(&mut self, child_node: super::node_id::NodeId) {
        if self.id().kind != NodeKind::Occurrence {
            return;
        }
        let occurrence_id = super::OccurrenceId::from_node_id(self.id());
        let storage = &mut self.graph_mut().storage;
        let old_child = storage.occurrence(occurrence_id).child_node_id;
        if old_child == child_node {
            return;
        }
        storage.occurrence_mut(occurrence_id).child_node_id = child_node;
        storage.rebind_occurrence_child(occurrence_id, old_child, child_node);
    }
}

impl RefMutGuard<'_> {
    /// `FaceOps::SetRefOrientation(Mut)` (`cxx:256-261`).
    pub fn set_ref_orientation(&mut self, orientation: ParityOrientation) {
        let ref_id = self.id();
        let storage = &mut self.graph_mut().storage;
        match ref_id.kind {
            RefKind::Face => {
                if ref_id.index < storage.nb_face_refs() {
                    storage.face_refs[ref_id.index as usize].orientation = orientation;
                }
            }
            RefKind::Wire => {
                if ref_id.index < storage.nb_wire_refs() {
                    storage.wire_refs[ref_id.index as usize].orientation = orientation;
                }
            }
            RefKind::Shell => {
                if ref_id.index < storage.nb_shell_refs() {
                    storage.shell_refs[ref_id.index as usize].orientation = orientation;
                }
            }
            RefKind::Vertex => {
                if ref_id.index < storage.nb_vertex_refs() {
                    storage.vertex_refs[ref_id.index as usize].orientation = orientation;
                }
            }
            RefKind::Solid => {
                if ref_id.index < storage.nb_solid_refs() {
                    storage.solid_refs[ref_id.index as usize].orientation = orientation;
                }
            }
            _ => {}
        }
    }

    /// `OccurrenceOps::SetRefLocalLocation(Mut)` / `GenOps::SetChildRefLocalLocation(Mut)`.
    pub fn set_ref_local_location(&mut self, location: TopLocLocation) {
        let ref_id = self.id();
        let storage = &mut self.graph_mut().storage;
        match ref_id.kind {
            RefKind::Occurrence => {
                if ref_id.index < storage.nb_occurrence_refs() {
                    storage.occurrence_refs[ref_id.index as usize].local_location = location;
                }
            }
            RefKind::Child => {
                if ref_id.index < storage.nb_child_refs() {
                    storage.child_refs[ref_id.index as usize].local_location = location;
                }
            }
            _ => {}
        }
    }

    /// `GenOps::SetChildRefChildNodeId(Mut)` (`cxx:1010-1022`).
    pub fn set_child_ref_child_node_id(&mut self, child_node: super::node_id::NodeId) {
        let ref_id = self.id();
        if ref_id.kind != RefKind::Child {
            return;
        }
        let child_ref = ChildRefId::new(ref_id.index);
        let storage = &mut self.graph_mut().storage;
        if !child_ref.is_valid_in(storage.nb_child_refs()) {
            return;
        }
        let old_child = storage.child_ref(child_ref).child_node_id;
        if old_child == child_node {
            return;
        }
        storage.child_refs[child_ref.index as usize].child_node_id = child_node;
        storage.rebind_child_ref(child_ref, old_child, child_node);
    }
}
