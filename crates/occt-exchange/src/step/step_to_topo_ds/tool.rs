//! `StepToTopoDS_Tool` edge/vertex maps used by `TranslatePolyLoop`
//! (`StepToTopoDS_Tool.cxx:115-171`).
//!
//! TRI `Bind` / `IsBound` / `Find` stay on `Resolver::shape_cache`. This type
//! holds the cartesian-point vertex map and the [`PointPair`] edge map that
//! PolyLoop alone uses among the current translators.

use std::collections::HashMap;

use occt_topo::shape::{Edge, TopoShape, Vertex};

use super::point_pair::PointPair;

/// `StepToTopoDS_Tool` vertex/edge binding maps (`hxx:118-120`).
#[derive(Debug, Default)]
pub struct Tool {
    /// `myVertexMap` — `CARTESIAN_POINT` entity id → `TopoDS_Vertex`.
    vertex_map: HashMap<usize, TopoShape>,
    /// `myEdgeMap` — unordered point-pair → bound edge (with face orientation).
    edge_map: HashMap<(usize, usize), TopoShape>,
    /// `myComputePC` (`cxx:175-184`).
    compute_pcurve: bool,
}

impl Tool {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ClearEdgeMap` (`cxx:115-118`).
    pub fn clear_edge_map(&mut self) {
        self.edge_map.clear();
    }

    /// `ClearVertexMap` (`cxx:143-146`).
    pub fn clear_vertex_map(&mut self) {
        self.vertex_map.clear();
    }

    /// `IsEdgeBound` (`cxx:122-125`).
    pub fn is_edge_bound(&self, pp: PointPair) -> bool {
        self.edge_map.contains_key(&pp.map_key())
    }

    /// `BindEdge` (`cxx:129-132`).
    pub fn bind_edge(&mut self, pp: PointPair, e: &Edge) {
        self.edge_map.insert(pp.map_key(), e.0.clone());
    }

    /// `FindEdge` (`cxx:136-139`).
    pub fn find_edge(&self, pp: PointPair) -> Option<Edge> {
        self.edge_map
            .get(&pp.map_key())
            .and_then(|s| Edge::wrap(s.clone()))
    }

    /// `IsVertexBound` (`cxx:150-153`).
    pub fn is_vertex_bound(&self, cartesian_point_id: usize) -> bool {
        self.vertex_map.contains_key(&cartesian_point_id)
    }

    /// `BindVertex` (`cxx:157-164`).
    pub fn bind_vertex(&mut self, cartesian_point_id: usize, v: &Vertex) {
        self.vertex_map.insert(cartesian_point_id, v.0.clone());
    }

    /// `FindVertex` (`cxx:168-171`).
    pub fn find_vertex(&self, cartesian_point_id: usize) -> Option<Vertex> {
        self.vertex_map
            .get(&cartesian_point_id)
            .and_then(|s| Vertex::wrap(s.clone()))
    }

    /// `ComputePCurve(B)` (`cxx:175-178`).
    pub fn set_compute_pcurve(&mut self, b: bool) {
        self.compute_pcurve = b;
    }

    /// `ComputePCurve()` (`cxx:182-185`).
    pub fn compute_pcurve(&self) -> bool {
        self.compute_pcurve
    }
}
