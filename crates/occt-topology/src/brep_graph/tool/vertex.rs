//! `BRepGraph_Tool::Vertex` (`BRepGraph_Tool.cxx:194-257`, `:459-463`).

use occt_core::gp::GpPnt;
use occt_core::toploc::TopLocLocation;

use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::ref_id::VertexRefId;
use super::super::VertexId;
use super::VertexUsage;

/// `BRepGraph_Tool::Vertex::Usage` (`cxx:194-207`).
pub fn usage(graph: &BRepGraph, vertex_ref: VertexRefId) -> VertexUsage {
    let storage = graph.storage();
    if !vertex_ref.is_valid_in(storage.nb_vertex_refs())
        || storage.is_ref_removed(vertex_ref.to_ref_id())
    {
        return VertexUsage::default();
    }
    let a_ref = storage.vertex_ref(vertex_ref);
    if !a_ref.child_vertex_id.is_valid()
        || storage.is_node_removed(a_ref.child_vertex_id.to_node_id())
    {
        return VertexUsage::default();
    }
    VertexUsage::new(
        a_ref.child_vertex_id,
        TopLocLocation::identity(),
        a_ref.orientation.to_orientation(),
    )
}

/// `BRepGraph_Tool::Vertex::Pnt(Instance)` (`cxx:211-220`).
pub fn pnt_usage(graph: &BRepGraph, the_ref: &VertexUsage) -> GpPnt {
    let pnt = graph.storage().vertex(the_ref.def_id).point;
    if the_ref.location.is_identity() {
        pnt
    } else {
        pnt.transformed(&the_ref.location.transformation())
    }
}

/// `BRepGraph_Tool::Vertex::Pnt(VertexId)` (`cxx:224-227`).
pub fn pnt(graph: &BRepGraph, vertex: VertexId) -> GpPnt {
    graph.storage().vertex(vertex).point
}

/// `BRepGraph_Tool::Vertex::Pnt(VertexRefId)` (`cxx:231-236`).
pub fn pnt_ref(graph: &BRepGraph, vertex_ref: VertexRefId) -> GpPnt {
    let a_usage = usage(graph, vertex_ref);
    if a_usage.is_valid() {
        pnt_usage(graph, &a_usage)
    } else {
        GpPnt::default()
    }
}

/// `BRepGraph_Tool::Vertex::Tolerance(VertexId)` (`cxx:240-244`).
pub fn tolerance(graph: &BRepGraph, vertex: VertexId) -> f64 {
    graph.storage().vertex(vertex).tolerance
}

/// `BRepGraph_Tool::Vertex::Tolerance(VertexRefId)` (`cxx:248-257`).
pub fn tolerance_ref(graph: &BRepGraph, vertex_ref: VertexRefId) -> f64 {
    let storage = graph.storage();
    if !vertex_ref.is_valid_in(storage.nb_vertex_refs())
        || storage.is_ref_removed(vertex_ref.to_ref_id())
    {
        return 0.0;
    }
    let vertex = storage.vertex_ref(vertex_ref).child_vertex_id;
    if vertex.is_valid_in(storage.nb(NodeKind::Vertex))
        && !storage.is_node_removed(vertex.to_node_id())
    {
        tolerance(graph, vertex)
    } else {
        0.0
    }
}

/// `BRepGraph_Tool::Vertex::NbEdges` (`cxx:459-463`).
pub fn nb_edges(graph: &BRepGraph, vertex: VertexId) -> u32 {
    graph.storage().vertex_relations(vertex).edge_ids.len() as u32
}
