//! `BRepGraph_Tool::Shell` (`BRepGraph_Tool.cxx:1291-1336`).

use occt_core::toploc::TopLocLocation;

use super::super::derived_state::shell_is_closed;
use super::super::graph::BRepGraph;
use super::super::ref_id::ShellRefId;
use super::super::ShellId;
use super::lookup::shell_of;
use super::ShellUsage;

/// `BRepGraph_Tool::Shell::Usage` (`cxx:1291-1304`).
pub fn usage(graph: &BRepGraph, shell_ref: ShellRefId) -> ShellUsage {
    let storage = graph.storage();
    if !shell_ref.is_valid_in(storage.nb_shell_refs())
        || storage.is_ref_removed(shell_ref.to_ref_id())
    {
        return ShellUsage::default();
    }
    let a_ref = storage.shell_ref(shell_ref);
    if !a_ref.child_shell_id.is_valid()
        || storage.is_node_removed(a_ref.child_shell_id.to_node_id())
    {
        return ShellUsage::default();
    }
    ShellUsage::new(
        a_ref.child_shell_id,
        TopLocLocation::identity(),
        a_ref.orientation.to_orientation(),
    )
}

/// `BRepGraph_Tool::Shell::IsClosed(ShellId)` (`cxx:1308-1311`) — via derived_state.
pub fn is_closed(graph: &BRepGraph, shell: ShellId) -> bool {
    shell_is_closed(graph, shell)
}

/// `BRepGraph_Tool::Shell::IsClosed(ShellRefId)` (`cxx:1315-1320`).
pub fn is_closed_ref(graph: &BRepGraph, shell_ref: ShellRefId) -> bool {
    let shell = shell_of(graph, shell_ref);
    shell.is_valid() && is_closed(graph, shell)
}

/// `BRepGraph_Tool::Shell::NbFaces(ShellId)` (`cxx:1324-1327`).
pub fn nb_faces(graph: &BRepGraph, shell: ShellId) -> u32 {
    graph.storage().shell_relations(shell).face_ref_ids.len() as u32
}

/// `BRepGraph_Tool::Shell::NbFaces(ShellRefId)` (`cxx:1331-1336`).
pub fn nb_faces_ref(graph: &BRepGraph, shell_ref: ShellRefId) -> u32 {
    let shell = shell_of(graph, shell_ref);
    if shell.is_valid() {
        nb_faces(graph, shell)
    } else {
        0
    }
}
