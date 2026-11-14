//! `BRepGraph_DeferredScope` — RAII deferred-invalidation guard.
//!
//! Source: `BRepGraph_DeferredScope.hxx`.

use super::graph::BRepGraph;

/// `BRepGraph_DeferredScope` (`hxx:49-95`).
///
/// Outermost guard owns Begin/End+CommitMutation; nested guards are no-ops.
pub struct DeferredScope<'a> {
    graph: &'a mut BRepGraph,
    owns_scope: bool,
}

impl<'a> DeferredScope<'a> {
    /// `DeferredScope(theGraph)` (`hxx:52-61`).
    pub fn new(graph: &'a mut BRepGraph) -> Self {
        let owns_scope = !graph.storage().deferred_mode();
        if owns_scope {
            graph.editor_gen().begin_deferred_invalidation();
        }
        Self { graph, owns_scope }
    }

    /// Access the guarded graph (C++ keeps using `theGraph` under the scope).
    pub fn graph_mut(&mut self) -> &mut BRepGraph {
        self.graph
    }
}

impl Drop for DeferredScope<'_> {
    /// `~DeferredScope` (`hxx:64-72`).
    fn drop(&mut self) {
        if !self.owns_scope {
            return;
        }
        {
            let mut gen = self.graph.editor_gen();
            gen.end_deferred_invalidation();
            gen.commit_mutation();
        }
    }
}
