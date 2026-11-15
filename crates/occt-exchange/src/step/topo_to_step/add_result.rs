//! `TopoDSToStep::AddResult` (`TopoDSToStep.cxx:145-178`).

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::step::control::actor_write::helpers::{shape_mapper, transient_result, StepGeomItem};
use crate::transfer::process::FinderProcess;

use super::tool::Tool;

/// `TopoDSToStep::AddResult(FP, Shape, ent)` (`cxx:145-163`).
pub fn add_result(fp: &FinderProcess, shape: &TopoShape, ent: Arc<StepGeomItem>) {
    let result = transient_result(ent);
    let mapper = shape_mapper(shape.clone());
    if let Some(binder) = fp.find(mapper.as_ref()) {
        binder.add_next_result(result);
    } else {
        fp.bind(mapper, result);
    }
}

/// `TopoDSToStep::AddResult(FP, Tool)` (`cxx:167-178`).
pub fn add_tool_map(fp: &FinderProcess, tool: &Tool) {
    for (shape, item) in tool.map_entries() {
        add_result(fp, shape, item.clone());
    }
}
