//! `XSControl_ConnectedShapes` (`XSControl_ConnectedShapes.cxx`).

use std::collections::HashSet;
use std::sync::Arc;

use occt_topo::shape::TopoShape;
use occt_topo::ShapeType;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::{SelectExploreState, Selection, SelectionIterator};
use crate::transfer::process::TransientProcess;
use crate::transfer::shape_result::{shape_result, shape_result_from_binder};

use super::transfer_reader::TransferReader;

/// `XSControl_ConnectedShapes`.
pub struct ConnectedShapes {
    explore: SelectExploreState,
    reader: Option<Arc<TransferReader>>,
}

impl ConnectedShapes {
    /// `XSControl_ConnectedShapes()` (`cxx:30-33`) — SelectExplore(1).
    pub fn new() -> Self {
        Self {
            explore: SelectExploreState::new(1),
            reader: None,
        }
    }

    /// `XSControl_ConnectedShapes(TR)` (`cxx:35-40`).
    pub fn with_reader(tr: Arc<TransferReader>) -> Self {
        let mut s = Self::new();
        s.reader = Some(tr);
        s
    }

    pub fn set_reader(&mut self, tr: Option<Arc<TransferReader>>) {
        self.reader = tr;
    }

    /// `Explore` (`cxx:47-70`).
    fn explore_ent(
        &self,
        _level: i32,
        ent: EntityId,
        _g: &GraphView,
        explored: &mut EntityIterator,
    ) -> bool {
        let Some(tr) = &self.reader else {
            return false;
        };
        let Some(tp) = tr.transient_process() else {
            return false;
        };
        let Some(shape) = shape_result(tp.as_ref(), ent) else {
            return false;
        };
        let li = adjacent_entities(&shape, tp.as_ref(), ShapeType::Face);
        for e in li {
            explored.add_item(e);
        }
        true
    }

    /// `AdjacentEntities` (`cxx:78-118`).
    pub fn adjacent_entities(
        ashape: &TopoShape,
        tp: &TransientProcess,
        ty: ShapeType,
    ) -> Vec<EntityId> {
        adjacent_entities(ashape, tp, ty)
    }
}

impl Default for ConnectedShapes {
    fn default() -> Self {
        Self::new()
    }
}

fn collect_vertices(shape: &TopoShape, out: &mut HashSet<u64>) {
    if shape.shape_type() == ShapeType::Vertex {
        out.insert(shape.shape_id());
        return;
    }
    let children = shape
        .tshape
        .read()
        .map(|t| t.children.clone())
        .unwrap_or_default();
    for c in children {
        collect_vertices(&c, out);
    }
}

fn adjacent_entities(ashape: &TopoShape, tp: &TransientProcess, ty: ShapeType) -> Vec<EntityId> {
    let mut li = Vec::new();
    let mut vtx = HashSet::new();
    collect_vertices(ashape, &mut vtx);

    let nb = tp.nb_mapped();
    for i in 1..=nb {
        let Some(bnd) = tp.map_item(i) else {
            continue;
        };
        let Some(sh) = shape_result_from_binder(Some(bnd.as_ref())) else {
            continue;
        };
        if sh.shape_type() != ty {
            continue;
        }
        let mut vsh = HashSet::new();
        collect_vertices(&sh, &mut vsh);
        if vsh.iter().any(|v| vtx.contains(v)) {
            li.push(tp.mapped(i));
        }
    }
    li
}

impl Selection for ConnectedShapes {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.explore
            .root_result_with(g, |level, ent, g, exp| self.explore_ent(level, ent, g, exp))
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.explore.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.explore
            .label_with("Connected Entities through produced Shapes")
    }
}
