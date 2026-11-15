//! `TransferBRep_Reader` (`TransferBRep_Reader.cxx`) — lite session reader.

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::transfer::process::TransientProcess;

use super::shapes::{shape_result, shapes_from_process};

/// Minimal TransferBRep reader holding a transient process.
pub struct TransferBRepReader {
    pub process: Arc<TransientProcess>,
    pub done: bool,
}

impl TransferBRepReader {
    pub fn new() -> Self {
        Self {
            process: TransientProcess::new(1000),
            done: false,
        }
    }

    pub fn clear(&mut self) {
        self.process = TransientProcess::new(1000);
        self.done = false;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn transient_process(&self) -> &TransientProcess {
        self.process.as_ref()
    }

    /// `OneShape` — first transferred root (`cxx` OneShape path).
    pub fn one_shape(&self) -> Option<TopoShape> {
        let shapes = shapes_from_process(self.process.as_ref(), true);
        shapes.into_iter().next()
    }

    pub fn shape_result(&self, ent: EntityId) -> Option<TopoShape> {
        shape_result(self.process.as_ref(), ent)
    }

    pub fn nb_shapes(&self) -> usize {
        shapes_from_process(self.process.as_ref(), true).len()
    }

    pub fn mark_done(&mut self) {
        self.done = true;
    }
}

impl Default for TransferBRepReader {
    fn default() -> Self {
        Self::new()
    }
}
