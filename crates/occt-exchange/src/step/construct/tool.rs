//! `STEPConstruct_Tool` (`STEPConstruct_Tool.cxx`).
//!
//! Binds XSControl_WorkSession so STEPConstruct helpers can reach Model,
//! Graph, TransientProcess and FinderProcess.

use std::sync::{Arc, Mutex};

use crate::if_select::graph::GraphView;
use crate::if_select::model::InterfaceModel;
use crate::transfer::process::{FinderProcess, TransientProcess};
use crate::xs_control::XsWorkSession;

/// `STEPConstruct_Tool` session binding.
#[derive(Clone, Default)]
pub struct ConstructTool {
    ws: Option<Arc<Mutex<XsWorkSession>>>,
    tp: Option<Arc<TransientProcess>>,
    fp: Option<Arc<FinderProcess>>,
    loaded_file: String,
}

impl ConstructTool {
    pub fn new() -> Self {
        Self::default()
    }

    /// `STEPConstruct_Tool(WS)` (`cxx:27-30`).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>) -> Self {
        let mut t = Self::new();
        let _ = t.set_ws(ws);
        t
    }

    /// `SetWS` (`cxx:34-62`).
    ///
    /// Returns true when both TransientProcess and FinderProcess are present
    /// (same predicate as OCCT).
    pub fn set_ws(&mut self, ws: Arc<Mutex<XsWorkSession>>) -> bool {
        self.ws = None;
        self.tp = None;
        self.fp = None;
        self.loaded_file.clear();

        let Ok(guard) = ws.lock() else {
            return false;
        };
        self.loaded_file = guard.base().loaded_file().to_string();
        self.tp = guard.transfer_reader().transient_process();
        self.fp = Some(guard.transfer_writer().finder_process());
        drop(guard);
        self.ws = Some(ws);
        self.tp.is_some() && self.fp.is_some()
    }

    pub fn ws(&self) -> Option<Arc<Mutex<XsWorkSession>>> {
        self.ws.clone()
    }

    pub fn loaded_file(&self) -> &str {
        &self.loaded_file
    }

    pub fn set_loaded_file(&mut self, path: &str) {
        self.loaded_file = path.to_string();
    }

    pub fn transient_process(&self) -> Option<Arc<TransientProcess>> {
        self.tp.clone()
    }

    pub fn set_transient_process(&mut self, tp: Option<Arc<TransientProcess>>) {
        self.tp = tp;
    }

    pub fn finder_process(&self) -> Option<Arc<FinderProcess>> {
        self.fp.clone()
    }

    pub fn set_finder_process(&mut self, fp: Option<Arc<FinderProcess>>) {
        self.fp = fp;
    }

    /// Model from the attached work session, when present.
    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        let ws = self.ws.as_ref()?.lock().ok()?;
        ws.model()
    }

    /// Graph from the attached work session, when present.
    pub fn graph(&self) -> Option<GraphView> {
        let ws = self.ws.as_ref()?.lock().ok()?;
        ws.base().graph().cloned()
    }
}
