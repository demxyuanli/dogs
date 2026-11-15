//! `IFSelect_WorkSession` hub (`IFSelect_WorkSession.cxx` core).

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::graph::GraphView;
use crate::if_select::io::{ShareOut, WorkLibrary};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::Selection;
use crate::if_select::signature::Signature;

/// Named session item (Selection / Dispatch / etc.).
pub enum SessionItem {
    Selection(Arc<dyn Selection>),
    Signature(Arc<dyn Signature>),
    Other,
}

/// `IFSelect_WorkSession` — foundational hub (not full 4k-line surface).
pub struct WorkSession {
    share_out: ShareOut,
    library: Option<Arc<dyn WorkLibrary>>,
    protocol: Option<Arc<dyn Protocol>>,
    model: Option<Arc<dyn InterfaceModel>>,
    loaded_file: String,
    err_hand: bool,
    model_stat: bool,
    sign_type: Option<Arc<dyn Signature>>,
    names: HashMap<String, SessionItem>,
    graph: Option<GraphView>,
}

impl WorkSession {
    /// `IFSelect_WorkSession` ctor (`cxx:83-92`).
    pub fn new() -> Self {
        Self {
            share_out: ShareOut::new(),
            library: None,
            protocol: None,
            model: None,
            loaded_file: String::new(),
            err_hand: true,
            model_stat: false,
            sign_type: None,
            names: HashMap::new(),
            graph: None,
        }
    }

    pub fn set_error_handle(&mut self, to_handle: bool) {
        self.err_hand = to_handle;
    }

    pub fn error_handle(&self) -> bool {
        self.err_hand
    }

    pub fn share_out(&self) -> &ShareOut {
        &self.share_out
    }

    pub fn share_out_mut(&mut self) -> &mut ShareOut {
        &mut self.share_out
    }

    pub fn set_mode_stat(&mut self, mode: bool) {
        self.model_stat = mode;
    }

    pub fn get_mode_stat(&self) -> bool {
        self.model_stat
    }

    pub fn set_library(&mut self, lib: Arc<dyn WorkLibrary>) {
        self.library = Some(lib);
    }

    pub fn work_library(&self) -> Option<Arc<dyn WorkLibrary>> {
        self.library.clone()
    }

    pub fn set_protocol(&mut self, protocol: Arc<dyn Protocol>) {
        self.protocol = Some(protocol);
    }

    pub fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.protocol.clone()
    }

    pub fn set_sign_type(&mut self, sig: Option<Arc<dyn Signature>>) {
        match &sig {
            None => {
                self.names.remove("xst-sign-type");
            }
            Some(s) => {
                self.names
                    .insert("xst-sign-type".into(), SessionItem::Signature(s.clone()));
            }
        }
        self.sign_type = sig;
    }

    pub fn sign_type(&self) -> Option<Arc<dyn Signature>> {
        self.sign_type.clone()
    }

    pub fn has_model(&self) -> bool {
        self.model.is_some()
    }

    /// `SetModel` (`cxx:143-168`) — clears graph; recomputes if protocol set.
    pub fn set_model(&mut self, model: Arc<dyn InterfaceModel>, _clear_pointed: bool) {
        self.loaded_file.clear();
        self.model = Some(model.clone());
        self.graph = None;
        self.compute_graph();
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.clone()
    }

    pub fn set_loaded_file(&mut self, name: &str) {
        self.loaded_file = name.to_string();
    }

    pub fn loaded_file(&self) -> &str {
        &self.loaded_file
    }

    /// `ComputeGraph` — model-table GraphView when model present.
    pub fn compute_graph(&mut self) -> bool {
        let Some(model) = &self.model else {
            return false;
        };
        if self.protocol.is_none() {
            return false;
        }
        self.graph = Some(GraphView::new(model.clone()).with_mode_stat(self.model_stat));
        true
    }

    pub fn graph(&self) -> Option<&GraphView> {
        self.graph.as_ref()
    }

    /// `ReadFile` (`cxx:172-220`).
    pub fn read_file(&mut self, filename: &Path) -> ReturnStatus {
        let Some(lib) = &self.library else {
            return ReturnStatus::RetVoid;
        };
        let Some(proto) = &self.protocol else {
            return ReturnStatus::RetVoid;
        };
        let (stat, model) = lib.read_file(filename, proto.as_ref());
        let status = if stat == 0 {
            ReturnStatus::RetDone
        } else if stat < 0 {
            ReturnStatus::RetError
        } else {
            ReturnStatus::RetFail
        };
        if status != ReturnStatus::RetDone {
            return status;
        }
        let Some(model) = model else {
            return ReturnStatus::RetVoid;
        };
        self.set_model(model, true);
        self.set_loaded_file(&filename.to_string_lossy());
        status
    }

    pub fn nb_starting_entities(&self) -> i32 {
        self.model.as_ref().map(|m| m.nb_entities()).unwrap_or(0)
    }

    pub fn add_named_selection(&mut self, name: &str, sel: Arc<dyn Selection>) {
        self.names
            .insert(name.to_string(), SessionItem::Selection(sel));
    }

    pub fn named_selection(&self, name: &str) -> Option<Arc<dyn Selection>> {
        match self.names.get(name) {
            Some(SessionItem::Selection(s)) => Some(s.clone()),
            _ => None,
        }
    }

    /// Named Selection entries for SessionFile dump (`ItemIdents(Selection)` stand-in).
    pub fn named_selections(&self) -> Vec<(String, Arc<dyn Selection>)> {
        let mut out = Vec::new();
        for (name, item) in &self.names {
            if let SessionItem::Selection(s) = item {
                out.push((name.clone(), s.clone()));
            }
        }
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }
}

impl Default for WorkSession {
    fn default() -> Self {
        Self::new()
    }
}
