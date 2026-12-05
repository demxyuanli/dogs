//! `XSControl_Writer` (`XSControl_Writer.cxx`).

use std::path::Path;
use std::sync::{Arc, Mutex};

use occt_core::message::ProgressRange;
use occt_topo::shape::TopoShape;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::model::InterfaceModel;

use super::work_session::XsWorkSession;

/// `XSControl_Writer`.
pub struct Writer {
    session: Arc<Mutex<XsWorkSession>>,
}

impl Writer {
    /// `XSControl_Writer()` (`cxx:22-25`).
    pub fn new() -> Self {
        let mut w = Self {
            session: Arc::new(Mutex::new(XsWorkSession::new())),
        };
        w.set_ws(w.session.clone(), true);
        w
    }

    pub fn with_norm(norm: &str) -> Self {
        let mut w = Self::new();
        w.set_norm(norm);
        w
    }

    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>, scratch: bool) -> Self {
        let mut w = Self { session: ws.clone() };
        w.set_ws(ws, scratch);
        w
    }

    /// `SetNorm` (`cxx:37-46`).
    pub fn set_norm(&mut self, norm: &str) -> bool {
        let Ok(mut sess) = self.session.lock() else {
            return false;
        };
        let ok = sess.select_norm(norm);
        let _ = sess.model();
        ok
    }

    /// `SetWS` (`cxx:48-54`).
    pub fn set_ws(&mut self, ws: Arc<Mutex<XsWorkSession>>, scratch: bool) {
        self.session = ws;
        let Ok(mut sess) = self.session.lock() else {
            return;
        };
        sess.init_transfer_reader(0);
        if scratch || sess.model().is_none() {
            let _ = sess.new_model();
        }
    }

    pub fn ws(&self) -> Arc<Mutex<XsWorkSession>> {
        self.session.clone()
    }

    /// `Model` (`cxx:61-69`).
    pub fn model(&mut self, newone: bool) -> Option<Arc<dyn InterfaceModel>> {
        let Ok(mut sess) = self.session.lock() else {
            return None;
        };
        if newone || sess.model().is_none() {
            return sess.new_model();
        }
        sess.model()
    }

    /// `TransferShape` (`cxx:71-77`).
    pub fn transfer_shape(&mut self, sh: &TopoShape, mode: i32) -> ReturnStatus {
        self.transfer_shape_with_progress(sh, mode, &ProgressRange::default())
    }

    /// `TransferShape(sh, mode, theProgress)` (`cxx:71-77`).
    pub fn transfer_shape_with_progress(
        &mut self,
        sh: &TopoShape,
        mode: i32,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        let Ok(mut sess) = self.session.lock() else {
            return ReturnStatus::RetError;
        };
        sess.transfer_writer().set_transfer_mode(mode);
        // `thesession->TransferWriteShape(sh, true, theProgress)` (`cxx:76`).
        sess.transfer_write_shape_with_progress(sh, true, the_progress)
    }

    /// `WriteFile` (`cxx:79-82`).
    pub fn write_file(&mut self, filename: &Path) -> ReturnStatus {
        let Ok(mut sess) = self.session.lock() else {
            return ReturnStatus::RetError;
        };
        sess.send_all(&filename.to_string_lossy())
    }

    pub fn print_stats_transfer(&self, what: i32, mode: i32) {
        if let Ok(sess) = self.session.lock() {
            sess.transfer_writer().print_stats(what, mode);
        }
    }
}

impl Default for Writer {
    fn default() -> Self {
        Self::new()
    }
}
