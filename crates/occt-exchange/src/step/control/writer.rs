//! `STEPControl_Writer` (`STEPControl_Writer.cxx`).

use std::path::Path;
use std::sync::{Arc, Mutex};

use occt_topo::shape::TopoShape;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::model::InterfaceModel;
use crate::xs_control::XsWorkSession;

use super::actor_write::ActorWrite;
use super::controller::StepController;
use super::step_model_type::StepModelType;

/// `STEPControl_Writer`.
pub struct Writer {
    session: Arc<Mutex<XsWorkSession>>,
    /// Same instance registered on the STEP controller adaptor.
    actor: Arc<ActorWrite>,
}

impl Default for Writer {
    fn default() -> Self {
        Self::new()
    }
}

impl Writer {
    /// `STEPControl_Writer()` (`cxx:36-40`).
    pub fn new() -> Self {
        let _ = StepController::init();
        let actor = Arc::new(ActorWrite::new());
        let mut w = Self {
            session: Arc::new(Mutex::new(XsWorkSession::new())),
            actor,
        };
        w.set_ws(w.session.clone(), true);
        w
    }

    /// `STEPControl_Writer(WS, scratch)` (`cxx:44-50`).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>, scratch: bool) -> Self {
        let _ = StepController::init();
        let actor = Arc::new(ActorWrite::new());
        let mut w = Self {
            session: ws.clone(),
            actor,
        };
        w.set_ws(ws, scratch);
        w
    }

    /// `SetWS` (`cxx:54-60`).
    pub fn set_ws(&mut self, ws: Arc<Mutex<XsWorkSession>>, scratch: bool) {
        self.session = ws;
        let Ok(mut sess) = self.session.lock() else {
            return;
        };
        let _ = sess.select_norm("STEP");
        sess.init_transfer_reader(0);
        if scratch || sess.model().is_none() {
            let _ = sess.new_model();
        }
        // Ensure transfer writer uses STEP controller when recorded.
        if let Some(ctl) = crate::xs_control::controller::recorded("STEP") {
            sess.transfer_writer().set_controller(Some(ctl));
        }
    }

    pub fn ws(&self) -> Arc<Mutex<XsWorkSession>> {
        self.session.clone()
    }

    pub fn actor(&self) -> Arc<ActorWrite> {
        self.actor.clone()
    }

    /// `Model` (`cxx:70-78`).
    pub fn model(&mut self, newone: bool) -> Option<Arc<dyn InterfaceModel>> {
        let Ok(mut sess) = self.session.lock() else {
            return None;
        };
        if newone || sess.model().is_none() {
            return sess.new_model();
        }
        sess.model()
    }

    /// `SetTolerance` (`cxx:82-89`).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.actor.set_tolerance(tol);
    }

    /// `UnsetTolerance` (`cxx:93-96`).
    pub fn unset_tolerance(&mut self) {
        self.set_tolerance(-1.0);
    }

    /// `Transfer` (`cxx:100+`).
    pub fn transfer(&mut self, shape: &TopoShape, mode: StepModelType) -> ReturnStatus {
        self.actor.set_mode(mode);
        let Ok(mut sess) = self.session.lock() else {
            return ReturnStatus::RetError;
        };
        sess.transfer_writer()
            .set_transfer_mode(mode.to_mode_trans());
        if let Some(ctl) = sess.transfer_writer().controller() {
            if let Some(actor) = ctl.adaptor_write() {
                actor.set_mode_trans(mode.to_mode_trans());
            }
        }
        sess.transfer_write_shape(shape, true)
    }

    /// `Write` file path.
    pub fn write(&mut self, filename: &Path) -> ReturnStatus {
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
