//! `STEPControl_Writer` (`STEPControl_Writer.cxx`).

use std::path::Path;
use std::sync::{Arc, Mutex};

use occt_core::message::ProgressRange;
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
        let actor = ActorWrite::shared();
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
        let actor = ActorWrite::shared();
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
        self.transfer_with_progress(shape, mode, &ProgressRange::default())
    }

    /// `Transfer(sh, mode, compgraph, theProgress)` (`STEPControl_Writer.cxx:100-160`).
    pub fn transfer_with_progress(
        &mut self,
        shape: &TopoShape,
        mode: StepModelType,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        // `STEPControl_Controller::TransferWriteShape` (`cxx:466-470`) hands the
        // model's `write.assembly` value to the write actor before every
        // transfer: `ActWrite->SetGroupMode(aModel->InternalParameters
        // .WriteAssembly)`. `DESTEP_Parameters` defaults it to the
        // `write.step.assembly` static, whose default is `Auto` (=2), so
        // `IsAssembly` (`STEPControl_ActorWrite.cxx:698-743`) turns a compound
        // with more than one child into a product/NAUO/CDSR structure instead
        // of a flat representation. Without this the actor keeps the
        // constructor's 0 (`cxx:279-284`) and every compound is written flat.
        self.actor
            .set_group_mode(self.actor.write_params().write_assembly);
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
        // `thesession->TransferWriteShape(sh, compgraph, theProgress)` (`cxx:159`).
        sess.transfer_write_shape_with_progress(shape, true, the_progress)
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
