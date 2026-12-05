//! `XSControl_Controller` (`XSControl_Controller.cxx`).

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use occt_core::message::ProgressRange;
use occt_topo::shape::TopoShape;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::graph::EntityId;
use crate::if_select::io::WorkLibrary;
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::{
    SelectModelEntities, SelectModelRoots, SelectPointed, Selection,
};
use crate::if_select::signature::{SignType, Signature};
use crate::transfer::actor::{ActorOfFinderProcess, ActorOfTransientProcess};
use crate::transfer::binder::{Binder, SimpleBinderOfTransient};
use crate::transfer::finder::{Finder, ShapeMapper, TransientMapper};
use crate::transfer::process::FinderProcess;

use super::connected_shapes::ConnectedShapes;
use super::select_for_transfer::SelectForTransfer;
use super::sign_transfer_status::SignTransferStatus;
use super::work_session::XsWorkSession;

type ControllerMap = HashMap<String, Arc<dyn Controller>>;

fn dictionary() -> &'static Mutex<ControllerMap> {
    static DICT: OnceLock<Mutex<ControllerMap>> = OnceLock::new();
    DICT.get_or_init(|| Mutex::new(HashMap::new()))
}

/// Session item stored for Customise.
pub enum SessionNamedItem {
    Selection(Arc<dyn Selection>),
    Signature(Arc<dyn Signature>),
    Other(Arc<dyn std::any::Any + Send + Sync>),
}

/// `XSControl_Controller` — norm adaptor (library + protocol + transfer actors).
pub trait Controller: Send + Sync {
    fn short_name(&self) -> &str;
    fn long_name(&self) -> &str;
    fn name(&self, rsc: bool) -> &str {
        if rsc {
            self.short_name()
        } else {
            self.long_name()
        }
    }

    fn protocol(&self) -> Option<Arc<dyn Protocol>>;
    fn work_library(&self) -> Option<Arc<dyn WorkLibrary>>;
    fn new_model(&self) -> Option<Arc<dyn InterfaceModel>>;

    fn actor_read(
        &self,
        _model: &dyn InterfaceModel,
    ) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.adaptor_read()
    }

    fn actor_write(&self) -> Option<Arc<dyn ActorOfFinderProcess>> {
        self.adaptor_write()
    }

    fn adaptor_read(&self) -> Option<Arc<dyn ActorOfTransientProcess>>;
    fn adaptor_write(&self) -> Option<Arc<dyn ActorOfFinderProcess>>;

    fn set_mode_write(&self, modemin: i32, modemax: i32);
    fn set_mode_write_help(&self, modetrans: i32, help: &str);
    fn mode_write_bounds(&self) -> Option<(i32, i32)>;
    fn is_mode_write(&self, modetrans: i32) -> bool;
    fn mode_write_help(&self, modetrans: i32) -> String;

    fn recognize_write_transient(&self, obj: EntityId, modetrans: i32) -> bool {
        let Some(actor) = self.adaptor_write() else {
            return false;
        };
        actor.set_mode_trans(modetrans);
        actor.recognize(TransientMapper::new(obj).as_ref())
    }

    fn transfer_write_transient(
        &self,
        obj: EntityId,
        fp: &FinderProcess,
        model: Arc<dyn InterfaceModel>,
        modetrans: i32,
    ) -> ReturnStatus {
        self.transfer_write_transient_with_progress(
            obj,
            fp,
            model,
            modetrans,
            &ProgressRange::default(),
        )
    }

    /// `TransferWriteTransient(obj, FP, model, modetrans, theProgress)`
    /// (`XSControl_Controller.cxx:302-319`).
    fn transfer_write_transient_with_progress(
        &self,
        obj: EntityId,
        fp: &FinderProcess,
        model: Arc<dyn InterfaceModel>,
        modetrans: i32,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        let Some(actor) = self.adaptor_write() else {
            return ReturnStatus::RetError;
        };
        transfer_finder(actor, TransientMapper::new(obj), fp, model, modetrans, the_progress)
    }

    fn recognize_write_shape(&self, shape: &TopoShape, modetrans: i32) -> bool {
        let Some(actor) = self.adaptor_write() else {
            return false;
        };
        actor.set_mode_trans(modetrans);
        actor.recognize(ShapeMapper::new(shape.clone()).as_ref())
    }

    fn transfer_write_shape(
        &self,
        shape: &TopoShape,
        fp: &FinderProcess,
        model: Arc<dyn InterfaceModel>,
        modetrans: i32,
    ) -> ReturnStatus {
        self.transfer_write_shape_with_progress(
            shape,
            fp,
            model,
            modetrans,
            &ProgressRange::default(),
        )
    }

    /// `TransferWriteShape(shape, FP, model, modetrans, theProgress)`
    /// (`XSControl_Controller.cxx:335-354`).
    fn transfer_write_shape_with_progress(
        &self,
        shape: &TopoShape,
        fp: &FinderProcess,
        model: Arc<dyn InterfaceModel>,
        modetrans: i32,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        let Some(actor) = self.adaptor_write() else {
            return ReturnStatus::RetError;
        };
        transfer_write_shape_via_actor(actor, shape, fp, model, modetrans, the_progress)
    }

    fn add_session_item(&self, name: &str, item: SessionNamedItem, to_apply: bool);
    fn session_item(&self, name: &str) -> Option<SessionNamedItem>;

    /// `Customise` (`cxx:392-501`).
    fn customise(&self, ws: &mut XsWorkSession) {
        customise_defaults(ws);
    }

    fn auto_record(self: Arc<Self>)
    where
        Self: Sized + 'static,
    {
        let long = self.long_name().to_string();
        let short = self.short_name().to_string();
        record(&long, self.clone());
        record(&short, self);
    }
}

fn transfer_finder(
    actor: Arc<dyn ActorOfFinderProcess>,
    mapper: Arc<dyn Finder>,
    fp: &FinderProcess,
    model: Arc<dyn InterfaceModel>,
    modetrans: i32,
    the_progress: &ProgressRange,
) -> ReturnStatus {
    // `Transfer_FinderProcess::SetModel` so ActorWrite can AddWithRefs.
    fp.set_model(Some(model));
    actor.set_mode_trans(modetrans);
    fp.set_actor(Some(actor));
    // 	heFP->Transfer(theMapper, theProgress) (XSControl_Controller.cxx:279).
    let _ = fp.transfer_with_progress(mapper.clone(), the_progress);

    let mut stat = ReturnStatus::RetFail;
    let mut binder = fp.find(mapper.as_ref());
    while let Some(b) = binder {
        if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
            if simple.has_result() {
                stat = ReturnStatus::RetDone;
            }
        }
        binder = b.next_result();
    }
    stat
}

/// `XSControl_Controller::TransferWriteShape(shape, FP, model, modetrans,
/// theProgress)` (`cxx:335-354`) for a shape mapper. The default trait method
/// and `STEPControl_Controller`'s override
/// (`STEPControl_Controller.cxx:452-487`) both end here, the latter after its
/// non-manifold location removal.
pub(crate) fn transfer_write_shape_via_actor(
    actor: Arc<dyn ActorOfFinderProcess>,
    shape: &TopoShape,
    fp: &FinderProcess,
    model: Arc<dyn InterfaceModel>,
    modetrans: i32,
    the_progress: &ProgressRange,
) -> ReturnStatus {
    transfer_finder(
        actor,
        ShapeMapper::new(shape.clone()),
        fp,
        model,
        modetrans,
        the_progress,
    )
}

/// `Record` (`cxx:107-123`).
pub fn record(name: &str, ctl: Arc<dyn Controller>) {
    let mut dict = dictionary().lock().unwrap_or_else(|e| e.into_inner());
    dict.insert(name.to_string(), ctl);
}

/// `Recorded` (`cxx:127-132`).
pub fn recorded(name: &str) -> Option<Arc<dyn Controller>> {
    dictionary()
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .get(name)
        .cloned()
}

/// Shared mutable state for a concrete controller base.
pub struct ControllerBase {
    pub short_name: String,
    pub long_name: String,
    pub library: Option<Arc<dyn WorkLibrary>>,
    pub protocol: Option<Arc<dyn Protocol>>,
    pub adaptor_read: Option<Arc<dyn ActorOfTransientProcess>>,
    pub adaptor_write: Option<Arc<dyn ActorOfFinderProcess>>,
    pub session_items: Mutex<HashMap<String, SessionNamedItem>>,
    pub applied: Mutex<Vec<String>>,
    pub mode_write_help: Mutex<HashMap<i32, String>>,
    pub mode_write_min: Mutex<Option<i32>>,
    pub mode_write_max: Mutex<Option<i32>>,
    pub params: Mutex<Vec<(String, i32)>>,
}

impl ControllerBase {
    pub fn new(long_name: &str, short_name: &str) -> Self {
        Self {
            short_name: short_name.to_string(),
            long_name: long_name.to_string(),
            library: None,
            protocol: None,
            adaptor_read: None,
            adaptor_write: None,
            session_items: Mutex::new(HashMap::new()),
            applied: Mutex::new(Vec::new()),
            mode_write_help: Mutex::new(HashMap::new()),
            mode_write_min: Mutex::new(None),
            mode_write_max: Mutex::new(None),
            params: Mutex::new(Vec::new()),
        }
    }

    pub fn set_names(&mut self, long_name: &str, short_name: &str) {
        if !long_name.is_empty() {
            self.long_name = long_name.to_string();
        }
        if !short_name.is_empty() {
            self.short_name = short_name.to_string();
        }
    }

    pub fn trace_static(&self, name: &str, use_code: i32) {
        if let Ok(mut p) = self.params.lock() {
            p.push((name.to_string(), use_code));
        }
    }

    pub fn set_mode_write(&self, modemin: i32, modemax: i32) {
        if modemin > modemax {
            if let Ok(mut a) = self.mode_write_min.lock() {
                *a = None;
            }
            if let Ok(mut b) = self.mode_write_max.lock() {
                *b = None;
            }
            if let Ok(mut h) = self.mode_write_help.lock() {
                h.clear();
            }
            return;
        }
        if let Ok(mut a) = self.mode_write_min.lock() {
            *a = Some(modemin);
        }
        if let Ok(mut b) = self.mode_write_max.lock() {
            *b = Some(modemax);
        }
    }

    pub fn set_mode_write_help(&self, modetrans: i32, help: &str) {
        let (Some(lo), Some(hi)) = (
            self.mode_write_min.lock().ok().and_then(|v| *v),
            self.mode_write_max.lock().ok().and_then(|v| *v),
        ) else {
            return;
        };
        if modetrans < lo || modetrans > hi {
            return;
        }
        if let Ok(mut h) = self.mode_write_help.lock() {
            h.insert(modetrans, help.to_string());
        }
    }

    pub fn mode_write_bounds(&self) -> Option<(i32, i32)> {
        let lo = *self.mode_write_min.lock().ok()?;
        let hi = *self.mode_write_max.lock().ok()?;
        Some((lo?, hi?))
    }

    pub fn is_mode_write(&self, modetrans: i32) -> bool {
        match self.mode_write_bounds() {
            None => true,
            Some((lo, hi)) => modetrans >= lo && modetrans <= hi,
        }
    }

    pub fn mode_write_help(&self, modetrans: i32) -> String {
        if !self.is_mode_write(modetrans) {
            return String::new();
        }
        self.mode_write_help
            .lock()
            .ok()
            .and_then(|h| h.get(&modetrans).cloned())
            .unwrap_or_default()
    }

    pub fn add_session_item(&self, name: &str, item: SessionNamedItem, to_apply: bool) {
        if name.is_empty() {
            return;
        }
        if let Ok(mut m) = self.session_items.lock() {
            m.insert(name.to_string(), item);
        }
        if to_apply {
            if let Ok(mut a) = self.applied.lock() {
                a.push(name.to_string());
            }
        }
    }

    pub fn session_item(&self, name: &str) -> Option<SessionNamedItem> {
        // Cannot clone enum with Arc easily without Clone — re-fetch selection/signature.
        let m = self.session_items.lock().ok()?;
        match m.get(name)? {
            SessionNamedItem::Selection(s) => Some(SessionNamedItem::Selection(s.clone())),
            SessionNamedItem::Signature(s) => Some(SessionNamedItem::Signature(s.clone())),
            SessionNamedItem::Other(o) => Some(SessionNamedItem::Other(o.clone())),
        }
    }
}

fn customise_defaults(ws: &mut XsWorkSession) {
    if ws.named_selection("xst-model-all").is_some() {
        return;
    }

    let sle: Arc<dyn Selection> = Arc::new(SelectModelEntities);
    ws.add_named_selection("xst-model-all", sle.clone());

    let slr: Arc<dyn Selection> = Arc::new(SelectModelRoots);
    ws.add_named_selection("xst-model-roots", slr.clone());

    let norm = ws.selected_norm(false);
    if !norm.eq_ignore_ascii_case("STEP") {
        let mut st1 = SelectForTransfer::new();
        st1.set_reader(Some(ws.transfer_reader()));
        st1.extract.deduct.set_input(Some(slr));
        ws.add_named_selection("xst-transferrable-roots", Arc::new(st1));
    }

    let mut st2 = SelectForTransfer::new();
    st2.set_reader(Some(ws.transfer_reader()));
    st2.extract.deduct.set_input(Some(sle));
    ws.add_named_selection("xst-transferrable-all", Arc::new(st2));

    let mut strs = SignTransferStatus::new();
    strs.set_reader(Some(ws.transfer_reader()));
    let strs: Arc<dyn Signature> = Arc::new(strs);
    ws.add_named_signature("xst-transfer-status", strs);

    let mut scs = ConnectedShapes::new();
    scs.set_reader(Some(ws.transfer_reader()));
    ws.add_named_selection("xst-connected-faces", Arc::new(scs));

    let stp: Arc<dyn Signature> = Arc::new(SignType::new(false));
    ws.add_named_signature("xst-long-type", stp.clone());
    let stc: Arc<dyn Signature> = Arc::new(SignType::new(true));
    ws.add_named_signature("xst-type", stc);
    ws.set_sign_type(Some(stp));

    ws.add_named_selection("xst-pointed", Arc::new(SelectPointed::new()));
}
