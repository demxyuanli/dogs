//! `IGESControl_Controller` (`IGESControl_Controller.cxx`).

use std::sync::Arc;

use crate::if_select::interface::{Static, StaticKind};
use crate::if_select::io::WorkLibrary;
use crate::if_select::interface::SharedModelTable;
use crate::if_select::model::{InterfaceModel, NamedProtocol, Protocol};
use crate::if_select::selection::{SelectModelEntities, SelectModelRoots};
use crate::iges_select::work_library::IgesSelectWorkLibrary;
use crate::transfer::actor::{ActorOfFinderProcess, ActorOfTransientProcess};
use crate::xs_control::{
    record_controller, Controller, ControllerBase, SelectForTransfer, SessionNamedItem,
    XsWorkSession,
};

use super::actor_write::ActorWrite;

/// `IGESControl_Controller` — FNES/IGES norm adaptor (`cxx:69-152`).
pub struct IgesController {
    base: ControllerBase,
    mode_fnes: bool,
}

impl IgesController {
    /// `IGESControl_Controller(mod)` (`cxx:69-152`).
    pub fn new(mod_fnes: bool) -> Self {
        let (long, short) = if mod_fnes {
            ("FNES", "fnes")
        } else {
            ("IGES", "iges")
        };
        let mut base = ControllerBase::new(long, short);
        Static::init_standards();
        let _ = Static::init("write.iges.header.product", StaticKind::Text, "");
        let _ = Static::init("write.iges.header.receiver", StaticKind::Text, "");
        let _ = Static::init("write.iges.header.author", StaticKind::Text, "");
        let _ = Static::init("write.iges.header.company", StaticKind::Text, "");
        let _ = Static::init("write.iges.unit", StaticKind::Integer, "2");
        let _ = Static::init("write.iges.brep.mode", StaticKind::Integer, "0");
        let _ = Static::init("read.iges.bspline.approxd1.mode", StaticKind::Integer, "0");
        let _ = Static::init("read.iges.bspline.continuity", StaticKind::Integer, "1");

        base.trace_static("read.iges.bspline.approxd1.mode", 5);
        base.trace_static("read.iges.bspline.continuity", 5);
        base.trace_static("write.iges.header.receiver", 2);
        base.trace_static("write.iges.header.author", 2);
        base.trace_static("write.iges.header.company", 2);
        base.trace_static("write.iges.unit", 6);
        base.trace_static("write.iges.brep.mode", 6);

        base.library = Some(Arc::new(IgesSelectWorkLibrary::new(mod_fnes)) as Arc<dyn WorkLibrary>);
        base.protocol = Some(Arc::new(NamedProtocol::new("iges")) as Arc<dyn Protocol>);
        base.adaptor_write = Some(ActorWrite::new().as_arc());
        base.adaptor_read = None;

        base.set_mode_write(0, 1);
        base.set_mode_write_help(0, "Faces");
        base.set_mode_write_help(1, "BRep");

        base.add_session_item(
            "iges-remove-pcurves",
            SessionNamedItem::Other(Arc::new("RemoveCurves(pcurves)")),
            false,
        );
        base.add_session_item(
            "iges-remove-curves-3d",
            SessionNamedItem::Other(Arc::new("RemoveCurves(3d)")),
            false,
        );
        base.add_session_item(
            "iges-auto-correct",
            SessionNamedItem::Other(Arc::new("AutoCorrect")),
            true,
        );
        base.add_session_item(
            "iges-compute-status",
            SessionNamedItem::Other(Arc::new("ComputeStatus")),
            true,
        );
        base.add_session_item(
            "iges-float-digits-12",
            SessionNamedItem::Other(Arc::new("FloatFormat(12)")),
            true,
        );
        base.add_session_item(
            "iges-update-file-name",
            SessionNamedItem::Other(Arc::new("UpdateFileName")),
            true,
        );

        Self {
            base,
            mode_fnes: mod_fnes,
        }
    }

    pub fn is_fnes(&self) -> bool {
        self.mode_fnes
    }

    /// `Customise` selection wiring residual (`cxx:154-305`).
    pub fn customise_session(&self, _ws: &mut XsWorkSession) {
        let _ = (
            SelectModelEntities,
            SelectModelRoots,
            SelectForTransfer::default(),
        );
    }
}

impl Controller for IgesController {
    fn short_name(&self) -> &str {
        &self.base.short_name
    }

    fn long_name(&self) -> &str {
        &self.base.long_name
    }

    fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.base.protocol.clone()
    }

    fn work_library(&self) -> Option<Arc<dyn WorkLibrary>> {
        self.base.library.clone()
    }

    fn new_model(&self) -> Option<Arc<dyn InterfaceModel>> {
        let _ = Static::cval("write.iges.header.receiver");
        let _ = Static::ival("write.iges.unit");
        // Growable table for ActorWrite AddWithRefs (was EmptyModel / E9).
        Some(SharedModelTable::new().as_arc())
    }

    fn adaptor_read(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.base.adaptor_read.clone()
    }

    fn adaptor_write(&self) -> Option<Arc<dyn ActorOfFinderProcess>> {
        self.base.adaptor_write.clone()
    }

    fn set_mode_write(&self, modemin: i32, modemax: i32) {
        self.base.set_mode_write(modemin, modemax);
    }

    fn set_mode_write_help(&self, modetrans: i32, help: &str) {
        self.base.set_mode_write_help(modetrans, help);
    }

    fn mode_write_bounds(&self) -> Option<(i32, i32)> {
        self.base.mode_write_bounds()
    }

    fn is_mode_write(&self, modetrans: i32) -> bool {
        self.base.is_mode_write(modetrans)
    }

    fn mode_write_help(&self, modetrans: i32) -> String {
        self.base.mode_write_help(modetrans)
    }

    fn add_session_item(&self, name: &str, item: SessionNamedItem, to_apply: bool) {
        self.base.add_session_item(name, item, to_apply);
    }

    fn session_item(&self, name: &str) -> Option<SessionNamedItem> {
        self.base.session_item(name)
    }
}

/// Record the controller in the XSControl dictionary.
pub fn record_iges_controller(mod_fnes: bool) -> Arc<dyn Controller> {
    let c = Arc::new(IgesController::new(mod_fnes));
    let name = if mod_fnes { "fnes" } else { "iges" };
    record_controller(name, c.clone());
    c
}
