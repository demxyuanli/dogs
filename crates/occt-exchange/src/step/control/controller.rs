//! `STEPControl_Controller` (`STEPControl_Controller.cxx`).

use std::sync::{Arc, OnceLock};

use occt_core::message::ProgressRange;
use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::shape_upgrade::RemoveLocations;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::interface::{Static, StaticKind};
use crate::if_select::io::WorkLibrary;
use crate::if_select::interface::SharedModelTable;
use crate::if_select::model::{InterfaceModel, NamedProtocol, Protocol};
use crate::transfer::actor::{ActorOfFinderProcess, ActorOfTransientProcess};
use crate::transfer::process::FinderProcess;
use crate::xs_algo::merge_shape_transfer_info_fp_pairs;
use crate::xs_control::{Controller, ControllerBase, SessionNamedItem, XsWorkSession};

use crate::step_select::StepSelectWorkLibrary;

use super::actor_read::ActorRead;
use super::actor_write::ActorWrite;
use super::step_model_type::StepModelType;
use super::write_params::StepWriteParams;

/// `STEPControl_Controller` — STEP norm adaptor (`cxx:58-`).
pub struct StepController {
    base: ControllerBase,
}

impl StepController {
    /// `STEPControl_Controller()` (`cxx:58-`).
    pub fn new() -> Self {
        let mut base = ControllerBase::new("STEP", "step");
        Static::init_standards();
        init_step_statics();

        base.library = Some(Arc::new(StepSelectWorkLibrary::new(true)) as Arc<dyn WorkLibrary>);
        base.protocol = Some(Arc::new(NamedProtocol::new("step")) as Arc<dyn Protocol>);
        // Same Arc as Writer::shared — tolerance / ModeTrans must hit Transfer.
        let write_actor: Arc<dyn ActorOfFinderProcess> = ActorWrite::shared();
        base.adaptor_write = Some(write_actor);
        base.adaptor_read = Some(ActorRead::new(None).as_arc());

        base.set_mode_write(0, 4);
        base.set_mode_write_help(0, "AsIs");
        base.set_mode_write_help(1, "Faceted Brep");
        base.set_mode_write_help(2, "Shell Based Surface Model");
        base.set_mode_write_help(3, "Manifold Solid Brep");
        base.set_mode_write_help(4, "Geometric Curve Set");

        base.trace_static("write.step.schema", 6);
        base.trace_static("write.step.product.name", 2);
        base.trace_static("write.step.assembly", 6);
        base.trace_static("write.precision.mode", 6);
        base.trace_static("write.precision.val", 6);

        base.add_session_item(
            "step-header",
            SessionNamedItem::Other(Arc::new("APIHeaderSection_EditHeader")),
            true,
        );
        base.add_session_item(
            "step-context",
            SessionNamedItem::Other(Arc::new("STEPEdit_EditContext")),
            true,
        );
        base.add_session_item(
            "step-sdr",
            SessionNamedItem::Other(Arc::new("STEPEdit_EditSDR")),
            true,
        );

        Self { base }
    }

    /// `Init` (`cxx` static registration).
    pub fn init() -> bool {
        static DONE: OnceLock<bool> = OnceLock::new();
        *DONE.get_or_init(|| {
            let ctl = Arc::new(Self::new());
            record_controller(ctl);
            true
        })
    }

    pub fn customise_session(&self, _ws: &mut XsWorkSession) {
        // Customise selections: SelectAssembly / SelectFaces / SelectDerived etc.
        // wired through session items above; full IFSelect act registration residual.
    }
}

impl Default for StepController {
    fn default() -> Self {
        Self::new()
    }
}

impl Controller for StepController {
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
        // Growable table for ActorWrite AddWithRefs (align IGES E9).
        Some(SharedModelTable::new().as_arc())
    }

    fn adaptor_read(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.base.adaptor_read.clone()
    }

    fn adaptor_write(&self) -> Option<Arc<dyn ActorOfFinderProcess>> {
        self.base.adaptor_write.clone()
    }

    /// `STEPControl_Controller::TransferWriteShape`
    /// (`STEPControl_Controller.cxx:452-487`): the STEP-specific override of
    /// `XSControl_Controller::TransferWriteShape`. It validates `modeshape`,
    /// hands `WriteAssembly` to the write actor, and — when
    /// `WriteNonmanifold` is on — bakes every location of the shape into its
    /// geometry with `ShapeUpgrade_RemoveLocations` (`remove_level` COMPOUND)
    /// before the transfer, then merges that removal into the finder process
    /// (`MergeShapeTransferInfo`, `:483-486`).
    fn transfer_write_shape_with_progress(
        &self,
        shape: &TopoShape,
        fp: &FinderProcess,
        model: Arc<dyn InterfaceModel>,
        modetrans: i32,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        // `if (modeshape < 0 || modeshape > 4) return IFSelect_RetError;`
        // (`cxx:459-462`).
        if !(0..=4).contains(&modetrans) {
            return ReturnStatus::RetError;
        }
        let params = StepWriteParams::from_statics();
        // `ActWrite->SetGroupMode(aModel->InternalParameters.WriteAssembly)`
        // (`cxx:466-470`).
        if let Some(actor) = self.base.adaptor_write.as_ref() {
            actor.set_group_mode(params.write_assembly);
        }
        let mut a_shape = shape.clone();
        // `if (aModel->InternalParameters.WriteNonmanifold)` (`cxx:472-480`).
        // The removal map is `aModifedMap`, handed to
        // `XSAlgo_ShapeProcessor::MergeShapeTransferInfo` at `cxx:483-486`.
        let mut a_rem_loc: Option<RemoveLocations> = None;
        if params.write_nonmanifold != 0 {
            let mut rem_loc = RemoveLocations::new();
            rem_loc.set_remove_level(ShapeType::Compound);
            rem_loc.remove(&a_shape);
            if let Some(result) = rem_loc.result() {
                a_shape = result.clone();
            }
            a_rem_loc = Some(rem_loc);
        }
        // `XSControl_Controller::TransferWriteShape(aShape, FP, model,
        // modeshape, theProgress)` (`cxx:481-482`).
        let Some(actor) = self.base.adaptor_write.clone() else {
            return ReturnStatus::RetError;
        };
        let a_status = crate::xs_control::controller::transfer_write_shape_via_actor(
            actor,
            &a_shape,
            fp,
            model,
            modetrans,
            the_progress,
        );
        // `XSAlgo_ShapeProcessor::MergeShapeTransferInfo(FP, aModifedMap,
        // handle<ShapeExtend_MsgRegistrator>())` (`cxx:483-486`).
        if let Some(rem_loc) = &a_rem_loc {
            merge_shape_transfer_info_fp_pairs(fp, rem_loc.modified_shapes());
        }
        a_status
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

    fn customise(&self, ws: &mut XsWorkSession) {
        self.customise_session(ws);
    }
}

fn init_step_statics() {
    let _ = Static::init(
        "write.step.product.name",
        StaticKind::Text,
        "Open CASCADE STEP translator",
    );
    let _ = Static::init("write.step.assembly", StaticKind::Enum, "Auto");
    let _ = Static::init("write.step.schema", StaticKind::Enum, "AP214IS");
    // `write.precision.mode` / `write.precision.val` come from
    // `Interface_Static::Standards()` (`Interface_StaticStandards.cxx:68-76`):
    // Average (0) and 1.e-03. The written uncertainty is `UsedTolerance` of the
    // shape, not this value (`ActorWrite.cxx:664-691`).
    let _ = Static::init("step.angleunit.mode", StaticKind::Enum, "File");
    let _ = Static::init("read.step.shape.repr", StaticKind::Enum, "All");
    let _ = Static::init("read.step.shape.relationship", StaticKind::Enum, "ON");
    let _ = Static::init("read.step.shape.aspect", StaticKind::Enum, "ON");
    let _ = Static::init("read.step.product.mode", StaticKind::Enum, "ON");
    let _ = Static::init("read.step.product.context", StaticKind::Enum, "all");
    let _ = Static::init("read.step.assembly.level", StaticKind::Enum, "all");
    let _ = Static::init("write.step.nonmanifold", StaticKind::Integer, "0");
    let _ = Static::init("read.step.nonmanifold", StaticKind::Integer, "0");
    let _ = Static::init("write.step.vertex.mode", StaticKind::Integer, "0");
    // `DESTEP_Parameters::ReadAllShapes` / `read.step.all.shapes` (`== 1` enables
    // orphan MSB/SBSM roots in `NbRootsForTransfer`, `STEPControl_Reader.cxx:341`).
    let _ = Static::init("read.step.all.shapes", StaticKind::Integer, "0");
    // `TransferRelatedSRR` constructive-geometry arm (`ActorRead.cxx:2714-2720`).
    let _ = Static::init(
        "read.step.constructivegeom.relationship",
        StaticKind::Enum,
        "OFF",
    );
    let _ = StepModelType::AsIs; // keep type linked
}

/// `record` helper used by Init — wraps xs_control::record.
fn record_controller(ctl: Arc<StepController>) {
    let long = ctl.long_name().to_string();
    let short = ctl.short_name().to_string();
    crate::xs_control::record_controller(&long, ctl.clone());
    crate::xs_control::record_controller(&short, ctl);
}
