//! `XSControl_TransferWriter` (`XSControl_TransferWriter.cxx`).

use std::sync::{Arc, RwLock};

use occt_core::message::ProgressRange;
use occt_topo::shape::TopoShape;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::model_copier::CheckIterator;
use crate::transfer::binder::{Binder, SimpleBinderOfTransient};
use crate::transfer::process::FinderProcess;

use super::controller::Controller;

/// `XSControl_TransferWriter`.
pub struct TransferWriter {
    controller: RwLock<Option<Arc<dyn Controller>>>,
    finder: RwLock<Arc<FinderProcess>>,
    transfer_mode: RwLock<i32>,
}

impl TransferWriter {
    /// `XSControl_TransferWriter()` (`hxx:42-46`).
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            controller: RwLock::new(None),
            finder: RwLock::new(FinderProcess::new()),
            transfer_mode: RwLock::new(0),
        })
    }

    pub fn finder_process(&self) -> Arc<FinderProcess> {
        self.finder
            .read()
            .map(|f| f.clone())
            .unwrap_or_else(|_| FinderProcess::new())
    }

    pub fn set_finder_process(&self, fp: Arc<FinderProcess>) {
        if let Ok(mut f) = self.finder.write() {
            *f = fp;
        }
    }

    pub fn controller(&self) -> Option<Arc<dyn Controller>> {
        self.controller.read().ok().and_then(|c| c.clone())
    }

    /// `SetController` (`hxx:61-65`).
    pub fn set_controller(&self, ctl: Option<Arc<dyn Controller>>) {
        if let Ok(mut c) = self.controller.write() {
            *c = ctl;
        }
        self.clear(-1);
    }

    /// `Clear` (`cxx:34-44`).
    pub fn clear(&self, mode: i32) {
        if mode < 0 {
            if let Ok(mut f) = self.finder.write() {
                *f = FinderProcess::new();
            }
        } else if let Ok(f) = self.finder.read() {
            f.clear();
        }
    }

    pub fn transfer_mode(&self) -> i32 {
        self.transfer_mode.read().map(|m| *m).unwrap_or(0)
    }

    pub fn set_transfer_mode(&self, mode: i32) {
        if let Ok(mut m) = self.transfer_mode.write() {
            *m = mode;
        }
    }

    /// `PrintStats` (`cxx:48-62`).
    pub fn print_stats(&self, _what: i32, _mode: i32) {
        let mode = self.transfer_mode();
        println!("*******************************************************************");
        println!("******        Statistics on Transfer (Write)                 ******");
        println!("*******************************************************************");
        print!("******        Transfer Mode = {mode}");
        if let Some(ctl) = self.controller() {
            let help = ctl.mode_write_help(mode);
            if !help.is_empty() {
                print!("  I.E.  {help}");
            }
        }
        println!("       ******");
    }

    /// `RecognizeTransient` (`cxx:68-81`).
    pub fn recognize_transient(&self, obj: EntityId) -> bool {
        let Some(ctl) = self.controller() else {
            return false;
        };
        // Shape path via Utils not applicable for EntityId; call RecognizeWriteTransient.
        ctl.recognize_write_transient(obj, self.transfer_mode())
    }

    /// `TransferWriteTransient` (`cxx:85-128`).
    pub fn transfer_write_transient(
        &self,
        model: Arc<dyn InterfaceModel>,
        obj: EntityId,
    ) -> ReturnStatus {
        let Some(ctl) = self.controller() else {
            return ReturnStatus::RetError;
        };
        if model.nb_entities() < 0 {
            return ReturnStatus::RetVoid;
        }
        let fp = self.finder_process();
        fp.set_actor(None);
        self.print_stats(self.transfer_mode(), 0);
        println!("******        Transferring Transient, Entity = {obj}   ******");
        ctl.transfer_write_transient(obj, fp.as_ref(), model, self.transfer_mode())
    }

    /// `RecognizeShape` (`cxx:132-143`).
    pub fn recognize_shape(&self, shape: &TopoShape) -> bool {
        let Some(ctl) = self.controller() else {
            return false;
        };
        ctl.recognize_write_shape(shape, self.transfer_mode())
    }

    /// `TransferWriteShape` (`cxx:147-193`).
    pub fn transfer_write_shape(
        &self,
        model: Arc<dyn InterfaceModel>,
        shape: &TopoShape,
    ) -> ReturnStatus {
        self.transfer_write_shape_with_progress(model, shape, &ProgressRange::default())
    }

    /// `TransferWriteShape(theModel, theShape, theProgress)` (`cxx:147-193`).
    pub fn transfer_write_shape_with_progress(
        &self,
        model: Arc<dyn InterfaceModel>,
        shape: &TopoShape,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        let Some(ctl) = self.controller() else {
            return ReturnStatus::RetError;
        };
        let fp = self.finder_process();
        fp.set_actor(None);
        self.print_stats(self.transfer_mode(), 0);
        println!(
            "******        Transferring Shape, ShapeType = {:?}                      ******",
            shape.shape_type()
        );
        // `myController->TransferWriteShape(aShape, myTransferWriter, theModel,
        // myTransferMode, theProgress)` (`cxx:179-183`).
        ctl.transfer_write_shape_with_progress(
            shape,
            fp.as_ref(),
            model,
            self.transfer_mode(),
            the_progress,
        )
    }

    /// `CheckList` (`cxx:197-229`).
    pub fn check_list(&self) -> CheckIterator {
        let mut chl = CheckIterator::default();
        let fp = self.finder_process();
        let nb = fp.nb_mapped();
        for i in 1..=nb {
            let Some(tb) = fp.map_item(i) else {
                continue;
            };
            if tb.as_any().downcast_ref::<SimpleBinderOfTransient>().is_none() {
                continue;
            }
            if tb.fails().is_empty() && tb.warnings().is_empty() {
                continue;
            }
            for f in tb.fails() {
                chl.add_fail(&f);
            }
            chl.warnings.extend(tb.warnings());
        }
        chl
    }

    /// `ResultCheckList` (`cxx:233-265`).
    pub fn result_check_list(&self, _model: &dyn InterfaceModel) -> CheckIterator {
        // Same as CheckList for stub; Part A binds entity numbers when model Number lands.
        self.check_list()
    }
}

impl Default for TransferWriter {
    fn default() -> Self {
        Self {
            controller: RwLock::new(None),
            finder: RwLock::new(FinderProcess::new()),
            transfer_mode: RwLock::new(0),
        }
    }
}
