//! `IGESControl_ActorWrite` (`IGESControl_ActorWrite.cxx`).

use std::sync::{Arc, Mutex};

use occt_core::message::ProgressRange;

use crate::if_select::graph::EntityId;
use crate::if_select::interface::SharedModelTable;
use crate::transfer::actor::ActorOfFinderProcess;
use crate::transfer::binder::{BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::{FinderHandle, ShapeMapper, TransientMapper};
use crate::transfer::process::FinderProcess;

/// Write actor: ShapeMapper / TransientMapper -> IGES entity id (`cxx:37-150`).
pub struct ActorWrite {
    mode_trans: Mutex<i32>,
}

impl Default for ActorWrite {
    fn default() -> Self {
        Self::new()
    }
}

impl ActorWrite {
    /// `IGESControl_ActorWrite()` (`cxx:37-40`) — ModeTrans = 0 (Faces).
    pub fn new() -> Self {
        Self {
            mode_trans: Mutex::new(0),
        }
    }

    pub fn as_arc(self) -> Arc<dyn ActorOfFinderProcess> {
        Arc::new(self)
    }
}

impl ActorOfFinderProcess for ActorWrite {
    fn mode_trans(&self) -> i32 {
        *self.mode_trans.lock().unwrap()
    }

    fn set_mode_trans(&self, mode: i32) {
        *self.mode_trans.lock().unwrap() = mode;
    }

    fn recognize(&self, start: &dyn crate::transfer::finder::Finder) -> bool {
        if start.as_any().downcast_ref::<ShapeMapper>().is_some() {
            return true;
        }
        if start.as_any().downcast_ref::<TransientMapper>().is_some() {
            return true;
        }
        false
    }

    fn transfer(
        &self,
        start: FinderHandle,
        fp: &FinderProcess,
        _the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        let mode = self.mode_trans();
        if !(0..=1).contains(&mode) {
            return None;
        }
        let Some(model) = fp.model() else {
            return None;
        };
        if let Some(shmap) = start.as_any().downcast_ref::<ShapeMapper>() {
            let shape = shmap.value();
            // BR0 / BR1 TransferShape (`cxx:70-140`): BRepToIGES then
            // `Model()->AddWithRefs(ent)`. Prefer SharedModelTable (E9);
            // fall back to root-DE-only when the session still holds EmptyModel.
            let ent = if let Some(table) = model.as_any().downcast_ref::<SharedModelTable>() {
                crate::iges::transfer_shape_add_with_refs(shape, mode, table)?
            } else {
                crate::iges::transfer_shape_root_de(shape, mode)?
            };
            let binder = SimpleBinderOfTransient::new();
            binder.set_result(Arc::new(ent as EntityId));
            return Some(binder);
        }
        if start.as_any().downcast_ref::<TransientMapper>().is_some() {
            // Geom curve/surface transfer residual without GeomToIGES.
            return None;
        }
        None
    }
}
