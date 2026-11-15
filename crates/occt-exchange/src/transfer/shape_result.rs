//! `TransferBRep::ShapeResult` / `Shapes` helpers used by XSControl.

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;

use super::binder::{Binder, BinderHandle, SimpleBinderOfTransient};
use super::process::TransientProcess;

/// `TransferBRep::ShapeResult(binder)`.
pub fn shape_result_from_binder(binder: Option<&dyn Binder>) -> Option<TopoShape> {
    let binder = binder?;
    if let Some(simple) = binder.as_any().downcast_ref::<SimpleBinderOfTransient>() {
        if let Some(sh) = simple.shape() {
            return Some(sh);
        }
        // HShape stand-in stored as Any TopoShape
        if let Some(r) = simple.result() {
            if let Some(sh) = r.downcast_ref::<TopoShape>() {
                return Some(sh.clone());
            }
        }
    }
    // Walk next-result chain
    let mut next = binder.next_result();
    while let Some(n) = next {
        if let Some(sh) = shape_result_from_binder(Some(n.as_ref())) {
            return Some(sh);
        }
        next = n.next_result();
    }
    None
}

/// `TransferBRep::ShapeResult(TP, ent)`.
pub fn shape_result(tp: &TransientProcess, ent: EntityId) -> Option<TopoShape> {
    shape_result_from_binder(tp.find(ent).as_deref())
}

/// `TransferBRep::Shapes(TP, roots_only)`.
pub fn shapes_from_process(tp: &TransientProcess, roots_only: bool) -> Vec<TopoShape> {
    let mut out = Vec::new();
    if roots_only {
        let nb = tp.nb_roots();
        for i in 1..=nb {
            let ent = tp.root(i);
            if let Some(sh) = shape_result(tp, ent) {
                out.push(sh);
            }
        }
    } else {
        let nb = tp.nb_mapped();
        for i in 1..=nb {
            if let Some(sh) = shape_result_from_binder(tp.map_item(i).as_deref()) {
                out.push(sh);
            }
        }
    }
    out
}

/// Downcast helper for binder Arc.
pub fn as_simple(binder: &BinderHandle) -> Option<&SimpleBinderOfTransient> {
    binder.as_any().downcast_ref::<SimpleBinderOfTransient>()
}

/// Wrap shape as SimpleBinder (HShape path).
pub fn binder_from_shape(shape: TopoShape) -> BinderHandle {
    SimpleBinderOfTransient::with_shape(shape)
}
