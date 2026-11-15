//! `IFSelect_GeneralModifier` / `IFSelect_Modifier`.

use std::sync::{Arc, Weak};

use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::Selection;

use super::context_modif::ContextModif;
use super::dispatch::Dispatch;

/// `IFSelect_GeneralModifier`.
pub trait GeneralModifier: Send + Sync {
    fn may_change_graph(&self) -> bool;
    fn dispatch(&self) -> Option<Arc<dyn Dispatch>>;
    fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool;
    fn has_selection(&self) -> bool;
    fn selection(&self) -> Option<Arc<dyn Selection>>;
    fn label(&self) -> String;
    /// True when this is an `IFSelect_Modifier` (model vs file).
    fn is_model_modifier(&self) -> bool {
        false
    }
}

/// Shared GeneralModifier fields (`cxx:22-73`).
pub struct GeneralModifierState {
    pub may_change_graph: bool,
    pub selection: Option<Arc<dyn Selection>>,
    pub dispatch: Option<Weak<dyn Dispatch>>,
}

impl GeneralModifierState {
    pub fn new(may_change_graph: bool) -> Self {
        Self {
            may_change_graph,
            selection: None,
            dispatch: None,
        }
    }

    pub fn may_change_graph(&self) -> bool {
        self.may_change_graph
    }

    pub fn set_dispatch(&mut self, disp: Option<Arc<dyn Dispatch>>) {
        self.dispatch = disp.map(|d| Arc::downgrade(&d));
    }

    pub fn dispatch(&self) -> Option<Arc<dyn Dispatch>> {
        self.dispatch.as_ref().and_then(|w| w.upgrade())
    }

    pub fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool {
        match self.dispatch() {
            None => true,
            Some(d) => Arc::ptr_eq(&d, disp),
        }
    }

    pub fn set_selection(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.selection = sel;
    }

    pub fn reset_selection(&mut self) {
        self.selection = None;
    }

    pub fn has_selection(&self) -> bool {
        self.selection.is_some()
    }

    pub fn selection(&self) -> Option<Arc<dyn Selection>> {
        self.selection.clone()
    }
}

/// `IFSelect_Modifier` — Perform on a produced model.
pub trait Modifier: GeneralModifier {
    fn perform(
        &self,
        ctx: &mut ContextModif,
        target: &mut dyn InterfaceModel,
        protocol: &dyn Protocol,
    );
}
