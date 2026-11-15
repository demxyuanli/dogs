//! `IFSelect_SignCounter` (`IFSelect_SignCounter.hxx`).

use std::collections::HashSet;
use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::Selection;

use super::signature::Signature;
use super::signature_list::SignatureList;

/// `IFSelect_SignCounter`.
pub struct SignCounter {
    list: SignatureList,
    matcher: Option<Arc<dyn Signature>>,
    with_map: bool,
    seen: HashSet<EntityId>,
    selection: Option<Arc<dyn Selection>>,
}

impl SignCounter {
    pub fn new(with_map: bool, with_list: bool) -> Self {
        Self {
            list: SignatureList::new(with_list),
            matcher: None,
            with_map,
            seen: HashSet::new(),
            selection: None,
        }
    }

    pub fn with_signature(
        matcher: Arc<dyn Signature>,
        with_map: bool,
        with_list: bool,
    ) -> Self {
        let mut s = Self::new(with_map, with_list);
        s.matcher = Some(matcher);
        if let Some(m) = &s.matcher {
            s.list.set_name(m.name());
        }
        s
    }

    pub fn signature(&self) -> Option<Arc<dyn Signature>> {
        self.matcher.clone()
    }

    pub fn set_map(&mut self, with_map: bool) {
        self.with_map = with_map;
    }

    pub fn name(&self) -> &str {
        self.list.name()
    }

    pub fn list(&self) -> &SignatureList {
        &self.list
    }

    pub fn list_mut(&mut self) -> &mut SignatureList {
        &mut self.list
    }

    /// `AddSign` — count via Signature::Value.
    pub fn add_sign(&mut self, ent: EntityId, model: &dyn InterfaceModel) {
        if self.with_map && !self.seen.insert(ent) {
            return;
        }
        let sign = if let Some(m) = &self.matcher {
            m.value(ent, model)
        } else {
            String::new()
        };
        self.list.add(Some(ent), &sign);
    }

    /// `ComputedSign` used by SelectSignature when Counter is the matcher.
    pub fn computed_sign(&self, ent: EntityId, g: &GraphView) -> String {
        if self.list.mode_sign_only() {
            return self.list.last_value().to_string();
        }
        if let Some(m) = &self.matcher {
            return m.value(ent, g.model().as_ref());
        }
        String::new()
    }

    pub fn set_selection(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.selection = sel;
    }

    /// Fill from a selection RootResult.
    pub fn add_from_selection(&mut self, sel: &dyn Selection, g: &GraphView) {
        let mut it = sel.root_result(g);
        it.start();
        while it.more() {
            self.add_sign(it.value(), g.model().as_ref());
            it.next();
        }
    }
}
