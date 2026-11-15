//! Pilot-facing helpers over Part A `WorkSession` (no private-field access).

use std::any::Any;
use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::selection::Selection;

use super::work_session::WorkSession;

impl WorkSession {
    /// `NumberFromLabel` — parse int; else 0 (label map UNPORTED).
    pub fn number_from_label(&self, val: &str) -> i32 {
        val.parse::<i32>().unwrap_or(0)
    }

    /// `GiveList` from a selection name or entity number string.
    pub fn give_list(&self, first: &str) -> Vec<EntityId> {
        if first.is_empty() {
            return Vec::new();
        }
        if let Some(sel) = self.named_selection(first) {
            if let Some(g) = self.graph() {
                return sel.unique_result(g).items().to_vec();
            }
            return Vec::new();
        }
        let n = self.number_from_label(first);
        if n > 0 {
            vec![n]
        } else {
            Vec::new()
        }
    }

    /// `RemoveItem` — no-op until full item table lands (Part A hub is partial).
    pub fn remove_item(&mut self, _item: &Arc<dyn Any + Send + Sync>) {}

    /// `AddItem` — keep Selection via anonymous name when downcast succeeds.
    pub fn add_item(&mut self, item: Arc<dyn Any + Send + Sync>) -> i32 {
        if let Ok(sel) = item.clone().downcast::<SelHolder>() {
            let name = format!("_anon_{}", sel.0.label());
            self.add_named_selection(&name, sel.0.clone());
        }
        let _ = item;
        1
    }

    /// `AddNamedItem`.
    pub fn add_named_item(&mut self, name: &str, item: Arc<dyn Any + Send + Sync>) -> i32 {
        if let Ok(sel) = item.clone().downcast::<SelHolder>() {
            self.add_named_selection(name, sel.0.clone());
            return 1;
        }
        let _ = item;
        1
    }
}

/// Wrapper so SessionPilot can record Selections as `Any`.
pub struct SelHolder(pub Arc<dyn Selection>);
