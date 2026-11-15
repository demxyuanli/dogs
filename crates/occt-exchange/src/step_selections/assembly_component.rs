//! `STEPSelections_AssemblyComponent` (`STEPSelections_AssemblyComponent.cxx`).

use std::sync::{Arc, Mutex};

use crate::if_select::graph::EntityId;

use super::assembly_link::AssemblyLink;

/// One SDR root with its child assembly links.
#[derive(Debug, Default)]
pub struct AssemblyComponent {
    pub sdr: EntityId,
    pub links: Mutex<Vec<Arc<AssemblyLink>>>,
}

impl AssemblyComponent {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_sdr(sdr: EntityId) -> Self {
        Self {
            sdr,
            links: Mutex::new(Vec::new()),
        }
    }

    pub fn set_sdr(&mut self, sdr: EntityId) {
        self.sdr = sdr;
    }

    pub fn sdr(&self) -> EntityId {
        self.sdr
    }

    pub fn append_link(&self, link: Arc<AssemblyLink>) {
        if let Ok(mut g) = self.links.lock() {
            g.push(link);
        }
    }

    pub fn links_snapshot(&self) -> Vec<Arc<AssemblyLink>> {
        self.links
            .lock()
            .map(|g| g.clone())
            .unwrap_or_default()
    }

    pub fn nb_links(&self) -> usize {
        self.links.lock().map(|g| g.len()).unwrap_or(0)
    }
}
