//! `IFSelect_DispPerOne` / `DispPerCount` / `DispPerFiles` / `DispPerSignature`.

use std::sync::{Arc, Mutex};

use crate::if_select::graph::GraphView;
use crate::if_select::selection::Selection;
use crate::if_select::session::IntParam;
use crate::if_select::signature::SignCounter;

use super::dispatch::{Dispatch, DispatchState, PacketParts};

/// Strong-component roots are Part A Graph territory. Without sharing, each
/// selected entity is its own root (degenerate Graph / SCRoots identity case).
fn selection_roots(disp: &dyn Dispatch, g: &GraphView) -> Vec<i32> {
    disp.get_entities(g).items().to_vec()
}

/// `IFSelect_DispPerOne` (`IFSelect_DispPerOne.cxx`).
pub struct DispPerOne {
    state: DispatchState,
}

impl Default for DispPerOne {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerOne {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
}

impl Dispatch for DispPerOne {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn limited_max(&self, nbent: i32) -> Option<i32> {
        Some(nbent)
    }
    fn label(&self) -> String {
        "One File per Input Entity".to_string()
    }
    /// `Packets` (`cxx:40-48`) — one packet per root.
    fn packets(&self, g: &GraphView) -> PacketParts {
        let roots = selection_roots(self, g);
        PacketParts {
            packets: roots.into_iter().map(|id| vec![id]).collect(),
        }
    }
}

/// `IFSelect_DispPerCount` (`IFSelect_DispPerCount.cxx`).
pub struct DispPerCount {
    state: DispatchState,
    count: Option<Arc<Mutex<IntParam>>>,
}

impl Default for DispPerCount {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerCount {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
            count: None,
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
    pub fn set_count(&mut self, pcount: Option<Arc<Mutex<IntParam>>>) {
        self.count = pcount;
    }
    pub fn count_value(&self) -> i32 {
        let mut pcount = 0;
        if let Some(c) = &self.count {
            if let Ok(g) = c.lock() {
                pcount = g.value();
            }
        }
        if pcount <= 0 {
            1
        } else {
            pcount
        }
    }
}

impl Dispatch for DispPerCount {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn limited_max(&self, nbent: i32) -> Option<i32> {
        Some(1 + nbent / self.count_value())
    }
    fn label(&self) -> String {
        format!("One File per {} Entities", self.count_value())
    }
    /// `Packets` (`cxx:67-92`) — group `count` roots per packet.
    fn packets(&self, g: &GraphView) -> PacketParts {
        let pcount = self.count_value();
        let roots = selection_roots(self, g);
        let mut packets = Vec::new();
        let mut cur: Vec<i32> = Vec::new();
        let mut i = 0i32;
        for id in roots {
            if i == 0 {
                if !cur.is_empty() {
                    packets.push(std::mem::take(&mut cur));
                }
            }
            cur.push(id);
            i += 1;
            if i >= pcount {
                i = 0;
            }
        }
        if !cur.is_empty() {
            packets.push(cur);
        }
        PacketParts { packets }
    }
}

/// `IFSelect_DispPerFiles` (`IFSelect_DispPerFiles.cxx`).
pub struct DispPerFiles {
    state: DispatchState,
    count: Option<Arc<Mutex<IntParam>>>,
}

impl Default for DispPerFiles {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerFiles {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
            count: None,
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
    pub fn set_count(&mut self, pcount: Option<Arc<Mutex<IntParam>>>) {
        self.count = pcount;
    }
    pub fn count_value(&self) -> i32 {
        let mut pcount = 0;
        if let Some(c) = &self.count {
            if let Ok(g) = c.lock() {
                pcount = g.value();
            }
        }
        if pcount <= 0 {
            1
        } else {
            pcount
        }
    }
}

impl Dispatch for DispPerFiles {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn limited_max(&self, _nbent: i32) -> Option<i32> {
        Some(self.count_value())
    }
    fn label(&self) -> String {
        format!("Maximum {} Files", self.count_value())
    }
    /// `Packets` (`cxx:67-98`) — distribute roots into at most `count` files.
    fn packets(&self, g: &GraphView) -> PacketParts {
        let mut per_packet = self.count_value();
        let roots = selection_roots(self, g);
        let nb = roots.len() as i32;
        if per_packet > 0 {
            // cxx: pcount = (nb - 1) / pcount + 1  (roots per packet)
            per_packet = (nb - 1) / per_packet + 1;
        }
        let mut packets = Vec::new();
        let mut cur: Vec<i32> = Vec::new();
        let mut i = 0i32;
        for id in roots {
            if i == 0 && !cur.is_empty() {
                packets.push(std::mem::take(&mut cur));
            }
            cur.push(id);
            i += 1;
            if i >= per_packet {
                i = 0;
            }
        }
        if !cur.is_empty() {
            packets.push(cur);
        }
        PacketParts { packets }
    }
}

/// `IFSelect_DispPerSignature` (`IFSelect_DispPerSignature.cxx`).
pub struct DispPerSignature {
    state: DispatchState,
    sign: Option<Arc<Mutex<SignCounter>>>,
}

impl Default for DispPerSignature {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerSignature {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
            sign: None,
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
    pub fn set_sign_counter(&mut self, sign: Option<Arc<Mutex<SignCounter>>>) {
        if let Some(ref s) = sign {
            if let Ok(mut g) = s.lock() {
                g.list_mut().set_list(true);
            }
        }
        self.sign = sign;
    }
    pub fn sign_name(&self) -> String {
        match &self.sign {
            None => "???".to_string(),
            Some(s) => s
                .lock()
                .map(|g| g.name().to_string())
                .unwrap_or_else(|_| "???".to_string()),
        }
    }
}

impl Dispatch for DispPerSignature {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn limited_max(&self, nbent: i32) -> Option<i32> {
        Some(nbent)
    }
    fn label(&self) -> String {
        format!("One File per Signature {}", self.sign_name())
    }
    /// `Packets` (`cxx:61-91`).
    fn packets(&self, g: &GraphView) -> PacketParts {
        let Some(sign) = &self.sign else {
            let ents = if let Some(sel) = self.final_selection() {
                sel.root_result(g).items().to_vec()
            } else {
                Vec::new()
            };
            return PacketParts {
                packets: vec![ents],
            };
        };
        let Ok(mut counter) = sign.lock() else {
            return PacketParts::default();
        };
        counter.list_mut().clear();
        if let Some(sel) = self.final_selection() {
            let mut it = sel.root_result(g);
            it.start();
            while it.more() {
                counter.add_sign(it.value(), g.model().as_ref());
                it.next();
            }
        }
        let keys = counter.list().list("");
        let mut packets = Vec::new();
        for k in keys {
            if let Some(ents) = counter.list().entities_of(&k) {
                packets.push(ents.to_vec());
            }
        }
        PacketParts { packets }
    }
}
