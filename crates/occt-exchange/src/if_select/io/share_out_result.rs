//! `IFSelect_ShareOutResult` (`IFSelect_ShareOutResult.cxx`).
//!
//! Trait face used by ModelCopier; [`ShareOutEvaluator`] is the full Prepare/Packets port.

use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};

use super::dispatch::Dispatch;
use super::packet_list::PacketList;
use super::share_out::ShareOut;

/// One evaluated packet produced by ShareOutResult.
#[derive(Clone, Debug, Default)]
pub struct ShareOutPacket {
    pub file_name: String,
    pub dispatch_rank: i32,
    /// `(numod, nbmod)` from `PacketsInDispatch`.
    pub packet_in_dispatch: (i32, i32),
    pub packet_root: EntityIterator,
}

/// Evaluation cursor over ShareOut packets (`IFSelect_ShareOutResult`).
pub trait ShareOutResult: Send {
    fn graph(&self) -> &GraphView;
    fn share_out(&self) -> &ShareOut;
    /// `Evaluate` then position before first packet.
    fn evaluate(&mut self);
    fn more(&self) -> bool;
    fn next(&mut self);
    fn file_name(&self) -> &str;
    fn dispatch_rank(&self) -> i32;
    fn packets_in_dispatch(&self) -> (i32, i32);
    fn packet_root(&self) -> EntityIterator;
}

/// Minimal packet-list evaluator: one packet = entire model entities.
pub struct SinglePacketResult {
    graph: GraphView,
    share_out: ShareOut,
    file_name: String,
    done: bool,
    started: bool,
}

impl SinglePacketResult {
    pub fn new(graph: GraphView, share_out: ShareOut, file_name: impl Into<String>) -> Self {
        Self {
            graph,
            share_out,
            file_name: file_name.into(),
            done: false,
            started: false,
        }
    }
}

impl ShareOutResult for SinglePacketResult {
    fn graph(&self) -> &GraphView {
        &self.graph
    }

    fn share_out(&self) -> &ShareOut {
        &self.share_out
    }

    fn evaluate(&mut self) {
        self.started = true;
        self.done = false;
    }

    fn more(&self) -> bool {
        self.started && !self.done
    }

    fn next(&mut self) {
        self.done = true;
    }

    fn file_name(&self) -> &str {
        &self.file_name
    }

    fn dispatch_rank(&self) -> i32 {
        1
    }

    fn packets_in_dispatch(&self) -> (i32, i32) {
        (1, 1)
    }

    fn packet_root(&self) -> EntityIterator {
        self.graph.model_entities()
    }
}

/// Full `IFSelect_ShareOutResult` Prepare / iterate / PacketContent (`cxx:81-287`).
pub struct ShareOutEvaluator {
    share_out: ShareOut,
    dispatch: Option<Arc<dyn Dispatch>>,
    graph: GraphView,
    evaluated: bool,
    packets: Vec<Vec<i32>>,
    disp_list: Vec<i32>,
    pack_num: i32,
    disp_num: i32,
    pack_disp: i32,
    nb_in_disp: i32,
    /// Cached file name for current packet (`FileName`).
    cur_file: String,
}

impl ShareOutEvaluator {
    /// From ShareOut + Graph (`cxx:35-43`).
    pub fn from_share_out(sho: &ShareOut, g: &GraphView) -> Self {
        Self {
            share_out: sho.clone_light(),
            dispatch: None,
            graph: g.clone(),
            evaluated: false,
            packets: Vec::new(),
            disp_list: Vec::new(),
            pack_num: 1,
            disp_num: 1,
            pack_disp: 1,
            nb_in_disp: 0,
            cur_file: String::new(),
        }
    }

    /// From single Dispatch + Graph (`cxx:56-64`).
    pub fn from_dispatch(disp: Arc<dyn Dispatch>, sho: ShareOut, g: &GraphView) -> Self {
        Self {
            share_out: sho,
            dispatch: Some(disp),
            graph: g.clone(),
            evaluated: false,
            packets: Vec::new(),
            disp_list: Vec::new(),
            pack_num: 1,
            disp_num: 1,
            pack_disp: 1,
            nb_in_disp: 0,
            cur_file: String::new(),
        }
    }

    pub fn reset(&mut self) {
        self.evaluated = false;
    }

    fn prepare(&mut self) {
        self.packets.clear();
        self.disp_list.clear();
        let use_sho = self.dispatch.is_none();
        let nb = if use_sho {
            self.share_out.nb_dispatches()
        } else {
            1
        };
        let first = if use_sho {
            self.share_out.last_run() + 1
        } else {
            1
        };
        for i in first..=nb {
            let disp = if use_sho {
                self.share_out.dispatch(i)
            } else {
                self.dispatch.clone()
            };
            let Some(d) = disp else {
                continue;
            };
            if d.final_selection().is_none() {
                continue;
            }
            let packs = d.packets(&self.graph);
            for packet in packs.packets {
                if packet.is_empty() {
                    continue;
                }
                self.packets.push(packet);
                self.disp_list.push(i);
            }
        }
        self.disp_num = self.disp_list.first().copied().unwrap_or(1);
        self.pack_num = 1;
        self.pack_disp = 1;
        self.nb_in_disp = 0;
        for &d in &self.disp_list {
            if d != self.disp_num {
                break;
            }
            self.nb_in_disp += 1;
        }
        if use_sho && !self.disp_list.is_empty() {
            self.dispatch = self.share_out.dispatch(self.disp_num);
        }
        self.refresh_file_name();
    }

    fn refresh_file_name(&mut self) {
        let nd = self.disp_num;
        let np = self.pack_disp;
        let nbp = self.nb_in_disp;
        self.cur_file = self.share_out.file_name(nd, np, nbp);
    }

    /// `Packets` (`cxx:91-109`).
    pub fn as_packet_list(&mut self, complete: bool) -> PacketList {
        self.evaluate();
        let mut list = PacketList::new(self.graph.model().clone());
        for idx in 0..self.packets.len() {
            list.add_packet();
            if complete {
                let content = self.packet_content_at(idx);
                let _ = list.add_list(content.items());
            } else {
                let _ = list.add_list(&self.packets[idx]);
            }
        }
        list
    }

    pub fn nb_packets(&mut self) -> i32 {
        self.evaluate();
        self.packets.len() as i32
    }

    /// `PacketContent` (`cxx:267-279`).
    pub fn packet_content(&self) -> EntityIterator {
        self.packet_content_at((self.pack_num as usize).wrapping_sub(1))
    }

    fn packet_content_at(&self, idx: usize) -> EntityIterator {
        let Some(roots) = self.packets.get(idx) else {
            return EntityIterator::new();
        };
        let mut g = self.graph.clone();
        if !g.mode_stat() {
            g = g.with_mode_stat(true);
        } else {
            g.reset_status();
        }
        for &id in roots {
            g.get_from_entity(id, true, 0);
        }
        g.present_entities()
    }
}

impl ShareOutResult for ShareOutEvaluator {
    fn graph(&self) -> &GraphView {
        &self.graph
    }

    fn share_out(&self) -> &ShareOut {
        &self.share_out
    }

    fn evaluate(&mut self) {
        if self.evaluated {
            return;
        }
        self.prepare();
        self.evaluated = true;
    }

    fn more(&self) -> bool {
        self.evaluated && self.pack_num >= 1 && (self.pack_num as usize) <= self.packets.len()
    }

    fn next(&mut self) {
        self.pack_num += 1;
        let dispnum = if (self.pack_num as usize) <= self.disp_list.len() {
            self.disp_list[(self.pack_num as usize) - 1]
        } else {
            self.nb_in_disp = 0;
            return;
        };
        if self.disp_num == dispnum {
            self.pack_disp += 1;
        } else {
            self.disp_num = dispnum;
            self.pack_disp = 1;
            self.nb_in_disp = 0;
            for i in (self.pack_num as usize - 1)..self.disp_list.len() {
                if self.disp_list[i] != self.disp_num {
                    break;
                }
                self.nb_in_disp += 1;
            }
            self.dispatch = self.share_out.dispatch(self.disp_num);
        }
        self.refresh_file_name();
    }

    fn file_name(&self) -> &str {
        &self.cur_file
    }

    fn dispatch_rank(&self) -> i32 {
        self.disp_num
    }

    fn packets_in_dispatch(&self) -> (i32, i32) {
        (self.pack_disp, self.nb_in_disp)
    }

    fn packet_root(&self) -> EntityIterator {
        let idx = (self.pack_num as usize).wrapping_sub(1);
        match self.packets.get(idx) {
            Some(p) => EntityIterator::from_ids(p.iter().copied()),
            None => EntityIterator::new(),
        }
    }
}
