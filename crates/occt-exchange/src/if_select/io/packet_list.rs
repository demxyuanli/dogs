//! `IFSelect_PacketList` (`IFSelect_PacketList.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator};
use crate::if_select::model::InterfaceModel;

/// `IFSelect_PacketList`.
pub struct PacketList {
    model: Arc<dyn InterfaceModel>,
    name: String,
    /// Per-entity duplication counts (1-based index into vec via [num]).
    dupls: Vec<i32>,
    /// Current-packet flags (1 if already added this packet).
    flags: Vec<i32>,
    /// packets[packet_index] = entity ids
    packs: Vec<Vec<EntityId>>,
    last: i32,
    begin: bool,
}

impl PacketList {
    pub fn new(model: Arc<dyn InterfaceModel>) -> Self {
        let nb = model.nb_entities() as usize;
        Self {
            model,
            name: "Packets".to_string(),
            dupls: vec![0; nb + 1],
            flags: vec![0; nb + 1],
            packs: Vec::new(),
            last: 0,
            begin: false,
        }
    }

    pub fn set_name(&mut self, name: &str) {
        self.name = name.to_string();
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn model(&self) -> Arc<dyn InterfaceModel> {
        self.model.clone()
    }

    /// `AddPacket` (`cxx:58-78`).
    pub fn add_packet(&mut self) {
        for f in self.flags.iter_mut().skip(1) {
            *f = 0;
        }
        if !self.begin {
            self.last += 1;
            self.packs.push(Vec::new());
        }
        self.begin = false;
    }

    /// `Add` (`cxx:80-99`).
    pub fn add(&mut self, ent: EntityId) -> Result<(), String> {
        let num = ent;
        if num <= 0 || num as usize >= self.dupls.len() {
            return Err("PacketList:Add, Entity not in Model".into());
        }
        if self.last == 0 {
            return Err("PacketList:Add, no Packet yet added".into());
        }
        let n = num as usize;
        if self.flags[n] != 0 {
            return Ok(());
        }
        self.flags[n] = 1;
        self.dupls[n] += 1;
        self.packs[(self.last as usize) - 1].push(num);
        self.begin = false;
        Ok(())
    }

    pub fn add_list(&mut self, list: &[EntityId]) -> Result<(), String> {
        for &id in list {
            self.add(id)?;
        }
        Ok(())
    }

    pub fn nb_packets(&self) -> i32 {
        if self.begin {
            self.last - 1
        } else {
            self.last
        }
    }

    pub fn nb_entities(&self, numpack: i32) -> i32 {
        if numpack <= 0 || numpack > self.nb_packets() {
            return 0;
        }
        self.packs[(numpack as usize) - 1].len() as i32
    }

    pub fn entities(&self, numpack: i32) -> EntityIterator {
        if numpack <= 0 || numpack > self.nb_packets() {
            return EntityIterator::new();
        }
        EntityIterator::from_ids(self.packs[(numpack as usize) - 1].iter().copied())
    }

    pub fn highest_duplication_count(&self) -> i32 {
        self.dupls.iter().skip(1).copied().max().unwrap_or(0)
    }

    pub fn nb_duplicated(&self, count: i32, and_more: bool) -> i32 {
        self.dupls
            .iter()
            .skip(1)
            .filter(|&&j| j == count || (and_more && j > count))
            .count() as i32
    }

    pub fn duplicated(&self, count: i32, and_more: bool) -> EntityIterator {
        let mut list = EntityIterator::new();
        for (i, &j) in self.dupls.iter().enumerate().skip(1) {
            if j == count || (and_more && j > count) {
                list.add_item(i as i32);
            }
        }
        list
    }
}
