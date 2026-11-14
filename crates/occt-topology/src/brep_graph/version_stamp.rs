//! `BRepGraph_VersionStamp` — UID + OwnGen + Clear-generation snapshot.
//!
//! Source: `BRepGraph_VersionStamp.hxx` / `.cxx`.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

use super::uid::{ItemUid, RefUid, Uid};

/// `BRepGraph_VersionStamp::Domain` (`hxx:41-46`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum VersionStampDomain {
    #[default]
    None = 0,
    Node = 1,
    Reference = 2,
}

/// `BRepGraph_VersionStamp` (`hxx:38-161`).
#[derive(Debug, Clone, Copy, Default)]
pub struct VersionStamp {
    pub node_uid: Uid,
    pub ref_uid: RefUid,
    pub mutation_gen: u32,
    pub generation: u32,
    pub domain: VersionStampDomain,
}

impl VersionStamp {
    /// Node-domain stamp (`hxx:66-74`).
    pub fn from_node(uid: Uid, mutation_gen: u32, generation: u32) -> Self {
        Self {
            node_uid: uid,
            ref_uid: RefUid::invalid(),
            mutation_gen,
            generation,
            domain: VersionStampDomain::Node,
        }
    }

    /// Reference-domain stamp (`hxx:80-88`).
    pub fn from_ref(ref_uid: RefUid, mutation_gen: u32, generation: u32) -> Self {
        Self {
            node_uid: Uid::invalid(),
            ref_uid,
            mutation_gen,
            generation,
            domain: VersionStampDomain::Reference,
        }
    }

    /// `IsValid()` (`hxx:91-102`).
    pub fn is_valid(self) -> bool {
        match self.domain {
            VersionStampDomain::Node => self.node_uid.is_valid(),
            VersionStampDomain::Reference => self.ref_uid.is_valid(),
            VersionStampDomain::None => self.node_uid.is_valid() || self.ref_uid.is_valid(),
        }
    }

    /// `IsNodeStamp()` (`hxx:105-112`).
    pub fn is_node_stamp(self) -> bool {
        match self.domain {
            VersionStampDomain::Node => self.node_uid.is_valid(),
            VersionStampDomain::None => self.node_uid.is_valid() && !self.ref_uid.is_valid(),
            VersionStampDomain::Reference => false,
        }
    }

    /// `IsRefStamp()` (`hxx:115-122`).
    pub fn is_ref_stamp(self) -> bool {
        match self.domain {
            VersionStampDomain::Reference => self.ref_uid.is_valid(),
            VersionStampDomain::None => self.ref_uid.is_valid() && !self.node_uid.is_valid(),
            VersionStampDomain::Node => false,
        }
    }

    /// `ItemUID()` (`hxx:125-136`).
    pub fn item_uid(self) -> ItemUid {
        match self.domain {
            VersionStampDomain::Node => ItemUid::node(self.node_uid.kind, self.node_uid.counter),
            VersionStampDomain::Reference => {
                ItemUid::reference(self.ref_uid.kind, self.ref_uid.counter)
            }
            VersionStampDomain::None => ItemUid::invalid(),
        }
    }

    /// `IsSameItem` (`cxx:116-131`) — same domain+UID, ignore gens.
    pub fn is_same_item(self, other: Self) -> bool {
        if self.domain != other.domain {
            return false;
        }
        match self.domain {
            VersionStampDomain::Node => self.node_uid == other.node_uid,
            VersionStampDomain::Reference => self.ref_uid == other.ref_uid,
            VersionStampDomain::None => {
                self.node_uid == other.node_uid && self.ref_uid == other.ref_uid
            }
        }
    }

    /// `HashValue()` (`cxx:135-154`).
    pub fn hash_value(self) -> u64 {
        let mut h = DefaultHasher::new();
        (self.domain as u8).hash(&mut h);
        match self.domain {
            VersionStampDomain::Node => self.node_uid.hash(&mut h),
            VersionStampDomain::Reference => self.ref_uid.hash(&mut h),
            VersionStampDomain::None => 0u8.hash(&mut h),
        }
        self.mutation_gen.hash(&mut h);
        self.generation.hash(&mut h);
        h.finish()
    }

    /// `ToGUID` (`cxx:23-85`) — deterministic 16-byte id from stamp + graph GUID.
    pub fn to_guid(self, graph_guid: &[u8; 16]) -> [u8; 16] {
        let domain = self.domain as u8;
        let (counter, kind) = match self.domain {
            VersionStampDomain::Node => (self.node_uid.counter as u64, self.node_uid.kind as i32),
            VersionStampDomain::Reference => {
                (self.ref_uid.counter as u64, self.ref_uid.kind as i32)
            }
            VersionStampDomain::None => (0u64, 0i32),
        };
        let mut buf = Vec::with_capacity(16 + 1 + 8 + 4 + 4 + 4);
        buf.extend_from_slice(graph_guid);
        buf.push(domain);
        buf.extend_from_slice(&counter.to_ne_bytes());
        buf.extend_from_slice(&kind.to_ne_bytes());
        buf.extend_from_slice(&self.mutation_gen.to_ne_bytes());
        buf.extend_from_slice(&self.generation.to_ne_bytes());

        let off = buf.len();
        let quarter = off / 4;
        let h1 = hash_bytes(&buf[..quarter]);
        let h2 = hash_bytes(&buf[quarter..quarter * 2]);
        let h3 = hash_bytes(&buf[quarter * 2..quarter * 3]);
        let h4 = hash_bytes(&buf[quarter * 3..]);
        let mut out = [0u8; 16];
        out[0..4].copy_from_slice(&(h1 as u32).to_ne_bytes());
        out[4..8].copy_from_slice(&(h2 as u32).to_ne_bytes());
        out[8..12].copy_from_slice(&(h3 as u32).to_ne_bytes());
        out[12..16].copy_from_slice(&(h4 as u32).to_ne_bytes());
        out
    }
}

impl PartialEq for VersionStamp {
    /// `operator==` (`cxx:89-112`).
    fn eq(&self, other: &Self) -> bool {
        if !self.is_valid() && !other.is_valid() {
            return true;
        }
        if self.domain != other.domain {
            return false;
        }
        if self.mutation_gen != other.mutation_gen || self.generation != other.generation {
            return false;
        }
        match self.domain {
            VersionStampDomain::Node => self.node_uid == other.node_uid,
            VersionStampDomain::Reference => self.ref_uid == other.ref_uid,
            VersionStampDomain::None => {
                self.node_uid == other.node_uid && self.ref_uid == other.ref_uid
            }
        }
    }
}

impl Eq for VersionStamp {}

impl Hash for VersionStamp {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.hash_value().hash(state);
    }
}

fn hash_bytes(bytes: &[u8]) -> u64 {
    let mut h = DefaultHasher::new();
    bytes.hash(&mut h);
    h.finish()
}
