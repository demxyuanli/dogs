//! `BRepGraph_LayerParametric` — base for graph-owned parametric generators.
//!
//! Source: `BRepGraph_LayerParametric.hxx` / `.cxx`.

use super::graph::BRepGraph;
use super::layer::{Layer, LayerRevision, LAYER_LOCK_ID};
use super::layer_lock::LayerLock;
use super::node_id::NodeId;

/// `BRepGraph_LayerParametric::GenerationFlag` (`hxx:35-40`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
pub enum GenerationFlag {
    Topology = 0x01,
    Geometry = 0x02,
    Mesh = 0x04,
}

/// `BRepGraph_LayerParametric::MeshQuality` (`hxx:43-50`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(u8)]
pub enum MeshQuality {
    VeryCoarse = 0,
    Coarse = 1,
    #[default]
    Medium = 2,
    Fine = 3,
    VeryFine = 4,
}

/// `BRepGraph_LayerParametric::AddResult` (`hxx:53-57`).
#[derive(Debug, Clone, Copy)]
pub struct ParametricAddResult {
    pub instance: u32,
    pub root: NodeId,
}

impl Default for ParametricAddResult {
    fn default() -> Self {
        Self {
            instance: INVALID_INSTANCE,
            root: NodeId::default(),
        }
    }
}

/// `THE_INVALID_INSTANCE` (`hxx:60`).
pub const INVALID_INSTANCE: u32 = u32::MAX;

/// `THE_DEFAULT_GENERATION_FLAGS` (`hxx:63-65`).
pub const DEFAULT_GENERATION_FLAGS: u32 =
    (GenerationFlag::Topology as u32) | (GenerationFlag::Geometry as u32);

/// `GenerationMask` (`hxx:70-73`).
pub const fn generation_mask(flag: GenerationFlag) -> u32 {
    flag as u32
}

/// `HasGenerationFlag` (`hxx:79-83`).
pub const fn has_generation_flag(flags: u32, flag: GenerationFlag) -> bool {
    (flags & generation_mask(flag)) != 0
}

/// `MeshQualityValue` (`hxx:93-114`).
pub const fn mesh_quality_value(
    quality: MeshQuality,
    very_coarse: u32,
    coarse: u32,
    medium: u32,
    fine: u32,
    very_fine: u32,
) -> u32 {
    match quality {
        MeshQuality::VeryCoarse => very_coarse,
        MeshQuality::Coarse => coarse,
        MeshQuality::Medium => medium,
        MeshQuality::Fine => fine,
        MeshQuality::VeryFine => very_fine,
    }
}

/// Shared state for parametric layer bases (`hxx:31` + revision from Layer).
///
/// Concrete generators (box/plane/loft) are not ported yet; this holds the
/// common helpers from `LayerParametric.cxx`.
#[derive(Clone, Debug, Default)]
pub struct LayerParametricState {
    pub revision: LayerRevision,
    attached: bool,
}

impl LayerParametricState {
    pub fn new() -> Self {
        Self::default()
    }

    /// `graphForMutation` (`cxx:25-31`) — requires attached registry context.
    ///
    /// Callers pass the owning graph; returns false when detached.
    pub fn graph_for_mutation_ok(&self) -> bool {
        self.attached
    }

    /// `lockLayer` (`cxx:35-38`) — `LayerRegistry().Ensure<LayerLock>()`.
    pub fn lock_layer<'a>(&self, graph: &'a mut BRepGraph) -> &'a mut LayerLock {
        // Rust port keeps a dedicated LayerLock slot on BRepGraph (`layer_lock_mut`).
        let _ = LAYER_LOCK_ID;
        graph.layer_lock_mut()
    }

    pub(crate) fn mark_attached(&mut self) {
        self.attached = true;
    }

    pub(crate) fn mark_detached(&mut self) {
        self.attached = false;
    }
}

/// Marker extension of [`Layer`] for parametric generators (`hxx:31`).
pub trait LayerParametric: Layer {
    fn parametric_state(&self) -> &LayerParametricState;
    fn parametric_state_mut(&mut self) -> &mut LayerParametricState;
}
