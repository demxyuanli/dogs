//! `BRepGraph_LayerIterator` — iterate registered layers.
//!
//! Source: `BRepGraph_LayerIterator.hxx`.

use super::layer::Layer;
use super::layer_registry::LayerRegistry;

/// `BRepGraph_LayerIterator` (`hxx:35`).
pub struct LayerIterator<'a> {
    registry: &'a LayerRegistry,
    count: u32,
    current: u32,
}

impl<'a> LayerIterator<'a> {
    /// `BRepGraph_LayerIterator(registry)` (`hxx:39-44`).
    pub fn new(registry: &'a LayerRegistry) -> Self {
        Self {
            registry,
            count: registry.nb_layers(),
            current: 0,
        }
    }

    /// `More` (`hxx:47`).
    pub fn more(&self) -> bool {
        self.current < self.count
    }

    /// `Next` (`hxx:50`).
    pub fn next(&mut self) {
        self.current = self.current.wrapping_add(1);
    }

    /// `Value` (`hxx:53`).
    pub fn value(&self) -> Option<&'a dyn Layer> {
        self.registry.layer_at(self.current)
    }

    /// `Slot` (`hxx:56`).
    pub fn slot(&self) -> u32 {
        self.current
    }

    /// `NbLayers` (`hxx:59`).
    pub fn nb_layers(&self) -> u32 {
        self.count
    }
}
