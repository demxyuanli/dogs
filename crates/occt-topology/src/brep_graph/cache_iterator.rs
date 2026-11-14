//! `BRepGraph_CacheIterator` — iterate registered cache families.
//!
//! Source: `BRepGraph_CacheIterator.hxx`.

use super::cache::Cache;
use super::cache_registry::CacheRegistry;

/// `BRepGraph_CacheIterator` (`hxx:23`).
pub struct CacheIterator<'a> {
    registry: &'a CacheRegistry,
    count: u32,
    current: u32,
}

impl<'a> CacheIterator<'a> {
    /// `BRepGraph_CacheIterator(registry)` (`hxx:27-31`).
    pub fn new(registry: &'a CacheRegistry) -> Self {
        Self {
            registry,
            count: registry.nb_caches(),
            current: 0,
        }
    }

    /// `More` (`hxx:34`).
    pub fn more(&self) -> bool {
        self.current < self.count
    }

    /// `Next` (`hxx:37`).
    pub fn next(&mut self) {
        self.current = self.current.wrapping_add(1);
    }

    /// `Value` (`hxx:40`).
    pub fn value(&self) -> Option<&'a dyn Cache> {
        self.registry.cache_at(self.current)
    }

    /// `Slot` (`hxx:43`).
    pub fn slot(&self) -> u32 {
        self.current
    }

    /// `NbCaches` (`hxx:46`).
    pub fn nb_caches(&self) -> u32 {
        self.registry.nb_caches()
    }
}
