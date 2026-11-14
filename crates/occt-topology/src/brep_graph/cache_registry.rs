//! `BRepGraph_CacheRegistry` — GUID-keyed runtime registry of cache services.
//!
//! Source: `BRepGraph_CacheRegistry.hxx` / `.cxx`.

use std::collections::HashMap;

use super::cache::{Cache, CacheId};
use super::cache_iterator::CacheIterator;
use super::copy_remap::CopyRemap;

/// `BRepGraph_CacheRegistry` (`hxx:39`).
#[derive(Default)]
pub struct CacheRegistry {
    caches: Vec<Box<dyn Cache>>,
    guid_to_slot: HashMap<CacheId, u32>,
}

impl Clone for CacheRegistry {
    fn clone(&self) -> Self {
        Self {
            caches: self.caches.iter().map(|c| c.clone_box()).collect(),
            guid_to_slot: self.guid_to_slot.clone(),
        }
    }
}

impl CacheRegistry {
    pub fn new() -> Self {
        Self::default()
    }

    /// `RegisterCache` (`cxx:84-88` / `cxx:314-344`).
    pub fn register_cache(&mut self, cache: Box<dyn Cache>) -> u32 {
        self.register_cache_locked(cache)
    }

    /// `Register` (`cxx:195-198`).
    pub fn register(&mut self, cache: Box<dyn Cache>) -> u32 {
        self.register_cache(cache)
    }

    /// `UnregisterCache` (`cxx:92-117`).
    pub fn unregister_cache(&mut self, guid: CacheId) {
        let Some(&slot) = self.guid_to_slot.get(&guid) else {
            return;
        };
        let last_slot = (self.caches.len() as u32).saturating_sub(1);
        let mut removed = self.caches.swap_remove(slot as usize);
        if slot != last_slot {
            if let Some(moved) = self.caches.get(slot as usize) {
                self.guid_to_slot.insert(moved.id(), slot);
            }
        }
        self.guid_to_slot.remove(&guid);
        removed.clear();
        removed.on_detached();
    }

    /// `FindCache` (`cxx:121-125`).
    pub fn find_cache(&self, guid: CacheId) -> Option<&dyn Cache> {
        let slot = *self.guid_to_slot.get(&guid)?;
        self.caches.get(slot as usize).map(|c| c.as_ref())
    }

    /// Typed `Find` (`hxx:80-84`).
    pub fn find<T: Cache + 'static>(&self, guid: CacheId) -> Option<&T> {
        self.find_cache(guid)?.as_any().downcast_ref::<T>()
    }

    /// Typed mutable find.
    pub fn find_mut<T: Cache + 'static>(&mut self, guid: CacheId) -> Option<&mut T> {
        let slot = *self.guid_to_slot.get(&guid)?;
        self.caches
            .get_mut(slot as usize)?
            .as_any_mut()
            .downcast_mut::<T>()
    }

    /// `Ensure` (`hxx:88-93` / `cxx:129-155`).
    pub fn ensure<T, F>(&mut self, guid: CacheId, factory: F) -> &mut T
    where
        T: Cache + 'static,
        F: FnOnce() -> T,
    {
        if self.find::<T>(guid).is_some() {
            return self.find_mut::<T>(guid).expect("cache present");
        }
        let cache = factory();
        debug_assert_eq!(cache.id(), guid, "Ensure factory ID mismatch");
        self.register_cache_locked(Box::new(cache));
        self.find_mut::<T>(guid).expect("cache just registered")
    }

    /// `FindSlot` by GUID (`cxx:159-169`).
    pub fn find_slot(&self, guid: CacheId) -> Option<u32> {
        self.guid_to_slot.get(&guid).copied()
    }

    /// `Cache(slot)` (`cxx:173-181`).
    pub fn cache_at(&self, slot: u32) -> Option<&dyn Cache> {
        self.caches.get(slot as usize).map(|c| c.as_ref())
    }

    /// `NbCaches` (`hxx:114-118`).
    pub fn nb_caches(&self) -> u32 {
        self.caches.len() as u32
    }

    /// `CacheIter` (`cxx:210-213`).
    pub fn cache_iter(&self) -> CacheIterator<'_> {
        CacheIterator::new(self)
    }

    /// `ClearAll` (`cxx:217-228`) — clear data, keep services registered.
    pub fn clear_all(&mut self) {
        for cache in &mut self.caches {
            cache.clear();
        }
    }

    /// `Clear` (`cxx:185-191`) — unregister all.
    pub fn clear(&mut self) {
        self.detach_all_locked();
        self.caches.clear();
        self.guid_to_slot.clear();
    }

    /// `CopyFreshCachesTo` (`cxx:232-257` / `261-285`).
    ///
    /// Callers supply a live `CopyRemap` (FlatDataMap construction remains with
    /// the copy path).
    pub fn copy_fresh_caches_to(&self, copy: &mut CopyRemap<'_>) {
        for cache in &self.caches {
            cache.copy_fresh_to(copy);
        }
    }

    fn register_cache_locked(&mut self, mut cache: Box<dyn Cache>) -> u32 {
        let guid = cache.id();
        if let Some(&slot) = self.guid_to_slot.get(&guid) {
            if let Some(prev) = self.caches.get_mut(slot as usize) {
                prev.clear();
                prev.on_detached();
            }
            cache.on_attached();
            self.caches[slot as usize] = cache;
            return slot;
        }
        let new_slot = self.caches.len() as u32;
        cache.on_attached();
        self.caches.push(cache);
        self.guid_to_slot.insert(guid, new_slot);
        new_slot
    }

    fn detach_all_locked(&mut self) {
        for cache in &mut self.caches {
            cache.clear();
            cache.on_detached();
        }
    }
}
