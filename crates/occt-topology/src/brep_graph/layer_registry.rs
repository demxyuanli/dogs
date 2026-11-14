//! `BRepGraph_LayerRegistry` — GUID-keyed runtime registry of graph layers.
//!
//! Source: `BRepGraph_LayerRegistry.hxx` / `.cxx`.

use std::collections::HashMap;

use super::copy_remap::CopyRemap;
use super::item_id::ItemId;
use super::layer::{kind_bit, ref_kind_bit, Layer, LayerId};
use super::layer_iterator::LayerIterator;
use super::node_id::NodeId;
use super::ref_id::RefId;

/// `BRepGraph_LayerRegistry` (`hxx:35`).
#[derive(Default)]
pub struct LayerRegistry {
    layers: Vec<Box<dyn Layer>>,
    guid_to_slot: HashMap<LayerId, u32>,
    subscribed_kinds_mask: i32,
    subscribed_ref_kinds_mask: i32,
}

impl Clone for LayerRegistry {
    fn clone(&self) -> Self {
        Self {
            layers: self.layers.iter().map(|l| l.clone_box()).collect(),
            guid_to_slot: self.guid_to_slot.clone(),
            subscribed_kinds_mask: self.subscribed_kinds_mask,
            subscribed_ref_kinds_mask: self.subscribed_ref_kinds_mask,
        }
    }
}

impl LayerRegistry {
    pub fn new() -> Self {
        Self::default()
    }

    /// `RegisterLayer` (`cxx:74-78` / `cxx:82-115`).
    pub fn register_layer(&mut self, layer: Box<dyn Layer>) -> u32 {
        self.register_layer_locked(layer)
    }

    /// `UnregisterLayer` (`cxx:119-145`).
    pub fn unregister_layer(&mut self, guid: LayerId) {
        let Some(&slot) = self.guid_to_slot.get(&guid) else {
            return;
        };
        let last_slot = (self.layers.len() as u32).saturating_sub(1);
        let mut removed = self.layers.swap_remove(slot as usize);
        if slot != last_slot {
            if let Some(moved) = self.layers.get(slot as usize) {
                self.guid_to_slot.insert(moved.id(), slot);
            }
        }
        self.guid_to_slot.remove(&guid);
        self.recompute_subscribed_kinds_mask();
        removed.on_detached();
    }

    /// `FindLayer` (`cxx:173-177`).
    pub fn find_layer(&self, guid: LayerId) -> Option<&dyn Layer> {
        let slot = *self.guid_to_slot.get(&guid)?;
        self.layers.get(slot as usize).map(|l| l.as_ref())
    }

    /// Typed `Find` (`hxx:67-71`).
    pub fn find<T: Layer + 'static>(&self, guid: LayerId) -> Option<&T> {
        self.find_layer(guid)?.as_any().downcast_ref::<T>()
    }

    /// Typed mutable find.
    pub fn find_mut<T: Layer + 'static>(&mut self, guid: LayerId) -> Option<&mut T> {
        let slot = *self.guid_to_slot.get(&guid)?;
        self.layers
            .get_mut(slot as usize)?
            .as_any_mut()
            .downcast_mut::<T>()
    }

    /// `Ensure` (`hxx:75-80` / `cxx:191-216`).
    pub fn ensure<T, F>(&mut self, guid: LayerId, factory: F) -> &mut T
    where
        T: Layer + 'static,
        F: FnOnce() -> T,
    {
        if self.find::<T>(guid).is_some() {
            return self.find_mut::<T>(guid).expect("layer present");
        }
        let layer = factory();
        debug_assert_eq!(layer.id(), guid, "Ensure factory ID mismatch");
        self.register_layer_locked(Box::new(layer));
        self.find_mut::<T>(guid).expect("layer just registered")
    }

    /// `FindSlot` (`cxx:220-230`).
    pub fn find_slot(&self, guid: LayerId) -> Option<u32> {
        self.guid_to_slot.get(&guid).copied()
    }

    /// `Layer(slot)` (`cxx:234-242`).
    pub fn layer_at(&self, slot: u32) -> Option<&dyn Layer> {
        self.layers.get(slot as usize).map(|l| l.as_ref())
    }

    pub fn layer_at_mut(&mut self, slot: u32) -> Option<&mut dyn Layer> {
        self.layers.get_mut(slot as usize).map(|l| l.as_mut())
    }

    /// `NbLayers` (`hxx:90-94`).
    pub fn nb_layers(&self) -> u32 {
        self.layers.len() as u32
    }

    /// `HasModificationSubscribers` (`hxx:97-100`).
    pub fn has_modification_subscribers(&self) -> bool {
        self.subscribed_kinds_mask != 0
    }

    /// `SubscribedKindsMask` (`hxx:103-106`).
    pub fn subscribed_kinds_mask(&self) -> i32 {
        self.subscribed_kinds_mask
    }

    /// `HasRefModificationSubscribers` (`hxx:149-152`).
    pub fn has_ref_modification_subscribers(&self) -> bool {
        self.subscribed_ref_kinds_mask != 0
    }

    /// `SubscribedRefKindsMask` (`hxx:155-158`).
    pub fn subscribed_ref_kinds_mask(&self) -> i32 {
        self.subscribed_ref_kinds_mask
    }

    /// Layer iterator (`LayerIterator.hxx`).
    pub fn layer_iter(&self) -> LayerIterator<'_> {
        LayerIterator::new(self)
    }

    /// `DispatchOnNodeRemoved` (`cxx:258-269`).
    pub fn dispatch_on_node_removed(&mut self, node: NodeId) {
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                layer.on_node_removed(node);
            }
        }
    }

    /// `DispatchOnItemRemoved` (`cxx:273-289`).
    pub fn dispatch_on_item_removed(&mut self, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                layer.on_item_removed(item);
            }
        }
    }

    /// `DispatchOnNodeReplaced` (`cxx:293-305`).
    pub fn dispatch_on_node_replaced(&mut self, old_node: NodeId, new_node: NodeId) {
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                layer.on_node_replaced(old_node, new_node);
            }
        }
    }

    /// `DispatchNodeModified` (`cxx:309-330`).
    pub fn dispatch_node_modified(&mut self, node: NodeId) {
        if self.subscribed_kinds_mask == 0 {
            return;
        }
        let kind_bit = kind_bit(node.kind);
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                if (layer.subscribed_kinds() & kind_bit) != 0 {
                    layer.on_node_modified(node);
                }
            }
        }
    }

    /// `DispatchItemModified` (`cxx:334-352`).
    pub fn dispatch_item_modified(&mut self, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        match item.domain() {
            super::item_id::ItemDomain::Node => self.dispatch_node_modified(item.node_id()),
            super::item_id::ItemDomain::Reference => self.dispatch_ref_modified(item.ref_id()),
            super::item_id::ItemDomain::None => {}
        }
    }

    /// `DispatchNodesModified` (`cxx:356-378`).
    pub fn dispatch_nodes_modified(&mut self, modified: &[NodeId], modified_kinds_mask: i32) {
        if self.subscribed_kinds_mask == 0 || modified_kinds_mask == 0 {
            return;
        }
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                if (layer.subscribed_kinds() & modified_kinds_mask) != 0 {
                    layer.on_nodes_modified(modified);
                }
            }
        }
    }

    /// `DispatchOnRefRemoved` (`cxx:495-506`).
    pub fn dispatch_on_ref_removed(&mut self, ref_id: RefId) {
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                layer.on_ref_removed(ref_id);
            }
        }
    }

    /// `DispatchRefModified` (`cxx:510-531`).
    pub fn dispatch_ref_modified(&mut self, ref_id: RefId) {
        if self.subscribed_ref_kinds_mask == 0 {
            return;
        }
        let bit = ref_kind_bit(ref_id.kind);
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                if (layer.subscribed_ref_kinds() & bit) != 0 {
                    layer.on_ref_modified(ref_id);
                }
            }
        }
    }

    /// `DispatchRefsModified` (`cxx:535-557`).
    pub fn dispatch_refs_modified(&mut self, modified: &[RefId], modified_ref_kinds_mask: i32) {
        if self.subscribed_ref_kinds_mask == 0 || modified_ref_kinds_mask == 0 {
            return;
        }
        for slot in 0..self.nb_layers() {
            if let Some(layer) = self.layer_at_mut(slot) {
                if (layer.subscribed_ref_kinds() & modified_ref_kinds_mask) != 0 {
                    layer.on_refs_modified(modified);
                }
            }
        }
    }

    /// `ClearAll` (`cxx:465-476`).
    pub fn clear_all(&mut self) {
        for layer in &mut self.layers {
            layer.clear();
        }
    }

    /// `InvalidateAll` (`cxx:480-491`).
    pub fn invalidate_all(&mut self) {
        for layer in &mut self.layers {
            layer.invalidate_all();
        }
    }

    /// Unregister all (Detach path).
    pub fn clear(&mut self) {
        self.detach_all_locked();
        self.layers.clear();
        self.guid_to_slot.clear();
        self.subscribed_kinds_mask = 0;
        self.subscribed_ref_kinds_mask = 0;
    }

    /// `CopyLayersTo` non-Compact path (`cxx:417-436`) — callers supply a live
    /// `CopyRemap` with distinct source/target graphs.
    pub fn copy_layers_to(&self, copy: &mut CopyRemap<'_>) {
        for layer in &self.layers {
            layer.copy_to(copy);
        }
    }

    /// Detach all layers and clear slots (`cxx:403-407` Compact prelude).
    pub(crate) fn take_detached_layers(&mut self) -> Vec<Box<dyn Layer>> {
        self.detach_all_locked();
        let layers = std::mem::take(&mut self.layers);
        self.guid_to_slot.clear();
        self.subscribed_kinds_mask = 0;
        self.subscribed_ref_kinds_mask = 0;
        layers
    }

    fn register_layer_locked(&mut self, mut layer: Box<dyn Layer>) -> u32 {
        let guid = layer.id();
        if let Some(&slot) = self.guid_to_slot.get(&guid) {
            if let Some(prev) = self.layers.get_mut(slot as usize) {
                prev.on_detached();
            }
            layer.on_attached();
            self.layers[slot as usize] = layer;
            self.recompute_subscribed_kinds_mask();
            return slot;
        }
        let new_slot = self.layers.len() as u32;
        self.subscribed_kinds_mask |= layer.subscribed_kinds();
        self.subscribed_ref_kinds_mask |= layer.subscribed_ref_kinds();
        layer.on_attached();
        self.layers.push(layer);
        self.guid_to_slot.insert(guid, new_slot);
        new_slot
    }

    fn recompute_subscribed_kinds_mask(&mut self) {
        let mut kinds = 0;
        let mut ref_kinds = 0;
        for layer in &self.layers {
            kinds |= layer.subscribed_kinds();
            ref_kinds |= layer.subscribed_ref_kinds();
        }
        self.subscribed_kinds_mask = kinds;
        self.subscribed_ref_kinds_mask = ref_kinds;
    }

    fn detach_all_locked(&mut self) {
        for layer in &mut self.layers {
            layer.on_detached();
        }
    }
}
