//! Finder / Mapper keys (`Transfer_Finder`, `TransientMapper`, `ShapeMapper`,
//! `FindHasher`, `DataInfo`, `MapContainer`).

use std::any::Any;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::{Arc, RwLock};

use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;

/// Shared finder handle.
pub type FinderHandle = Arc<dyn Finder>;

/// `Transfer_Finder` — map key for FinderProcess.
pub trait Finder: Send + Sync {
    fn type_name(&self) -> &str;
    fn as_any(&self) -> &dyn Any;
    fn equates(&self, other: &dyn Finder) -> bool;
    fn get_hash_code(&self) -> usize {
        0
    }
    fn value_type_name(&self) -> &str {
        self.type_name()
    }
    fn has_attribute(&self, _name: &str) -> bool {
        false
    }
    fn set_attribute(&self, _name: &str, _val: Arc<dyn Any + Send + Sync>) {}
    fn attribute(&self, _name: &str) -> Option<Arc<dyn Any + Send + Sync>> {
        None
    }
}

/// Attribute bag shared by Finder subclasses.
#[derive(Default)]
struct AttrBag {
    map: RwLock<HashMap<String, Arc<dyn Any + Send + Sync>>>,
}

impl AttrBag {
    fn set(&self, name: &str, val: Arc<dyn Any + Send + Sync>) {
        if let Ok(mut m) = self.map.write() {
            m.insert(name.to_string(), val);
        }
    }
    fn get(&self, name: &str) -> Option<Arc<dyn Any + Send + Sync>> {
        self.map.read().ok().and_then(|m| m.get(name).cloned())
    }
    fn has(&self, name: &str) -> bool {
        self.map.read().map(|m| m.contains_key(name)).unwrap_or(false)
    }
    fn remove(&self, name: &str) -> bool {
        self.map
            .write()
            .map(|mut m| m.remove(name).is_some())
            .unwrap_or(false)
    }
}

/// `Transfer_FindHasher`.
pub struct FindHasher;

impl FindHasher {
    pub fn hash(finder: &dyn Finder) -> usize {
        finder.get_hash_code()
    }
    pub fn eq(a: &dyn Finder, b: &dyn Finder) -> bool {
        a.equates(b)
    }
}

/// Wrapper for HashMap keyed by Finder.
#[derive(Clone)]
pub struct FinderKey(pub FinderHandle);

impl PartialEq for FinderKey {
    fn eq(&self, other: &Self) -> bool {
        self.0.equates(other.0.as_ref())
    }
}
impl Eq for FinderKey {}
impl Hash for FinderKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.get_hash_code().hash(state);
    }
}

/// `Transfer_DataInfo`.
pub struct DataInfo;

impl DataInfo {
    pub fn type_name(ent: EntityId) -> String {
        format!("Entity#{ent}")
    }
}

/// `Transfer_MapContainer`.
#[derive(Default)]
pub struct MapContainer {
    map: RwLock<HashMap<EntityId, EntityId>>,
}

impl MapContainer {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn set_map_objects(&self, map: HashMap<EntityId, EntityId>) {
        if let Ok(mut m) = self.map.write() {
            *m = map;
        }
    }
    pub fn get_map_objects(&self) -> HashMap<EntityId, EntityId> {
        self.map.read().map(|m| m.clone()).unwrap_or_default()
    }
}

/// `Transfer_TransientMapper`.
pub struct TransientMapper {
    pub ent: EntityId,
    hash: usize,
    attrs: AttrBag,
}

impl std::fmt::Debug for TransientMapper {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TransientMapper")
            .field("ent", &self.ent)
            .field("hash", &self.hash)
            .finish()
    }
}

impl TransientMapper {
    pub fn new(ent: EntityId) -> Arc<Self> {
        Arc::new(Self {
            ent,
            hash: ent as usize,
            attrs: AttrBag::default(),
        })
    }

    pub fn value(&self) -> EntityId {
        self.ent
    }
}

impl Finder for TransientMapper {
    fn type_name(&self) -> &str {
        "TransientMapper"
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn equates(&self, other: &dyn Finder) -> bool {
        other
            .as_any()
            .downcast_ref::<TransientMapper>()
            .map(|o| o.ent == self.ent)
            .unwrap_or(false)
    }
    fn get_hash_code(&self) -> usize {
        self.hash
    }
    fn value_type_name(&self) -> &str {
        "Standard_Transient"
    }
    fn has_attribute(&self, name: &str) -> bool {
        self.attrs.has(name)
    }
    fn set_attribute(&self, name: &str, val: Arc<dyn Any + Send + Sync>) {
        self.attrs.set(name, val);
    }
    fn attribute(&self, name: &str) -> Option<Arc<dyn Any + Send + Sync>> {
        self.attrs.get(name)
    }
}

/// `TransferBRep_ShapeMapper` — wraps a shape for write transfer.
pub struct ShapeMapper {
    pub shape: TopoShape,
    hash: usize,
    attrs: AttrBag,
}

impl ShapeMapper {
    pub fn new(shape: TopoShape) -> Arc<Self> {
        let hash = shape.shape_addr();
        Arc::new(Self {
            shape,
            hash,
            attrs: AttrBag::default(),
        })
    }

    pub fn value(&self) -> &TopoShape {
        &self.shape
    }
}

impl Finder for ShapeMapper {
    fn type_name(&self) -> &str {
        "ShapeMapper"
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn equates(&self, other: &dyn Finder) -> bool {
        other
            .as_any()
            .downcast_ref::<ShapeMapper>()
            .map(|o| o.shape.same_tshape(&self.shape))
            .unwrap_or(false)
    }
    fn get_hash_code(&self) -> usize {
        self.hash
    }
    fn value_type_name(&self) -> &str {
        "TopoDS_Shape"
    }
    fn has_attribute(&self, name: &str) -> bool {
        self.attrs.has(name)
    }
    fn set_attribute(&self, name: &str, val: Arc<dyn Any + Send + Sync>) {
        self.attrs.set(name, val);
    }
    fn attribute(&self, name: &str) -> Option<Arc<dyn Any + Send + Sync>> {
        self.attrs.get(name)
    }
}
