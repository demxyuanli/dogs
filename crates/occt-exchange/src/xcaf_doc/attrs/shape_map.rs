//! `XCAFDoc_ShapeMapTool` (`XCAFDoc_ShapeMapTool.cxx`).
//!
//! Stores the sub-shape index map a label's NamedShape owns
//! (`TopTools_IndexedMapOfShape` via `TopExp`-style child walk).

use std::collections::HashMap;

use occt_topo::iterator::cumulated_children;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

/// Sub-shape map attached to a shape label (`SetShape` path).
#[derive(Debug, Clone, Default)]
pub struct ShapeMapTool {
    /// Insertion-ordered map entries (`NCollection_IndexedMap`, 1-based).
    shapes: Vec<TopoShape>,
    index: HashMap<ShapeMapKey, usize>,
}

impl ShapeMapTool {
    pub fn new() -> Self {
        Self::default()
    }

    /// `IsSubShape` (`cxx:82-85`).
    pub fn is_sub_shape(&self, sub: &TopoShape) -> bool {
        self.index.contains_key(&shape_map_key(sub))
    }

    /// Recursive `AddSubShape` (`cxx:89-97`).
    fn add_sub_shape(map: &mut Self, s: &TopoShape) {
        let key = shape_map_key(s);
        if let std::collections::hash_map::Entry::Vacant(e) = map.index.entry(key) {
            map.shapes.push(s.clone());
            e.insert(map.shapes.len() - 1);
        }
        for child in cumulated_children(s) {
            Self::add_sub_shape(map, &child);
        }
    }

    /// `SetShape` (`cxx:101-108`): clear, then map every direct child recursively.
    /// The root itself is not inserted (matches `TopoDS_Iterator` over `S` only).
    pub fn set_shape(&mut self, shape: &TopoShape) {
        self.shapes.clear();
        self.index.clear();
        for child in cumulated_children(shape) {
            Self::add_sub_shape(self, &child);
        }
    }

    /// `GetMap().Extent()` (`cxx:112-116`).
    pub fn extent(&self) -> usize {
        self.shapes.len()
    }

    /// `FindKey(i)` / `operator()(i)`, 1-based.
    pub fn find_key(&self, i: usize) -> Option<&TopoShape> {
        self.shapes.get(i.checked_sub(1)?)
    }

    /// Iterate mapped shapes in insertion order.
    pub fn iter(&self) -> impl Iterator<Item = &TopoShape> {
        self.shapes.iter()
    }

    pub fn shape_ids(&self) -> Vec<u64> {
        self.shapes.iter().map(|s| s.shape_id()).collect()
    }
}
