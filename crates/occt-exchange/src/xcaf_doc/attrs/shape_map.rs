//! `XCAFDoc_ShapeMapTool` (`XCAFDoc_ShapeMapTool.cxx`).
//!
//! Stores the sub-shape index map a label's NamedShape owns. Full
//! `TopTools_IndexedMapOfShape` dump is reduced to shape ids.

use occt_topo::shape::TopoShape;

/// Sub-shape map attached to a shape label (`SetShape` path).
#[derive(Debug, Clone, Default)]
pub struct ShapeMapTool {
    pub shape_ids: Vec<u64>,
}

impl ShapeMapTool {
    pub fn set_shape(&mut self, shape: &TopoShape) {
        self.shape_ids.clear();
        self.shape_ids.push(shape.shape_id());
        // UNPORTED: recursive TopExp::MapShapes into IndexedMap
        // (`XCAFDoc_ShapeMapTool.cxx` SetShape body) — needs full explorer;
        // callers that need sub-shape bind use ShapeTool::my_sub_shapes instead.
    }

    pub fn extent(&self) -> usize {
        self.shape_ids.len()
    }
}
