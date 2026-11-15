//! `ShapeUpgrade_RemoveInternalWires` (`ShapeUpgrade_RemoveInternalWires.cxx`, ~280).

use std::collections::HashMap;

use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::shape::{Face, TopoShape, Wire};
use crate::shape_analysis::{contour_area, outer_wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2,
    SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{is_seam, ReShape, SharedReShape};
use crate::topo_tools::{
    edges_of_wire, explorer_shapes, faces_of, is_same, map_shapes_and_ancestors, shape_map_key,
    wires_of_face, ShapeMapKey,
};

use super::tool::ShapeUpgradeTool;

/// `ShapeUpgrade_RemoveInternalWires`.
pub struct RemoveInternalWires {
    tool: ShapeUpgradeTool,
    shape: Option<TopoShape>,
    result: Option<TopoShape>,
    min_area: f64,
    remove_faces_mode: bool,
    status: i32,
    edge_faces: HashMap<ShapeMapKey, Vec<TopoShape>>,
    remove_edges: HashMap<ShapeMapKey, Vec<TopoShape>>,
    remove_wires: Vec<TopoShape>,
    removed_faces: Vec<TopoShape>,
}

impl Default for RemoveInternalWires {
    fn default() -> Self {
        Self::new()
    }
}

impl RemoveInternalWires {
    /// `ShapeUpgrade_RemoveInternalWires()` (`cxx:38-45`).
    pub fn new() -> Self {
        let mut s = Self {
            tool: ShapeUpgradeTool::new(),
            shape: None,
            result: None,
            min_area: 0.0,
            remove_faces_mode: true,
            status: SHAPEEXTEND_OK,
            edge_faces: HashMap::new(),
            remove_edges: HashMap::new(),
            remove_wires: Vec::new(),
            removed_faces: Vec::new(),
        };
        s.tool.set_context(SharedReShape::new());
        s
    }

    /// `ShapeUpgrade_RemoveInternalWires(theShape)` (`cxx:49-54`).
    pub fn with_shape(shape: &TopoShape) -> Self {
        let mut s = Self::new();
        s.init(shape);
        s
    }

    /// `Init` (`cxx:58-66`).
    pub fn init(&mut self, shape: &TopoShape) {
        self.shape = Some(shape.clone());
        let _ = self.tool.context_mut().apply(shape);
        self.edge_faces = map_shapes_and_ancestors(shape, ShapeType::Edge, ShapeType::Face);
        self.status = SHAPEEXTEND_OK;
        self.min_area = 0.0;
        self.remove_faces_mode = true;
    }

    pub fn set_min_area(&mut self, area: f64) {
        self.min_area = area;
    }

    pub fn min_area(&self) -> f64 {
        self.min_area
    }

    pub fn set_remove_faces_mode(&mut self, mode: bool) {
        self.remove_faces_mode = mode;
    }

    pub fn remove_faces_mode(&self) -> bool {
        self.remove_faces_mode
    }

    pub fn result(&self) -> Option<&TopoShape> {
        self.result.as_ref()
    }

    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }

    pub fn removed_wires(&self) -> &[TopoShape] {
        &self.remove_wires
    }

    pub fn removed_faces(&self) -> &[TopoShape] {
        &self.removed_faces
    }

    /// `Perform()` (`cxx:70-91`).
    pub fn perform(&mut self) -> bool {
        self.clear();
        let Some(shape) = self.shape.clone() else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        for face in faces_of(&shape) {
            self.remove_small_wire(&face.0, None);
        }
        if self.remove_faces_mode {
            self.remove_small_faces();
        }
        self.result = Some(self.tool.context_mut().apply(&shape));
        self.status(SHAPEEXTEND_DONE1) || self.status(SHAPEEXTEND_DONE2)
    }

    /// `Perform(theSeqShapes)` (`cxx:95-137`).
    pub fn perform_seq(&mut self, seq: &[TopoShape]) -> bool {
        let Some(shape) = self.shape.clone() else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        self.clear();
        let mut wire_faces: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
        for s in seq {
            match s.shape_type() {
                ShapeType::Face => {
                    self.remove_small_wire(s, None);
                }
                ShapeType::Wire => {
                    if wire_faces.is_empty() {
                        wire_faces =
                            map_shapes_and_ancestors(&shape, ShapeType::Wire, ShapeType::Face);
                    }
                    if let Some(faces) = wire_faces.get(&shape_map_key(s)) {
                        for f in faces {
                            self.remove_small_wire(f, Some(s));
                        }
                    }
                }
                _ => {}
            }
        }
        if self.remove_faces_mode {
            self.remove_small_faces();
        }
        self.result = Some(self.tool.context_mut().apply(&shape));
        self.status(SHAPEEXTEND_DONE1) || self.status(SHAPEEXTEND_DONE2)
    }

    /// `removeSmallWire` (`cxx:141-187`).
    fn remove_small_wire(&mut self, the_face: &TopoShape, the_wire: Option<&TopoShape>) {
        let Some(face) = Face::wrap(the_face.clone()) else {
            return;
        };
        let Some(an_out_w) = outer_wire(&face) else {
            return;
        };
        for w in wires_of_face(&face) {
            if is_same(&w.0, &an_out_w.0) {
                continue;
            }
            if let Some(filter) = the_wire {
                if !is_same(&w.0, filter) {
                    continue;
                }
            }
            let area = contour_area(&w);
            if area < self.min_area - CONFUSION {
                self.tool.context().remove(&w.0);
                self.remove_wires.push(w.0.clone());
                self.status |= SHAPEEXTEND_DONE1;
                if !self.remove_faces_mode {
                    continue;
                }
                for e in edges_of_wire(&w) {
                    let key = shape_map_key(&e.0);
                    self.remove_edges
                        .entry(key)
                        .or_default()
                        .push(face.0.clone());
                }
            }
        }
    }

    /// `removeSmallFaces` (`cxx:191-296`).
    fn remove_small_faces(&mut self) {
        let remove_wires = self.remove_wires.clone();
        for a_wire in &remove_wires {
            let Some(wire) = Wire::wrap(a_wire.clone()) else {
                continue;
            };
            let mut face_candidates: Vec<TopoShape> = Vec::new();
            for a_edge in edges_of_wire(&wire) {
                let key = shape_map_key(&a_edge.0);
                let Some(lface1) = self.edge_faces.get(&key).cloned() else {
                    self.status |= SHAPEEXTEND_FAIL2;
                    continue;
                };
                let Some(lface2) = self.remove_edges.get(&key).cloned() else {
                    continue;
                };
                for f1 in &lface1 {
                    let a_f = self.tool.context_mut().apply(f1);
                    if a_f.is_null() {
                        continue;
                    }
                    let mut is_find = false;
                    for f2 in &lface2 {
                        let a_f2 = self.tool.context_mut().apply(f2);
                        if is_same(&a_f, &a_f2) {
                            is_find = true;
                            break;
                        }
                    }
                    if !is_find {
                        let Some(face) = Face::wrap(a_f.clone()) else {
                            continue;
                        };
                        let Some(wout) = outer_wire(&face) else {
                            continue;
                        };
                        let is_outer = edges_of_wire(&wout)
                            .iter()
                            .any(|e| is_same(&e.0, &a_edge.0));
                        if is_outer
                            && !face_candidates.iter().any(|c| is_same(c, &a_f))
                        {
                            face_candidates.push(a_f);
                        }
                    }
                }
            }

            for a_f in &face_candidates {
                let Some(face) = Face::wrap(a_f.clone()) else {
                    continue;
                };
                let Some(an_out_w) = outer_wire(&face) else {
                    continue;
                };
                // `asewd = new ShapeExtend_WireData(anOutW)` (`cxx:255`).
                let edges = edges_of_wire(&an_out_w);
                let mut nb_not_removed = 0;
                // `for (n = 1; n <= nbE; n++)` (`cxx:256-282`).
                for (idx, e) in edges.iter().enumerate() {
                    let n = (idx + 1) as i32;
                    // `if (asewd->IsSeam(n)) continue;` (`cxx:260-263`).
                    if is_seam(&edges, n) {
                        continue;
                    }
                    if !self.remove_edges.contains_key(&shape_map_key(&e.0)) {
                        if let Some(lface3) = self.edge_faces.get(&shape_map_key(&e.0)) {
                            for f2 in lface3 {
                                let a_f2 = self.tool.context_mut().apply(f2);
                                if a_f2.is_null() {
                                    continue;
                                }
                                if !is_same(a_f, &a_f2)
                                    && !face_candidates.iter().any(|c| is_same(c, &a_f2))
                                {
                                    nb_not_removed += 1;
                                }
                            }
                        }
                    }
                }
                if nb_not_removed == 0 {
                    self.tool.context().remove(a_f);
                    self.removed_faces.push(a_f.clone());
                }
            }
        }
        if !self.removed_faces.is_empty() {
            self.status |= SHAPEEXTEND_DONE2;
        }
    }

    /// `Clear` (`cxx:300-306`).
    fn clear(&mut self) {
        self.remove_edges.clear();
        self.removed_faces.clear();
        self.remove_wires.clear();
        self.status = SHAPEEXTEND_OK;
    }
}
