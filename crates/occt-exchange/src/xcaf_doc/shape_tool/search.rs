//! ShapeTool search / find (`XCAFDoc_ShapeTool.cxx:134-319`, `:1058-1227`).

use occt_core::toploc::TopLocLocation;
use occt_topo::shape::TopoShape;

use super::super::label::{LabelId, XcafDocument};
use super::ShapeTool;

impl ShapeTool {
    /// `SearchUsingMap` (`cxx:134-196`).
    pub fn search_using_map(
        &mut self,
        doc: &mut XcafDocument,
        shape: &TopoShape,
        find_without_loc: bool,
        find_sub_shape: bool,
    ) -> LabelId {
        if let Some(l) = self.lookup_shape(shape) {
            return Some(l);
        }
        let mut s0 = shape.clone();
        if !s0.location().is_identity() {
            s0.set_location(&TopLocLocation::identity());
        }
        if let Some(l1) = self.lookup_shape(&s0) {
            let users = self.get_users(doc, l1, true);
            for u in users {
                if let Some(c) = self.get_shape(doc, u) {
                    if c.same_tshape(shape) {
                        return Some(u);
                    }
                }
            }
            if find_without_loc {
                return Some(l1);
            }
        }
        if self.has_simple_shapes {
            if let Some(&l) = self.simple_shapes.get(&shape.shape_id()) {
                return Some(l);
            }
            if let Some(&l) = self.simple_shapes.get(&s0.shape_id()) {
                return Some(l);
            }
        }
        if !find_sub_shape {
            return None;
        }
        let main = self.find_main_shape_using_map(shape)?;
        self.add_sub_shape(doc, main, shape.clone())
            .ok()
            .map(|(lab, _)| lab)
    }

    /// `Search` (`cxx:200-259`).
    pub fn search(
        &mut self,
        doc: &mut XcafDocument,
        shape: &TopoShape,
        find_instance: bool,
        find_component: bool,
        find_sub_shape: bool,
    ) -> LabelId {
        let is_located = !shape.location().is_identity();
        if is_located {
            if find_instance {
                if let Some(l) = self.find_shape(doc, shape, true) {
                    return Some(l);
                }
            }
            if find_component {
                for ass in self.get_shapes(doc) {
                    if !self.is_assembly(doc, ass) {
                        continue;
                    }
                    for comp in self.get_components(doc, ass, false) {
                        if let Some(c) = self.get_shape(doc, comp) {
                            if c.same_tshape(shape) {
                                return Some(comp);
                            }
                        }
                    }
                }
            }
        }
        if let Some(l) = self.find_shape(doc, shape, false) {
            return Some(l);
        }
        if !find_sub_shape {
            return None;
        }
        let main = self.find_main_shape(doc, shape)?;
        self.add_sub_shape(doc, main, shape.clone())
            .ok()
            .map(|(lab, _)| lab)
    }

    /// `FindShape` (`cxx:263-307`).
    pub fn find_shape(&self, doc: &XcafDocument, shape: &TopoShape, find_instance: bool) -> LabelId {
        let mut s0 = shape.clone();
        if !find_instance {
            s0.set_location(&TopLocLocation::identity());
        }
        if let Some(l) = self.lookup_shape(&s0) {
            if self.is_top_level(doc, l) {
                return Some(l);
            }
        }
        // Manual walk of NamedShape children of the shapes label (`cxx:292-303`).
        let Some(base) = doc.get(self.base) else {
            return None;
        };
        for &c in &base.children {
            if let Some(ns) = doc.get(c).and_then(|l| l.shape.as_ref()) {
                if ns.same_tshape(&s0) {
                    return Some(c);
                }
            }
        }
        None
    }

    /// `FindMainShapeUsingMap` (`cxx:1193-1205`).
    pub fn find_main_shape_using_map(&self, sub: &TopoShape) -> LabelId {
        self.sub_shapes.get(&sub.shape_id()).copied()
    }

    /// `FindMainShape` (`cxx:1209-1224`).
    pub fn find_main_shape(&self, doc: &XcafDocument, sub: &TopoShape) -> LabelId {
        if let Some(l) = self.find_main_shape_using_map(sub) {
            return Some(l);
        }
        for lab in self.get_shapes(doc) {
            if self.is_top_level(doc, lab) && self.is_simple_shape(doc, lab) {
                if self.is_sub_shape_of(doc, lab, sub) {
                    return Some(lab);
                }
            }
        }
        None
    }

    /// `IsSubShape(shapeL, sub)` (`cxx:1058-1073`).
    pub fn is_sub_shape_of(&self, doc: &XcafDocument, shape_l: usize, sub: &TopoShape) -> bool {
        if let Some(map) = doc.get(shape_l).and_then(|l| l.shape_map.as_ref()) {
            return map.is_sub_shape(sub);
        }
        let Some(main) = self.get_shape(doc, shape_l) else {
            return false;
        };
        let mut map = super::super::attrs::shape_map::ShapeMapTool::new();
        map.set_shape(&main);
        map.is_sub_shape(sub)
    }

    /// `FindSubShape` (`cxx:1077-1125`).
    pub fn find_sub_shape(
        &self,
        doc: &XcafDocument,
        shape_l: usize,
        sub: &TopoShape,
    ) -> LabelId {
        let Some(l) = doc.get(shape_l) else {
            return None;
        };
        for &c in &l.children {
            if let Some(s) = doc.get(c).and_then(|x| x.shape.as_ref()) {
                if s.same_tshape(sub) {
                    return Some(c);
                }
            }
        }
        None
    }

    /// `GetSubShapes` (`cxx:1227-1240`).
    pub fn get_sub_shapes(&self, doc: &XcafDocument, lab: usize) -> Vec<usize> {
        let Some(l) = doc.get(lab) else {
            return Vec::new();
        };
        l.children
            .iter()
            .copied()
            .filter(|&c| self.is_sub_shape_label(doc, c))
            .collect()
    }

    /// `ComputeShapes` (`cxx:705-720`).
    pub fn compute_shapes(&mut self, doc: &XcafDocument, lab: usize) {
        let children: Vec<usize> = doc.get(lab).map(|l| l.children.clone()).unwrap_or_default();
        for c in children {
            if let Some(s) = self.get_shape(doc, c) {
                self.simple_shapes
                    .entry(s.shape_id())
                    .or_insert(c);
            }
            self.compute_shapes(doc, c);
        }
    }

    /// `ComputeSimpleShapes` (`cxx:725-729`).
    pub fn compute_simple_shapes(&mut self, doc: &XcafDocument) {
        self.compute_shapes(doc, self.base);
        self.has_simple_shapes = true;
    }
}
