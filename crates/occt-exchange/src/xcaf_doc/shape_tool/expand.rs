//! ShapeTool Expand / makeSubShape (`XCAFDoc_ShapeTool.cxx:1986-2134`).

use occt_core::toploc::TopLocLocation;
use occt_topo::abs::ShapeType;
use occt_topo::iterator::cumulated_children;
use occt_topo::shape::TopoShape;

use super::super::label::XcafDocument;
use super::ShapeTool;

impl ShapeTool {
    /// `Expand` (`cxx:1986-2062`): convert a compound / compsolid / shell / wire
    /// simple shape into an assembly of referenced parts.
    pub fn expand(&mut self, doc: &mut XcafDocument, shape_l: usize) -> bool {
        if self.is_assembly(doc, shape_l) {
            return false;
        }
        let Some(shape) = self.get_shape(doc, shape_l) else {
            return false;
        };
        let shape_type = shape.shape_type();
        let is_expanded_type = matches!(
            shape_type,
            ShapeType::Compound | ShapeType::CompSolid | ShapeType::Shell | ShapeType::Wire
        );
        if !is_expanded_type {
            return false;
        }

        for child_shape in cumulated_children(&shape) {
            let mut child = self.find_sub_shape(doc, shape_l, &child_shape);
            let child_name = child.and_then(|c| doc.name(c).map(|s| s.to_string()));

            if child.is_none() {
                if let Ok((c, _)) = self.add_sub_shape(doc, shape_l, child_shape.clone()) {
                    child = Some(c);
                }
            }

            let located_identity = child_shape.located(&TopLocLocation::identity());
            let mut part = self.find_shape(doc, &located_identity, true);
            if part.is_none() {
                part = self.add_shape(doc, located_identity.clone(), false, false);
            }
            // Add shape manually when an already-existed subshape was found
            // instead of a new top-level part (`cxx:2032-2040`).
            if let Some(p) = part {
                if !self.is_top_level(doc, p) {
                    if let Some(referred) = self.get_referred_shape(doc, p) {
                        part = Some(referred);
                    } else {
                        let new_part = doc.new_child(self.base);
                        self.set_shape(doc, new_part, located_identity.clone());
                        part = Some(new_part);
                    }
                }
            }

            if let Some(p) = part {
                if let Some(name) = child_name {
                    doc.set_name(p, name);
                } else if Self::auto_naming() {
                    doc.set_name(p, format!("{:?}", child_shape.shape_type()));
                }
                if let Some(c) = child {
                    self.make_reference(doc, c, p, child_shape.location().clone());
                    self.make_sub_shape(doc, shape_l, p, &child_shape, child_shape.location());
                }
            }
        }

        Self::mark_assembly(doc, shape_l);
        if Self::auto_naming() {
            doc.set_name(shape_l, "ASSEMBLY");
        }
        true
    }

    /// `makeSubShape` (`cxx:2066-2134`).
    pub fn make_sub_shape(
        &mut self,
        doc: &mut XcafDocument,
        main_shape_l: usize,
        part: usize,
        shape: &TopoShape,
        loc: &TopLocLocation,
    ) {
        let is_compound_part = self
            .get_shape(doc, part)
            .map(|s| s.shape_type() == ShapeType::Compound)
            .unwrap_or(false);
        let is_assembly = self.is_assembly(doc, part);

        for child_shape in cumulated_children(shape) {
            let child_label = self.find_sub_shape(doc, main_shape_l, &child_shape);
            if let Some(child_l) = child_label {
                if is_assembly {
                    if let Some(l) = doc.get_mut(child_l) {
                        l.forget_all();
                    }
                    self.make_sub_shape(doc, main_shape_l, part, &child_shape, loc);
                    continue;
                }
                let child_name = doc.name(child_l).map(|s| s.to_string());
                let mut sub_loc = child_shape.location().clone();
                if is_compound_part {
                    sub_loc = loc.inverted().multiplied(&sub_loc);
                }
                let located = child_shape.located(&sub_loc);
                let mut added = self.add_sub_shape(doc, part, located).ok();
                if added.is_none() {
                    let identity = child_shape.located(&TopLocLocation::identity());
                    added = self.add_sub_shape(doc, part, identity).ok();
                }
                if let Some((sub_l, is_new)) = added {
                    if is_new {
                        // `isNewSubL` true path (`cxx:2108-2124`).
                        if let Some(name) = child_name {
                            doc.set_name(sub_l, name);
                        } else if Self::auto_naming() {
                            doc.set_name(sub_l, format!("{:?}", child_shape.shape_type()));
                        }
                        self.make_reference(doc, sub_l, child_l, child_shape.location().clone());
                    } else if let Some(l) = doc.get_mut(child_l) {
                        l.forget_all();
                    }
                } else if let Some(l) = doc.get_mut(child_l) {
                    l.forget_all();
                }
            }
            self.make_sub_shape(doc, main_shape_l, part, &child_shape, loc);
        }
    }
}
