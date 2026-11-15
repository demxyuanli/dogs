//! ShapeTool assembly components / update (`XCAFDoc_ShapeTool.cxx:954-1040`, `:2137-2270`).

use std::collections::{HashMap, HashSet};

use occt_core::toploc::TopLocLocation;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shape_map_key;

use super::super::label::{LabelId, XcafDocument};
use super::ShapeTool;

impl ShapeTool {
    /// `AddComponent(assembly, compL, Loc)` (`cxx:954-990`).
    pub fn add_component_label(
        &mut self,
        doc: &mut XcafDocument,
        assembly: usize,
        comp_l: usize,
        loc: TopLocLocation,
    ) -> LabelId {
        if !self.is_assembly(doc, assembly) {
            if self.is_simple_shape(doc, assembly) {
                Self::mark_assembly(doc, assembly);
            } else {
                return None;
            }
        }
        let lab = doc.new_child(assembly);
        self.make_reference(doc, lab, comp_l, loc);
        if let Some(shape) = self.get_shape(doc, lab) {
            if self.lookup_shape(&shape).is_none() {
                self.bind_shape(&shape, lab);
            }
        }
        Some(lab)
    }

    /// `AddComponent(assembly, comp, expand)` (`cxx:994-1007`).
    pub fn add_component_shape(
        &mut self,
        doc: &mut XcafDocument,
        assembly: usize,
        comp: TopoShape,
        expand: bool,
    ) -> LabelId {
        let mut s0 = comp.clone();
        s0.set_location(&TopLocLocation::identity());
        let comp_l = self.add_shape(doc, s0, expand, true)?;
        self.add_component_label(doc, assembly, comp_l, comp.location().clone())
    }

    /// `RemoveComponent` (`cxx:1011-1017`).
    pub fn remove_component(&mut self, doc: &mut XcafDocument, comp: usize) {
        if self.is_component(doc, comp) {
            if let Some(l) = doc.get_mut(comp) {
                l.forget_all();
            }
        }
    }

    /// `UpdateAssemblies` (`cxx:1021-1040`).
    pub fn update_assemblies(&mut self, doc: &mut XcafDocument) {
        let roots = self.get_free_shapes(doc);
        let mut updated = HashSet::new();
        for root in roots {
            let item = self.get_referred_shape(doc, root).unwrap_or(root);
            let _ = self.update_component(doc, item, &mut updated);
        }
    }

    /// `updateComponent` (`cxx:2137-2270`) — rebuild assembly compound when modified
    /// via `BRep_Builder::MakeCompound` + `Add` of each component shape.
    pub fn update_component(
        &mut self,
        doc: &mut XcafDocument,
        item: usize,
        updated: &mut HashSet<usize>,
    ) -> Option<TopoShape> {
        if !self.is_assembly(doc, item) {
            return self.get_shape(doc, item);
        }
        if updated.contains(&item) {
            return self.get_shape(doc, item);
        }

        let current = self.get_shape(doc, item);
        let comps = self.get_components(doc, item, false);

        let mut is_modified = false;
        let num_topo = current
            .as_ref()
            .map(|s| s.tshape.read().map(|t| t.nb_children()).unwrap_or(0))
            .unwrap_or(0);
        if num_topo != comps.len() {
            is_modified = true;
        }

        let mut current_map: HashMap<_, ()> = HashMap::new();
        let mut component_shapes: Vec<TopoShape> = Vec::with_capacity(comps.len());

        for comp in comps {
            let referred = self.get_referred_shape(doc, comp);
            let mut component_shape = self.get_shape(doc, comp);
            let component_loc = component_shape
                .as_ref()
                .map(|s| s.location().clone())
                .unwrap_or_else(TopLocLocation::identity);

            if let Some(ref_lab) = referred {
                if self.is_assembly(doc, ref_lab) {
                    if let Some(mut updated_shape) =
                        self.update_component(doc, ref_lab, updated)
                    {
                        // Recursive assembly was rebuilt (`cxx:2200-2204`).
                        is_modified = true;
                        updated_shape.set_location(&component_loc);
                        component_shape = Some(updated_shape);
                    }
                } else if !is_modified {
                    if let Some(ref cs) = component_shape {
                        if current_map.is_empty() {
                            if let Some(ref cur) = current {
                                if let Ok(t) = cur.tshape.read() {
                                    for child in &t.children {
                                        current_map.insert(shape_map_key(child), ());
                                    }
                                }
                            }
                        }
                        if !current_map.contains_key(&shape_map_key(cs)) {
                            is_modified = true;
                        }
                    }
                }
            } else if !is_modified {
                if let Some(ref cs) = component_shape {
                    if current_map.is_empty() {
                        if let Some(ref cur) = current {
                            if let Ok(t) = cur.tshape.read() {
                                for child in &t.children {
                                    current_map.insert(shape_map_key(child), ());
                                }
                            }
                        }
                    }
                    if !current_map.contains_key(&shape_map_key(cs)) {
                        is_modified = true;
                    }
                }
            }

            if let Some(s) = component_shape {
                component_shapes.push(s);
            }
        }

        if is_modified {
            let compound = TopoBuilder::new().make_compound_of(&component_shapes).0;
            if let Some(l) = doc.get_mut(item) {
                l.shape = Some(compound.clone());
            }
            updated.insert(item);
            Some(compound)
        } else {
            current
        }
    }
}
