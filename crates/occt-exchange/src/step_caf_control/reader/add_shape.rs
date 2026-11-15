//! `STEPCAFControl_Reader::AddShape` (`STEPCAFControl_Reader.cxx:831-956`).

use std::collections::{HashMap, HashSet};

use occt_core::toploc::TopLocLocation;
use occt_topo::abs::ShapeType;
use occt_topo::iterator::cumulated_children;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use crate::xcaf_doc::{ShapeTool, XcafDocument};

use super::CafReader;

/// Product-definition key used in place of `Handle(StepBasic_ProductDefinition)`.
pub type ProductDefId = usize;

impl CafReader {
    /// `AddShape` (`cxx:831-956`).
    pub fn add_shape(
        &mut self,
        s: &TopoShape,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        new_shapes_map: &HashSet<ShapeMapKey>,
        shape_pd_map: &HashMap<ShapeMapKey, ProductDefId>,
        pd_file_map: &HashMap<ProductDefId, String>,
    ) -> Option<usize> {
        let key = shape_map_key(s);
        if let Some(&lab) = self.shape_map.get(&key) {
            return Some(lab);
        }

        // Located instance (`cxx:848-857`).
        if !s.location().is_identity() {
            let mut s0 = s.clone();
            s0.set_location(&TopLocLocation::identity());
            let _ = self.add_shape(&s0, doc, s_tool, new_shapes_map, shape_pd_map, pd_file_map);
            let lab = s_tool.add_shape(doc, s.clone(), false, true)?;
            self.shape_map.insert(key, lab);
            return Some(lab);
        }

        // Non-compound (`cxx:860-865`).
        if s.shape_type() != ShapeType::Compound {
            let lab = s_tool.add_shape(doc, s.clone(), false, true)?;
            self.shape_map.insert(key, lab);
            return Some(lab);
        }

        // Assembly detection (`cxx:868-880`).
        let mut is_assembly = false;
        let mut nb_components = 0usize;
        for child in cumulated_children(s) {
            nb_components += 1;
            let mut sub0 = child.clone();
            sub0.set_location(&TopLocLocation::identity());
            if new_shapes_map.contains(&shape_map_key(&sub0)) {
                is_assembly = true;
                break;
            }
        }

        // External refs associated with this shape (`cxx:885-915`).
        let mut shas: Vec<String> = Vec::new();
        if let Some(&pd) = shape_pd_map.get(&key) {
            if let Some(name) = pd_file_map.get(&pd) {
                shas.push(name.clone());
                // If an extern file already transferred a label and this shape
                // has no components, reuse that label (`cxx:894-901`).
                if nb_components == 0 {
                    if let Some(ef) = self.files.get(name) {
                        if let Some(lab) = ef.label {
                            if let Some(l) = doc.get_mut(lab) {
                                l.extern_refs = shas.clone();
                                l.is_extern_ref = true;
                            }
                            self.shape_map.insert(key, lab);
                            return Some(lab);
                        }
                    }
                }
            }
        }

        // Compound as a whole (`cxx:918-927`).
        if !is_assembly {
            let lab = s_tool.add_shape(doc, s.clone(), false, true)?;
            if !shas.is_empty() {
                if let Some(l) = doc.get_mut(lab) {
                    l.extern_refs = shas.clone();
                }
            }
            self.shape_map.insert(key, lab);
            return Some(lab);
        }

        // Assembly component-by-component (`cxx:930-955`).
        let lab = s_tool.new_shape(doc);
        for child in cumulated_children(s) {
            let mut sub0 = child.clone();
            sub0.set_location(&TopLocLocation::identity());
            if let Some(sub_l) =
                self.add_shape(&sub0, doc, s_tool, new_shapes_map, shape_pd_map, pd_file_map)
            {
                if let Some(inst_l) =
                    s_tool.add_component_label(doc, lab, sub_l, child.location().clone())
                {
                    let child_key = shape_map_key(&child);
                    self.shape_map.entry(child_key).or_insert(inst_l);
                }
            }
        }
        if !shas.is_empty() {
            if let Some(l) = doc.get_mut(lab) {
                l.extern_refs = shas;
            }
        }
        self.shape_map.insert(key, lab);
        Some(lab)
    }
}

/// `FillShapesMap` (`cxx:487-502`).
pub fn fill_shapes_map(s: &TopoShape, map: &mut HashSet<ShapeMapKey>) {
    let mut s0 = s.clone();
    s0.set_location(&TopLocLocation::identity());
    map.insert(shape_map_key(&s0));
    if s.shape_type() != ShapeType::Compound {
        return;
    }
    for child in cumulated_children(s) {
        fill_shapes_map(&child, map);
    }
}
