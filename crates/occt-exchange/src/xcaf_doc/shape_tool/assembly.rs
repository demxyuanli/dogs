//! ShapeTool assembly components / update (`XCAFDoc_ShapeTool.cxx:954-1040`, `:2137-2270`).

use occt_core::toploc::TopLocLocation;
use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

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
        let mut updated = std::collections::HashSet::new();
        for root in roots {
            let item = self.get_referred_shape(doc, root).unwrap_or(root);
            self.update_component(doc, item, &mut updated);
        }
    }

    /// `updateComponent` (`cxx:2137-2270`) — rebuild assembly compound when modified.
    pub fn update_component(
        &mut self,
        doc: &mut XcafDocument,
        item: usize,
        updated: &mut std::collections::HashSet<usize>,
    ) -> Option<TopoShape> {
        if !self.is_assembly(doc, item) {
            return self.get_shape(doc, item);
        }
        if !updated.insert(item) {
            return self.get_shape(doc, item);
        }
        let comps = self.get_components(doc, item, false);
        let mut any = false;
        for comp in comps {
            if let Some(referred) = self.get_referred_shape(doc, comp) {
                self.update_component(doc, referred, updated);
            }
            if self.get_shape(doc, comp).is_some() {
                any = true;
            }
        }
        if any {
            let compound = TopoShape::new(ShapeType::Compound);
            // UNPORTED: BRep_Builder::Add of each component shape into compound
            // (`cxx:2210-2250`); store empty compound as placeholder.
            if let Some(l) = doc.get_mut(item) {
                l.shape = Some(compound.clone());
            }
            Some(compound)
        } else {
            self.get_shape(doc, item)
        }
    }
}
