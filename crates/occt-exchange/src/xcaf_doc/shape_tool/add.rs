//! ShapeTool add / set / remove (`XCAFDoc_ShapeTool.cxx:406-680`, `:1129-1190`).

use occt_core::gp::{GpPnt, GpTrsf};
use occt_core::toploc::TopLocLocation;
use occt_topo::abs::ShapeType;
use occt_topo::builder::TopoBuilder;
use occt_topo::iterator::cumulated_children;
use occt_topo::shape::TopoShape;

use super::super::attrs::location_attr;
use super::super::attrs::shape_map::ShapeMapTool;
use super::super::guids::{ASSEMBLY_GUID, EXTERN_REF_GUID, SHAPE_REF_GUID};
use super::super::label::{LabelId, XcafDocument};
use super::ShapeTool;

impl ShapeTool {
    /// `NewShape` (`cxx:406-419`).
    pub fn new_shape(&mut self, doc: &mut XcafDocument) -> usize {
        let lab = doc.new_child(self.base);
        let shape = TopoShape::new(ShapeType::Compound);
        if let Some(l) = doc.get_mut(lab) {
            l.shape = Some(shape.clone());
            l.alive = true;
        }
        self.bind_shape(&shape, lab);
        lab
    }

    /// `SetShape` (`cxx:423-438`).
    pub fn set_shape(&mut self, doc: &mut XcafDocument, lab: usize, shape: TopoShape) {
        let mut map = ShapeMapTool::new();
        map.set_shape(&shape);
        if let Some(l) = doc.get_mut(lab) {
            l.shape = Some(shape.clone());
            l.shape_map = Some(map);
            l.alive = true;
        }
        if self.lookup_shape(&shape).is_none() {
            self.bind_shape(&shape, lab);
        }
    }

    /// `MakeReference` (`cxx:442-460`).
    pub fn make_reference(
        &mut self,
        doc: &mut XcafDocument,
        lab: usize,
        ref_l: usize,
        loc: TopLocLocation,
    ) {
        location_attr::set(doc, lab, loc);
        if let Some(l) = doc.get_mut(lab) {
            l.shape_ref = Some(ref_l);
            l.alive = true;
            let _ = SHAPE_REF_GUID;
        }
        if let Some(r) = doc.get_mut(ref_l) {
            if !r.shape_users.contains(&lab) {
                r.shape_users.push(lab);
            }
        }
        if Self::auto_naming() {
            let entry = format!("=>[{}]", doc.entry(ref_l));
            doc.set_name(lab, entry);
        }
    }

    /// `SetLocation` (`cxx:464-492`).
    pub fn set_location(
        &mut self,
        doc: &mut XcafDocument,
        shape_label: usize,
        loc: TopLocLocation,
    ) -> Option<usize> {
        if loc.is_identity() {
            return Some(shape_label);
        }
        if self.is_reference(doc, shape_label) {
            let old = self.get_location(doc, shape_label);
            let new_trsf = loc.transformation().multiplied(&old.transformation());
            let new_loc = TopLocLocation::composed(&new_trsf, TopLocLocation::identity());
            location_attr::set(doc, shape_label, new_loc);
            return Some(shape_label);
        }
        if self.is_shape(doc, shape_label) && self.is_free(doc, shape_label) {
            let ref_l = doc.new_child(self.base);
            self.make_reference(doc, ref_l, shape_label, loc);
            return Some(ref_l);
        }
        None
    }

    /// Attach `XCAFDoc_ShapeMapTool::SetShape` and bind `mySubShapes` (`cxx:525-583`).
    fn attach_shape_map(&mut self, doc: &mut XcafDocument, shape_label: usize, shape: &TopoShape) {
        let mut map = ShapeMapTool::new();
        map.set_shape(shape);
        if !self.is_assembly(doc, shape_label) {
            for mapped in map.iter() {
                self.sub_shapes.insert(mapped.shape_id(), shape_label);
                if !mapped.location().is_identity() {
                    let s0 = mapped.located(&TopLocLocation::identity());
                    self.sub_shapes.insert(s0.shape_id(), shape_label);
                }
            }
        }
        if let Some(l) = doc.get_mut(shape_label) {
            l.shape_map = Some(map);
        }
    }

    /// `addShape` (`cxx:496-586`).
    pub fn add_shape_inner(
        &mut self,
        doc: &mut XcafDocument,
        shape: TopoShape,
        make_assembly: bool,
    ) -> LabelId {
        if let Some(existing) = self.find_shape(doc, &shape, true) {
            return Some(existing);
        }
        let shape_label = doc.new_child(self.base);

        if !shape.location().is_identity() {
            let mut s0 = shape.clone();
            s0.set_location(&TopLocLocation::identity());
            let l = self.add_shape_inner(doc, s0, make_assembly)?;
            self.make_reference(doc, shape_label, l, shape.location().clone());
            return Some(shape_label);
        }

        if let Some(lab) = doc.get_mut(shape_label) {
            lab.shape = Some(shape.clone());
            lab.alive = true;
        }
        if Self::auto_naming() {
            doc.set_name(shape_label, format!("{:?}", shape.shape_type()));
        }

        if make_assembly && shape.shape_type() == ShapeType::Compound {
            if let Some(lab) = doc.get_mut(shape_label) {
                lab.is_assembly = true;
                let _ = ASSEMBLY_GUID;
            }
            if Self::auto_naming() {
                doc.set_name(shape_label, "ASSEMBLY");
            }
            // Iterate compound children (`cxx:548-561`).
            for scomp in cumulated_children(&shape) {
                let mut s0 = scomp.clone();
                s0.set_location(&TopLocLocation::identity());
                let comp_l = self.add_shape_inner(doc, s0, make_assembly)?;
                let ref_label = doc.new_child(shape_label);
                self.make_reference(doc, ref_label, comp_l, scomp.location().clone());
            }
        }

        self.attach_shape_map(doc, shape_label, &shape);
        self.bind_shape(&shape, shape_label);
        Some(shape_label)
    }

    /// `prepareAssembly` (`cxx:590-629`) — ensure non-identity locations on compound children.
    pub fn prepare_assembly(shape: &TopoShape) -> TopoShape {
        if shape.shape_type() != ShapeType::Compound {
            return shape.clone();
        }
        let mut out = shape.clone();
        if !out.free() {
            out.set_free(true);
        }
        let children: Vec<TopoShape> = cumulated_children(shape);
        let builder = TopoBuilder::new();
        for scomp in &children {
            builder.remove(&mut out, scomp);
        }
        for scomp in children {
            let mut a_new = Self::prepare_assembly(&scomp);
            if a_new.location().is_identity() {
                let mut trsf = GpTrsf::identity();
                let _ = trsf.set_scale(&GpPnt::new(0.0, 0.0, 0.0), 1.0);
                a_new.set_location(&TopLocLocation::composed(
                    &trsf,
                    TopLocLocation::identity(),
                ));
            }
            builder.add(&mut out, &a_new);
        }
        out
    }

    /// `AddShape` (`cxx:633-654`).
    pub fn add_shape(
        &mut self,
        doc: &mut XcafDocument,
        shape: TopoShape,
        make_assembly: bool,
        make_prepare: bool,
    ) -> LabelId {
        let s = if make_prepare && make_assembly && shape.shape_type() == ShapeType::Compound {
            Self::prepare_assembly(&shape)
        } else {
            shape
        };
        let l = self.add_shape_inner(doc, s.clone(), make_assembly)?;
        if self.lookup_shape(&s).is_none() {
            self.bind_shape(&s, l);
        }
        Some(l)
    }

    /// `RemoveShape` (`cxx:658-680`).
    pub fn remove_shape(
        &mut self,
        doc: &mut XcafDocument,
        lab: usize,
        remove_completely: bool,
    ) -> bool {
        if !self.is_top_level(doc, lab) || !self.is_free(doc, lab) {
            return false;
        }
        let referred = if remove_completely {
            doc.get(lab).and_then(|l| {
                if l.shape_ref.is_some() && l.location.is_some() {
                    l.shape_ref
                } else {
                    None
                }
            })
        } else {
            None
        };
        if let Some(l) = doc.get_mut(lab) {
            l.forget_all();
        }
        if let Some(a) = referred {
            return self.remove_shape(doc, a, true);
        }
        true
    }

    /// `AddSubShape` (`cxx:1129-1190`). Returns `(label, is_new)`.
    pub fn add_sub_shape(
        &mut self,
        doc: &mut XcafDocument,
        shape_l: usize,
        sub: TopoShape,
    ) -> Result<(usize, bool), ()> {
        if let Some(existing) = self.find_sub_shape(doc, shape_l, &sub) {
            return Ok((existing, false));
        }
        let _ = self.is_sub_shape_of(doc, shape_l, &sub);
        let lab = doc.new_child(shape_l);
        if let Some(l) = doc.get_mut(lab) {
            l.shape = Some(sub.clone());
            l.alive = true;
        }
        self.sub_shapes.insert(sub.shape_id(), shape_l);
        Ok((lab, true))
    }

    /// `SetExternRefs` (`cxx:1437-1471`).
    pub fn set_extern_refs(&mut self, doc: &mut XcafDocument, refs: &[String]) -> usize {
        let lab = doc.new_child(self.base);
        if let Some(l) = doc.get_mut(lab) {
            l.is_extern_ref = true;
            l.extern_refs = refs.to_vec();
            l.alive = true;
            let _ = EXTERN_REF_GUID;
        }
        lab
    }

    pub fn get_extern_refs(&self, doc: &XcafDocument, lab: usize) -> Vec<String> {
        doc.get(lab)
            .map(|l| l.extern_refs.clone())
            .unwrap_or_default()
    }
}
