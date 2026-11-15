//! ShapeTool classification / getters (`XCAFDoc_ShapeTool.cxx:323-950`, `:769-950`).

use occt_core::toploc::TopLocLocation;
use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

use super::super::guids::ASSEMBLY_GUID;
use super::super::label::XcafDocument;
use super::ShapeTool;

impl ShapeTool {
    /// `GetShape(L, S)` (`cxx:323-356`).
    pub fn get_shape(&self, doc: &XcafDocument, lab: usize) -> Option<TopoShape> {
        let l = doc.get(lab)?;
        if l.is_extern_ref {
            return Some(TopoShape::new(ShapeType::Compound));
        }
        if let (Some(ref_l), Some(loc)) = (l.shape_ref, l.location.as_ref()) {
            let mut s = self.get_shape(doc, ref_l)?;
            s.move_location(loc);
            return Some(s);
        }
        if let Some(ref_l) = l.shape_ref {
            return self.get_shape(doc, ref_l);
        }
        l.shape.clone()
    }

    /// `GetOneShape(labels)` (`cxx:369-393`).
    pub fn get_one_shape_of(&self, doc: &XcafDocument, labels: &[usize]) -> Option<TopoShape> {
        if labels.len() == 1 {
            return self.get_shape(doc, labels[0]);
        }
        let mut compound = TopoShape::new(ShapeType::Compound);
        let mut any = false;
        for &lab in labels {
            if let Some(s) = self.get_shape(doc, lab) {
                // UNPORTED: BRep_Builder::Add into compound children list —
                // TopoShape compound child wiring lives in brep builder; keep
                // the free-shape compound shell and record presence.
                let _ = s;
                any = true;
            }
        }
        if any {
            Some(compound)
        } else {
            let _ = compound;
            None
        }
    }

    /// `GetOneShape()` (`cxx:397-402`).
    pub fn get_one_shape(&self, doc: &XcafDocument) -> Option<TopoShape> {
        let free = self.get_free_shapes(doc);
        self.get_one_shape_of(doc, &free)
    }

    /// `GetShapes` (`cxx:733-746`).
    pub fn get_shapes(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| self.get_shape(doc, c).is_some())
            .collect()
    }

    /// `GetFreeShapes` (`cxx:751-765`).
    pub fn get_free_shapes(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| self.get_shape(doc, c).is_some() && self.is_free(doc, c))
            .collect()
    }

    /// `IsTopLevel` (`cxx:769-772`).
    pub fn is_top_level(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).and_then(|l| l.parent) == Some(self.base)
    }

    /// `IsShape` (`cxx:776-779`).
    pub fn is_shape(&self, doc: &XcafDocument, lab: usize) -> bool {
        self.is_simple_shape(doc, lab) || self.is_assembly(doc, lab) || self.is_reference(doc, lab)
    }

    /// `IsSimpleShape` (`cxx:783-787`).
    pub fn is_simple_shape(&self, doc: &XcafDocument, lab: usize) -> bool {
        let Some(l) = doc.get(lab) else {
            return false;
        };
        l.shape.is_some() && !l.is_assembly && l.shape_ref.is_none()
    }

    /// `IsReference` (`cxx:791-795`).
    pub fn is_reference(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).and_then(|l| l.shape_ref).is_some()
    }

    /// `IsAssembly` (`cxx:799-803`).
    pub fn is_assembly(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).map(|l| l.is_assembly).unwrap_or(false)
    }

    /// `IsComponent` (`cxx:807-810`).
    pub fn is_component(&self, doc: &XcafDocument, lab: usize) -> bool {
        if !self.is_reference(doc, lab) {
            return false;
        }
        let Some(father) = doc.get(lab).and_then(|l| l.parent) else {
            return false;
        };
        self.is_assembly(doc, father)
    }

    /// `IsCompound` (`cxx:814-827`).
    pub fn is_compound(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.name(lab) == Some("COMPOUND")
    }

    /// `IsSubShape` label form (`cxx:831-834`).
    pub fn is_sub_shape_label(&self, doc: &XcafDocument, lab: usize) -> bool {
        if !self.is_simple_shape(doc, lab) {
            return false;
        }
        let Some(father) = doc.get(lab).and_then(|l| l.parent) else {
            return false;
        };
        self.is_shape(doc, father)
    }

    /// `IsFree` (`cxx:838-842`): no ShapeRef users (no First child on the node).
    pub fn is_free(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab)
            .map(|l| l.shape_users.is_empty())
            .unwrap_or(true)
    }

    /// `IsExternRef` (`cxx:1429`).
    pub fn is_extern_ref(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).map(|l| l.is_extern_ref).unwrap_or(false)
    }

    /// `GetUsers` (`cxx:849-876`).
    pub fn get_users(&self, doc: &XcafDocument, lab: usize, get_subchilds: bool) -> Vec<usize> {
        let Some(l) = doc.get(lab) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for &user in &l.shape_users {
            if get_subchilds {
                if let Some(under) = doc.get(user).and_then(|u| u.parent) {
                    out.extend(self.get_users(doc, under, get_subchilds));
                }
            }
            out.push(user);
        }
        out
    }

    /// `NbComponents` (`cxx:880-885`).
    pub fn nb_components(&self, doc: &XcafDocument, lab: usize, get_subchilds: bool) -> usize {
        self.get_components(doc, lab, get_subchilds).len()
    }

    /// `GetComponents` (`cxx:889-916`).
    pub fn get_components(&self, doc: &XcafDocument, lab: usize, get_subchilds: bool) -> Vec<usize> {
        if !self.is_assembly(doc, lab) {
            return Vec::new();
        }
        let Some(l) = doc.get(lab) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for &comp in &l.children {
            if self.is_component(doc, comp) {
                if get_subchilds {
                    if let Some(under) = self.get_referred_shape(doc, comp) {
                        out.extend(self.get_components(doc, under, get_subchilds));
                    }
                }
                out.push(comp);
            }
        }
        out
    }

    /// `GetLocation` (`cxx:920-935`).
    pub fn get_location(&self, doc: &XcafDocument, lab: usize) -> TopLocLocation {
        if let Some(loc) = doc.get(lab).and_then(|l| l.location.clone()) {
            return loc;
        }
        doc.get(lab)
            .and_then(|l| l.shape.as_ref())
            .map(|s| s.location().clone())
            .unwrap_or_else(TopLocLocation::identity)
    }

    /// `GetReferredShape` (`cxx:939-950`).
    pub fn get_referred_shape(&self, doc: &XcafDocument, lab: usize) -> Option<usize> {
        if !self.is_reference(doc, lab) {
            return None;
        }
        doc.get(lab).and_then(|l| l.shape_ref)
    }

    /// Mark assembly GUID (`used by AddComponent`).
    pub(crate) fn mark_assembly(doc: &mut XcafDocument, lab: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.is_assembly = true;
            let _ = ASSEMBLY_GUID;
        }
    }
}
