//! ShapeTool Expand / makeSubShape (`XCAFDoc_ShapeTool.cxx:1986-2134`).

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

use super::super::label::XcafDocument;
use super::ShapeTool;

impl ShapeTool {
    /// `Expand` (`cxx:1986-2062`): convert a compound simple shape into an assembly.
    pub fn expand(&mut self, doc: &mut XcafDocument, shape_l: usize) -> bool {
        if !self.is_simple_shape(doc, shape_l) {
            return false;
        }
        let Some(shape) = self.get_shape(doc, shape_l) else {
            return false;
        };
        if shape.shape_type() != ShapeType::Compound {
            return false;
        }
        Self::mark_assembly(doc, shape_l);
        if Self::auto_naming() {
            doc.set_name(shape_l, "ASSEMBLY");
        }
        // UNPORTED: TopoDS_Iterator over compound children + makeSubShape
        // (`cxx:2010-2055`) — requires compound child enumeration from BRep.
        true
    }

    /// `makeSubShape` (`cxx:2066-2134`).
    pub fn make_sub_shape(
        &mut self,
        doc: &mut XcafDocument,
        main_shape_l: usize,
        shape: TopoShape,
    ) {
        let _ = self.add_sub_shape(doc, main_shape_l, shape);
    }
}
