//! `XCAFDoc_DocumentTool` (`XCAFDoc_DocumentTool.cxx`).

use super::attrs::length_unit;
use super::guids::{DOCUMENT_TOOL_ID, DOCUMENT_TOOL_REF_ID};
use super::label::{DocSection, LabelId, XcafDocument};

/// Document-section tool attribute marker + section label accessors.
#[derive(Debug, Clone)]
pub struct DocumentTool {
    pub base: usize,
}

impl DocumentTool {
    pub fn get_id() -> &'static str {
        DOCUMENT_TOOL_ID
    }

    pub fn ref_id() -> &'static str {
        DOCUMENT_TOOL_REF_ID
    }

    /// `XCAFDoc_DocumentTool::Set(L, IsAcces)` (`cxx:68-93`).
    pub fn set(doc: &mut XcafDocument, access: usize, is_access: bool) -> Self {
        let doc_l = if doc.has_document_tool {
            doc.doc_label
        } else if is_access {
            Self::ensure_doc_label(doc, access)
        } else {
            access
        };

        if !doc.has_document_tool {
            doc.doc_label = doc_l;
            doc.has_document_tool = true;
            Self::init_tree(doc, doc_l);
            // Create section labels + tool markers (`cxx:83-90`).
            let _ = Self::shapes_label(doc, access);
            let _ = Self::colors_label(doc, access);
            let _ = Self::layers_label(doc, access);
            let _ = Self::dgts_label(doc, access);
            let _ = Self::materials_label(doc, access);
            let _ = Self::notes_label(doc, access);
            let _ = Self::views_label(doc, access);
            let _ = Self::clipping_planes_label(doc, access);
            let _ = Self::vis_material_label(doc, access);
        }
        Self { base: doc_l }
    }

    /// `DocLabel` (`cxx:97-112`): child 1 of root, or tree-node target.
    fn ensure_doc_label(doc: &mut XcafDocument, access: usize) -> usize {
        let root = doc
            .get(access)
            .and_then(|l| {
                let mut cur = access;
                while let Some(p) = doc.get(cur).and_then(|x| x.parent) {
                    cur = p;
                }
                Some(cur)
            })
            .unwrap_or(doc.root);
        doc.root = root;
        if let Some(existing) = doc.find_child(root, 1, false) {
            return existing;
        }
        doc.find_child(root, 1, true).unwrap_or(root)
    }

    /// `Init` tree-node link root <-> DocLabel (`cxx:451-464`).
    fn init_tree(doc: &mut XcafDocument, doc_l: usize) {
        let _ = (doc, doc_l, DOCUMENT_TOOL_REF_ID);
        // TreeNode father/first wiring is recorded by has_document_tool flag;
        // full TDataStd_TreeNode attribute storage is UNPORTED beyond the flag.
    }

    pub fn is_xcaf_document(doc: &XcafDocument) -> bool {
        doc.has_document_tool
    }

    pub fn doc_label(doc: &XcafDocument) -> usize {
        doc.doc_label
    }

    fn section_label(doc: &mut XcafDocument, access: usize, section: DocSection, name: &'static str) -> usize {
        let _ = access;
        let doc_l = if doc.has_document_tool {
            doc.doc_label
        } else {
            Self::ensure_doc_label(doc, access)
        };
        let tag = section as i32;
        let id = doc.find_child(doc_l, tag, true).unwrap();
        if let Some(l) = doc.get_mut(id) {
            if l.section_name.is_none() {
                l.section_name = Some(name);
                l.name = Some(name.to_string());
            }
        }
        id
    }

    pub fn shapes_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Shapes, "Shapes")
    }
    pub fn colors_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Colors, "Colors")
    }
    pub fn layers_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Layers, "Layers")
    }
    pub fn dgts_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Dgts, "D&GTs")
    }
    pub fn materials_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Materials, "Materials")
    }
    pub fn views_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Views, "Views")
    }
    pub fn clipping_planes_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::ClippingPlanes, "Clipping Planes")
    }
    pub fn notes_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::Notes, "Notes")
    }
    pub fn vis_material_label(doc: &mut XcafDocument, access: usize) -> usize {
        Self::section_label(doc, access, DocSection::VisMaterials, "VisMaterials")
    }

    pub fn check_section(doc: &XcafDocument, section: DocSection) -> bool {
        let tag = section as i32;
        doc.find_child_ro(doc.doc_label, tag).is_some()
    }

    /// `GetLengthUnit` / `SetLengthUnit` (`cxx:374-432`).
    pub fn get_length_unit(doc: &XcafDocument) -> Option<f64> {
        length_unit::get_value(doc)
    }

    pub fn set_length_unit(doc: &mut XcafDocument, unit_value_meters: f64, unit_name: &str) {
        length_unit::set(doc, unit_name, unit_value_meters);
    }

    pub fn set_length_unit_scaled(
        doc: &mut XcafDocument,
        unit_value: f64,
        base_to_meter: f64,
        unit_name: &str,
    ) {
        // `SetLengthUnit(doc, theUnitValue, theBaseUnit)` (`cxx:412-421`):
        // scaleFactor = theUnitValue * GetLengthUnitScale(base, Meter).
        length_unit::set(doc, unit_name, unit_value * base_to_meter);
    }
}

impl XcafDocument {
    /// Read-only FindChild.
    pub fn find_child_ro(&self, father: usize, tag: i32) -> LabelId {
        let Some(f) = self.get(father) else {
            return None;
        };
        for &c in &f.children {
            if self.get(c).map(|l| l.tag) == Some(tag) {
                return Some(c);
            }
        }
        None
    }
}
