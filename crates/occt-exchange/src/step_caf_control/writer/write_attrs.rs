//! Write-side attribute passes (`STEPCAFControl_Writer.cxx` writeColors / ...).

use crate::xcaf_doc::{DimTolTool, DocSection, XcafDocument};

use super::CafWriter;

fn find_dgts_base(doc: &XcafDocument) -> Option<usize> {
    doc.find_child_ro(doc.doc_label, DocSection::Dgts as i32)
}

impl CafWriter {
    /// `writeColors` (`cxx:1446-1685`).
    ///
    /// Walks shape labels that carry color links. STEP StyledItem /
    /// PresentationStyleAssignment construction is UNPORTED without a live
    /// WS model (STEPCAFControl_Writer.cxx:1446-1685). Colors still reach
    /// STEP via `crate::xcaf::document_to_step` /
    /// `crate::step::write_step_with_color` on the transfer path.
    pub fn write_colors(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        for &lab in labels {
            let Some(l) = doc.get(lab) else {
                continue;
            };
            let has_color = l.color_links.iter().any(|c| c.is_some()) || l.color_attr.is_some();
            if !has_color {
                continue;
            }
            // UNPORTED: MakeColorPSA / StyledItem attach
            // (STEPCAFControl_Writer.cxx:1500-1685).
            let _ = has_color;
        }
        true
    }

    /// `writeNames` (`cxx:1688-`).
    pub fn write_names(&self, _doc: &XcafDocument, _labels: &[usize]) -> bool {
        // UNPORTED: writeNames (STEPCAFControl_Writer.cxx:1688-1774) —
        // Product / NAUO name attributes on transferred items.
        true
    }

    /// `writeMetadata` (`cxx:1777-`).
    pub fn write_metadata(&self, _doc: &XcafDocument, _labels: &[usize]) -> bool {
        // UNPORTED: writeMetadata (STEPCAFControl_Writer.cxx:1777-2048).
        true
    }

    /// `writeValProps` (`cxx:2052-`).
    pub fn write_val_props(&self, _doc: &XcafDocument, _labels: &[usize], _is_multi: bool) -> bool {
        // UNPORTED: writeValProps (STEPCAFControl_Writer.cxx:2052-2072).
        true
    }

    /// `writeLayers` (`cxx:2075-`).
    pub fn write_layers(&self, _doc: &XcafDocument, _labels: &[usize]) -> bool {
        // UNPORTED: writeLayers (STEPCAFControl_Writer.cxx:2075-2604).
        true
    }

    /// `writeSHUOs` (`cxx:2607-`).
    pub fn write_shuos(&self, _doc: &XcafDocument, _labels: &[usize]) -> bool {
        // UNPORTED: writeSHUOs (STEPCAFControl_Writer.cxx:2607-3055).
        true
    }

    /// `writeDGTs` AP214 path (`cxx:4507-4908`).
    pub fn write_dgts(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        // Prefer AP242 path used by modern Transfer (`cxx:798`).
        self.write_dgts_ap242(doc, labels)
    }

    /// `writeDGTsAP242` (`cxx:4912-5362`).
    ///
    /// Collects DimTolTool datum / dimension / geom-tolerance labels. STEP
    /// entity construction (`writeDatumAP242`, dimension / tolerance writers)
    /// is UNPORTED without StepDimTol tables
    /// (STEPCAFControl_Writer.cxx:4912-5362).
    pub fn write_dgts_ap242(&self, doc: &XcafDocument, _labels: &[usize]) -> bool {
        let Some(base) = find_dgts_base(doc) else {
            return true;
        };
        let dgt = DimTolTool { base };

        for &_dat_l in &dgt.get_datum_labels(doc) {
            // UNPORTED: writeDatumAP242
            // (STEPCAFControl_Writer.cxx:4977-4983, writeDatumAP242 body).
        }
        for &_dim_l in &dgt.get_dimension_labels(doc) {
            // UNPORTED: dimension AP242 writer
            // (STEPCAFControl_Writer.cxx:5008-5100).
        }
        for &_tol_l in &dgt.get_geom_tolerance_labels(doc) {
            // UNPORTED: geom-tolerance AP242 writer
            // (STEPCAFControl_Writer.cxx:5100-5360).
        }
        let _ = dgt.get_dim_tol_labels(doc);
        true
    }

    /// `writeMaterials` (`cxx:5365-`).
    pub fn write_materials(&self, _doc: &XcafDocument, _labels: &[usize]) -> bool {
        // UNPORTED: writeMaterials (STEPCAFControl_Writer.cxx:5365+).
        true
    }

    /// `writeExternRefs` (`cxx:1003-`).
    pub fn write_extern_refs(&self, _labels: &[usize]) -> bool {
        // UNPORTED: writeExternRefs (STEPCAFControl_Writer.cxx:1003-1067).
        true
    }
}

