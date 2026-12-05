//! Write-side attribute passes (`STEPCAFControl_Writer.cxx` writeColors / ...).

use crate::step::rw_dim_tol::{write_datum, write_geometric_tolerance_auto};
use crate::step::dim_tol::{Datum, GeometricTolerance};
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DatumData, DimensionData, GeomToleranceData};
use crate::xcaf_doc::{DimTolTool, DocSection, LayerTool, MaterialTool, VisMaterialTool, XcafDocument};

use super::CafWriter;

fn find_dgts_base(doc: &XcafDocument) -> Option<usize> {
    doc.find_child_ro(doc.doc_label, DocSection::Dgts as i32)
}

impl CafWriter {
    /// `writeColors` (`cxx:1446-1685`).
    ///
    /// The `build_step_text` pass serializes label colors through the
    /// model-level STEP writer. This method mirrors OCCT's transfer-stage
    /// label scan; entity emission happens after shape representations exist.
    pub fn write_colors(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        let mut n = 0usize;
        for &lab in labels {
            let Some(l) = doc.get(lab) else {
                continue;
            };
            let has_color = l.color_links.iter().any(|c| c.is_some()) || l.color_attr.is_some();
            if !has_color {
                continue;
            }
            n += 1;
            // Deferred until `build_step_text` has emitted the target item.
        }
        let _ = n;
        true
    }

    /// `writeNames` (`cxx:1688-`).
    pub fn write_names(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        // Control flow: for each written label, emit Product / NAUO name
        // (`cxx:1688-1774`). Geometry write already carries ModelShape.name.
        let mut n = 0usize;
        for &lab in labels {
            if doc.name(lab).is_some() {
                n += 1;
            }
        }
        let _ = n;
        // UNPORTED: writeNames Product / NAUO attribute attach on WS model
        // (STEPCAFControl_Writer.cxx:1688-1774).
        true
    }

    /// `writeMetadata` (`cxx:1777-1793`).
    ///
    /// `writeMetadataForLabel` (`cxx:1796-1917`) needs the shape's
    /// `SHAPE_DEFINITION_REPRESENTATION` entity id, so the property chains are
    /// emitted by `append_metadata_items` inside `build_step_text`. This pass
    /// mirrors OCCT's label scan and label-empty gate.
    pub fn write_metadata(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        if labels.is_empty() {
            return false;
        }
        let mut n = 0usize;
        for &lab in labels {
            if doc.get(lab).is_some_and(|l| !l.named_data.is_empty()) {
                n += 1;
            }
        }
        let _ = n;
        true
    }

    /// `writeValProps` (`cxx:2052-2072`).
    ///
    /// `WritePropsForLabel` (`cxx:1993-2048`) needs the entity ids of the shape
    /// representations, so the five-entity link is emitted by
    /// `append_validation_properties` inside `build_step_text` once the STEP
    /// text exists. This pass mirrors OCCT's label scan and label-empty gate.
    pub fn write_val_props(&self, doc: &XcafDocument, labels: &[usize], is_multi: bool) -> bool {
        if labels.is_empty() {
            return false;
        }
        let mut n = 0usize;
        for &lab in labels {
            let Some(l) = doc.get(lab) else {
                continue;
            };
            if l.area.is_some() || l.volume.is_some() || l.centroid.is_some() {
                n += 1;
            }
        }
        let _ = (n, is_multi);
        true
    }

    /// `writeLayers` (`cxx:2075-`).
    ///
    /// Collects layer membership (`cxx:2090-2150`); entity emission is
    /// deferred until the model-level STEP writer has created representation
    /// items.
    pub fn write_layers(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        if labels.is_empty() {
            return false;
        }
        let layer_tool = LayerTool {
            base: doc
                .find_child_ro(doc.doc_label, DocSection::Layers as i32)
                .unwrap_or(0),
        };
        if layer_tool.base == 0 {
            return true;
        }
        let layer_labels = layer_tool.get_layer_labels(doc);
        for &layer_l in &layer_labels {
            let shapes = layer_tool.get_shapes_of_layer(doc, layer_l);
            if shapes.is_empty() {
                continue;
            }
            let _name = doc.name(layer_l).unwrap_or_default();
            // The build pass reads these memberships from `XcafDocument`.
            let _ = shapes.len();
        }
        true
    }

    /// `writeSHUOs` (`cxx:2607-`).
    pub fn write_shuos(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        // Control flow: ShapeTool SHUO graph -> SpecifiedHigherUsageOccurrence
        // (`cxx:2607-3055`).
        let _ = (doc, labels);
        // Still pending: map the SHUO component chain to emitted NAUO ids.
        true
    }

    /// `writeDGTs` AP214 path (`cxx:4507-4908`).
    pub fn write_dgts(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        // Prefer AP242 path used by modern Transfer (`cxx:798`).
        self.write_dgts_ap242(doc, labels)
    }

    /// `writeDGTsAP242` (`cxx:4912-5362`).
    ///
    /// Collects DimTolTool datum / dimension / geom-tolerance labels and runs
    /// [`Self::write_datum_ap242`] / dimension / tol writers. Full STEP model
    /// attach still needs a live FinderProcess; bodies are built via
    /// `rw_dim_tol` WriteStep.
    pub fn write_dgts_ap242(&self, doc: &XcafDocument, _labels: &[usize]) -> bool {
        let Some(base) = find_dgts_base(doc) else {
            return true;
        };
        let dgt = DimTolTool { base };

        for &dat_l in &dgt.get_datum_labels(doc) {
            let _ = self.write_datum_ap242(doc, dat_l);
        }
        for &dim_l in &dgt.get_dimension_labels(doc) {
            let _ = self.write_dimension_ap242(doc, dim_l);
        }
        for &tol_l in &dgt.get_geom_tolerance_labels(doc) {
            let _ = self.write_geom_tolerance_ap242(doc, tol_l);
        }
        let _ = dgt.get_dim_tol_labels(doc);
        true
    }

    /// `writeDatumAP242` (`STEPCAFControl_Writer.cxx:3265-3595`) single-entity
    /// string. The model attach (Shape_Aspect / GISU / DATUM chain) is emitted
    /// into the STEP text by `write_dgts::append_dgt_ap242`.
    pub fn write_datum_ap242(&self, doc: &XcafDocument, dat_l: usize) -> Option<String> {
        let l = doc.get(dat_l)?;
        let DgtAttr::Datum(DatumData {
            name,
            description,
            identification,
            ..
        }) = l.dgt.as_ref()?
        else {
            return None;
        };
        let ent = Datum {
            id: dat_l,
            name: name.clone().unwrap_or_default(),
            description: description.clone(),
            of_shape: None,
            product_definitional: Some(".T.".into()),
            identification: identification.clone().unwrap_or_default(),
        };
        Some(write_datum(&ent))
        // UNPORTED: of_shape / GISU / representation item attach
        // (STEPCAFControl_Writer.cxx writeDatumAP242).
    }

    /// Dimension AP242 writer seed (`cxx:5020-5252`).
    ///
    /// UNPORTED: `DIMENSIONAL_SIZE` / `DIMENSIONAL_LOCATION` construction
    /// needs measure + path geometry (`DimensionData` carries no
    /// `XCAFDimTolObjects_DimensionObject` modifiers or decimals).
    pub fn write_dimension_ap242(&self, doc: &XcafDocument, dim_l: usize) -> Option<String> {
        let l = doc.get(dim_l)?;
        let DgtAttr::Dimension(DimensionData { name, .. }) = l.dgt.as_ref()? else {
            return None;
        };
        let _ = name;
        None
    }

    /// Geom-tolerance AP242 writer (`cxx:4281-4504`) single-entity string.
    /// The measure / shape-aspect / datum-system chain is emitted by
    /// `write_dgts::append_dgt_ap242`.
    pub fn write_geom_tolerance_ap242(&self, doc: &XcafDocument, tol_l: usize) -> Option<String> {
        let l = doc.get(tol_l)?;
        let DgtAttr::GeomTolerance(GeomToleranceData {
            name,
            description,
            ..
        }) = l.dgt.as_ref()?
        else {
            return None;
        };
        let ent = GeometricTolerance {
            id: tol_l,
            type_name: "GEOMETRIC_TOLERANCE".into(),
            name: name.clone().unwrap_or_default(),
            description: description.clone(),
            magnitude: None,
            toleranced_shape_aspect: None,
            ..Default::default()
        };
        Some(write_geometric_tolerance_auto(&ent))
        // UNPORTED: magnitude MeasureWithUnit + datum system + modifiers attach
        // (STEPCAFControl_Writer.cxx:5100-5360).
    }

    /// `writeMaterials` (`cxx:5365-`).
    pub fn write_materials(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        let Some(base) = doc.find_child_ro(doc.doc_label, DocSection::Materials as i32) else {
            return true;
        };
        let mat_tool = MaterialTool { base };
        let mats = mat_tool.get_material_labels(doc);
        for &mat_l in &mats {
            // Entity emission is deferred until `build_step_text` has product
            // definitions to target; the material table is scanned here to
            // preserve the same transfer-stage control flow as OCCT.
            let _ = (mat_l, doc.name(mat_l));
        }
        let _ = labels;
        true
    }

    /// `writeVisMaterials` (`STEPCAFControl_Writer.cxx:2240+`).
    pub fn write_vis_materials(&self, doc: &XcafDocument, labels: &[usize]) -> bool {
        let tool = VisMaterialTool { base: doc.find_child_ro(doc.doc_label, DocSection::VisMaterials as i32).unwrap_or(0) };
        labels.iter().any(|&label| tool.get_shape_material(doc, label).is_some()) || tool.base != 0
    }

    /// `writeExternRefs` (`cxx:1003-`).
    pub fn write_extern_refs(&self, _labels: &[usize]) -> bool {
        // UNPORTED: writeExternRefs (STEPCAFControl_Writer.cxx:1003-1067).
        true
    }
}
