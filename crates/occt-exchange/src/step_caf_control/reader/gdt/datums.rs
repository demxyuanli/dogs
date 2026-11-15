//! `setDatumToXCAF` / `readDatumsAP242`
//! (`STEPCAFControl_Reader.cxx:3328-3854`).

use crate::step_caf_control::gdt_property::get_datum_target_type;
use crate::xcaf_doc::{DimTolTool, XcafDocument};

use super::super::CafReader;

/// Resolved datum fields for the XCAF create arm of `setDatumToXCAF`
/// (`cxx:3616-3653`).
#[derive(Debug, Clone, Default)]
pub struct DatumToXcafInput {
    pub ent_id: usize,
    pub name: Option<String>,
    pub description: Option<String>,
    pub identification: Option<String>,
    pub position: i32,
    pub shape_labels: Vec<usize>,
    /// Description string for `GetDatumTargetType` when this is a target.
    pub datum_target_description: Option<String>,
    pub is_datum_target: bool,
    pub datum_target_number: i32,
}

impl CafReader {
    /// `setDatumToXCAF` XCAF create/link (`cxx:3588-3653`).
    ///
    /// ShapeAspect / GISU / SRWP parameter collection
    /// (`cxx:3348-3586`) is UNPORTED without StepDimTol_Datum /
    /// StepAP242_GeometricItemSpecificUsage tables
    /// (STEPCAFControl_Reader.cxx:3348-3586).
    pub fn set_datum_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        gdtl: usize,
        input: &DatumToXcafInput,
    ) -> bool {
        let dgt = DimTolTool::set(doc, doc.root);
        let dat_l = dgt.add_datum(
            doc,
            input.name.clone(),
            input.description.clone(),
            input.identification.clone(),
        );
        self.gdt_map.insert(input.ent_id, dat_l);
        dgt.lock(doc, dat_l);
        dgt.set_datum_to_shapes(doc, &input.shape_labels, dat_l);
        dgt.set_datum_to_geom_tol(doc, dat_l, gdtl);

        if input.is_datum_target {
            if let Some(ref desc) = input.datum_target_description {
                let _ = get_datum_target_type(desc);
            }
            let _ = input.datum_target_number;
            let _ = input.position;
        }

        true
    }

    /// `readDatumsAP242` (`cxx:3660-3854`).
    ///
    /// UNPORTED: DatumSystem / DatumReferenceCompartment / modifier graph
    /// (STEPCAFControl_Reader.cxx:3660-3854) — requires StepDimTol entity
    /// tables and Interface_Graph Shareds/Sharings.
    pub fn read_datums_ap242(
        &mut self,
        _doc: &mut XcafDocument,
        _ent_id: usize,
        _gdtl: usize,
    ) -> bool {
        // Control-flow placeholder: OCCT walks Shareds(theEnt) for
        // StepDimTol_DatumSystem then constituents -> setDatumToXCAF.
        true
    }
}
