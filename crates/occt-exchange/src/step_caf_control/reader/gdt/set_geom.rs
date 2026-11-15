//! `setGeomTolObjectToXCAF` (`STEPCAFControl_Reader.cxx:5112-5303`).

use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, GeomToleranceData};
use crate::xcaf_doc::XcafDocument;

use super::kind::{get_tol_type, geom_tol_subtype, tol_type_code};
use super::super::CafReader;

/// Values for a geom-tolerance object before `SetObject` (`cxx:5132-5302`).
#[derive(Debug, Clone, Default)]
pub struct GeomTolObjectInput {
    pub type_name: String,
    /// `GetToleranceType()` from complex GeoTol entities; 0 if unknown.
    pub member_type: i32,
    pub value: Option<f64>,
    pub modifiers: Vec<i32>,
    pub max_value_modifier: Option<f64>,
    pub zone_modif: Option<i32>,
    pub zone_modif_value: Option<f64>,
    pub type_of_value: Option<i32>,
}

impl CafReader {
    /// Apply resolved geom-tolerance fields onto an existing label
    /// (`cxx:5112-5303`).
    ///
    /// Magnitude / ToleranceZone / modifier entity graph
    /// (`cxx:5135-5298`) is UNPORTED without StepDimTol + MeasureWithUnit
    /// tables (STEPCAFControl_Reader.cxx:5135-5298). Callers that already
    /// resolved numbers fill [`GeomTolObjectInput`].
    pub fn set_geom_tol_object_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        tol_l: usize,
        input: &GeomTolObjectInput,
    ) -> bool {
        let subtype = geom_tol_subtype(&input.type_name);
        let Some(ty) = get_tol_type(subtype, input.member_type) else {
            return false;
        };

        let mut data = match doc.get(tol_l).and_then(|l| l.dgt.clone()) {
            Some(DgtAttr::GeomTolerance(d)) => d,
            _ => GeomToleranceData::default(),
        };
        data.tol_type = tol_type_code(ty);
        if let Some(v) = input.value {
            data.values = vec![v];
        }
        data.modifiers.extend_from_slice(&input.modifiers);
        if let Some(m) = input.max_value_modifier {
            data.modifiers.push(-1);
            data.values.push(m);
        }
        let _ = input.zone_modif;
        let _ = input.zone_modif_value;
        let _ = input.type_of_value;

        // UNPORTED: readAnnotation presentation
        // (STEPCAFControl_Reader.cxx:5301).

        if let Some(l) = doc.get_mut(tol_l) {
            l.dgt = Some(DgtAttr::GeomTolerance(data));
        }
        true
    }
}
