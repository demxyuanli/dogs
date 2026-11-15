//! `setDimObjectToXCAF` (`STEPCAFControl_Reader.cxx:4490-4998`).

use crate::step_caf_control::gdt_property::{
    get_dim_modifiers, get_dim_qualifier_type, get_dim_type, DimensionType,
};
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DimensionData};
use crate::xcaf_doc::XcafDocument;

use super::super::CafReader;

/// Values collected for a dimension object before `SetObject` (`cxx:4775-`).
#[derive(Debug, Clone, Default)]
pub struct DimObjectInput {
    pub values: Vec<f64>,
    pub type_name: Option<String>,
    pub qualifier_name: Option<String>,
    pub modifier_descriptions: Vec<String>,
    pub descriptions: Vec<(String, String)>,
    pub is_plus_minus: bool,
}

impl CafReader {
    /// Apply resolved dimension values onto an existing dimension label
    /// (`cxx:4775-4998` SetObject arm).
    ///
    /// Graph walk that fills `DimObjectInput` from
    /// DimensionalCharacteristicRepresentation / PlusMinusTolerance /
    /// ReprItemAndMeasureWithUnit (`cxx:4523-4773`) is UNPORTED without
    /// StepShape entity tables (STEPCAFControl_Reader.cxx:4523-4773).
    pub fn set_dim_object_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        dim_l: usize,
        input: &DimObjectInput,
    ) -> bool {
        if input.values.is_empty() || input.values[0] < 0.0 {
            // `cxx:4775-4777`.
            return false;
        }

        let mut data = DimensionData::default();
        data.values = normalize_dim_values(&input.values, input.is_plus_minus);

        if let Some(ref name) = input.type_name {
            if let Some(ty) = get_dim_type(name) {
                data.dim_type = dim_type_code(ty);
            }
        }
        if let Some(ref q) = input.qualifier_name {
            if let Some(qual) = get_dim_qualifier_type(q) {
                data.qualifiers.push(format!("{qual:?}"));
            }
        }
        let mods = get_dim_modifiers(&input.modifier_descriptions);
        for m in mods {
            data.qualifiers.push(format!("{m:?}"));
        }
        for (desc, name) in &input.descriptions {
            data.description = Some(desc.clone());
            if data.name.is_none() {
                data.name = Some(name.clone());
            }
        }

        // UNPORTED: annotation plane / presentation / path points
        // (STEPCAFControl_Reader.cxx:4840-4990) — needs StepVisual + Geom.

        if let Some(l) = doc.get_mut(dim_l) {
            l.dgt = Some(DgtAttr::Dimension(data));
        }
        true
    }
}

fn normalize_dim_values(values: &[f64], is_plus_minus: bool) -> Vec<f64> {
    // `cxx:4780-4802`.
    match values.len() {
        0 => Vec::new(),
        1 => vec![values[0]],
        2 => {
            if values[1] < 0.0 {
                vec![values[0]]
            } else {
                vec![values[0], values[1]]
            }
        }
        _ => {
            let a = values[0];
            let mut b = values[1];
            let mut c = values[2];
            if !is_plus_minus {
                b = a - b;
                c -= a;
            }
            vec![a, b, c]
        }
    }
}

fn dim_type_code(ty: DimensionType) -> i32 {
    ty as i32
}
