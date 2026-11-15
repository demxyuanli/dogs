//! `XCAFDoc_LengthUnit` (`XCAFDoc_LengthUnit.cxx`).

use super::super::label::XcafDocument;

/// `XCAFDoc_LengthUnit::Set(Root, name, scaleToMeter)` (`DocumentTool.cxx:412-431`).
pub fn set(doc: &mut XcafDocument, unit_name: impl Into<String>, scale_to_meter: f64) {
    let name = unit_name.into();
    doc.length_unit = Some((name.clone(), scale_to_meter));
    if let Some(root) = doc.get_mut(doc.root) {
        root.length_unit_name = Some(name);
        root.length_unit_value = Some(scale_to_meter);
    }
}

pub fn get(doc: &XcafDocument) -> Option<(String, f64)> {
    doc.length_unit.clone()
}

pub fn get_value(doc: &XcafDocument) -> Option<f64> {
    doc.length_unit.as_ref().map(|(_, v)| *v)
}
