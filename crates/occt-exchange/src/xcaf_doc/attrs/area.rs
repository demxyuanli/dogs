//! `XCAFDoc_Area` (`XCAFDoc_Area.cxx`).

use super::super::label::XcafDocument;

pub fn set(doc: &mut XcafDocument, lab: usize, area: f64) {
    if let Some(l) = doc.get_mut(lab) {
        l.area = Some(area);
        l.alive = true;
    }
}

pub fn get(doc: &XcafDocument, lab: usize) -> Option<f64> {
    doc.get(lab).and_then(|l| l.area)
}
