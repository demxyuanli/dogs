//! `XCAFDoc_Volume` (`XCAFDoc_Volume.cxx`).

use super::super::label::XcafDocument;

/// `XCAFDoc_Volume::Set` (`cxx`).
pub fn set(doc: &mut XcafDocument, lab: usize, vol: f64) {
    if let Some(l) = doc.get_mut(lab) {
        l.volume = Some(vol);
        l.alive = true;
    }
}

pub fn get(doc: &XcafDocument, lab: usize) -> Option<f64> {
    doc.get(lab).and_then(|l| l.volume)
}
