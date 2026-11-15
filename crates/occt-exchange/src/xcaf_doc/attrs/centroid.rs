//! `XCAFDoc_Centroid` (`XCAFDoc_Centroid.cxx`).

use occt_core::gp::GpPnt;

use super::super::label::XcafDocument;

pub fn set(doc: &mut XcafDocument, lab: usize, p: GpPnt) {
    if let Some(l) = doc.get_mut(lab) {
        l.centroid = Some((p.x(), p.y(), p.z()));
        l.alive = true;
    }
}

pub fn get(doc: &XcafDocument, lab: usize) -> Option<GpPnt> {
    doc.get(lab)
        .and_then(|l| l.centroid)
        .map(|(x, y, z)| GpPnt::new(x, y, z))
}
