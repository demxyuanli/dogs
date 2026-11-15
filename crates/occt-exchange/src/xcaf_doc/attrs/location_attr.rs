//! `XCAFDoc_Location` (`XCAFDoc_Location.cxx`).

use occt_core::toploc::TopLocLocation;

use super::super::label::XcafDocument;

/// `XCAFDoc_Location::Set(L, loc)` (`cxx`).
pub fn set(doc: &mut XcafDocument, lab: usize, loc: TopLocLocation) {
    if let Some(l) = doc.get_mut(lab) {
        l.location = Some(loc);
        l.alive = true;
    }
}

pub fn get(doc: &XcafDocument, lab: usize) -> Option<TopLocLocation> {
    doc.get(lab).and_then(|l| l.location.clone())
}
