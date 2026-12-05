//! `TDataStd_NamedData` string / integer / real containers.
//!
//! `STEPCAFControl_Reader::ReadMetadata` fills all three
//! (`STEPCAFControl_Reader.cxx:7044-7186`: `SetString`, `SetReal`,
//! `SetInteger`), and `STEPCAFControl_Writer::writeMetadataForLabel` walks the
//! same three containers in that order (`STEPCAFControl_Writer.cxx:1845-1903`).

use std::collections::BTreeMap;

/// `TDataStd_NamedData` payload.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct NamedData {
    /// `GetStringsContainer`.
    pub strings: BTreeMap<String, String>,
    /// `GetIntegersContainer`.
    pub integers: BTreeMap<String, i64>,
    /// `GetRealsContainer`.
    pub reals: BTreeMap<String, f64>,
}

impl NamedData {
    pub fn is_empty(&self) -> bool {
        self.strings.is_empty() && self.integers.is_empty() && self.reals.is_empty()
    }

    /// `SetString` (`hxx`).
    pub fn set_string(&mut self, key: &str, value: &str) {
        self.strings.insert(key.to_string(), value.to_string());
    }

    /// `SetInteger` (`hxx`).
    pub fn set_integer(&mut self, key: &str, value: i64) {
        self.integers.insert(key.to_string(), value);
    }

    /// `SetReal` (`TDataStd_NamedData.cxx:322-344` shows the same shape for
    /// `SetString`: the three containers are independent, so a key may exist in
    /// more than one of them).
    pub fn set_real(&mut self, key: &str, value: f64) {
        self.reals.insert(key.to_string(), value);
    }
}
