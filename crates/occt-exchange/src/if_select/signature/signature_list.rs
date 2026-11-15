//! `IFSelect_SignatureList` (`IFSelect_SignatureList.hxx`).

use std::collections::BTreeMap;

use crate::if_select::graph::EntityId;

/// `IFSelect_SignatureList`.
#[derive(Debug, Clone)]
pub struct SignatureList {
    with_list: bool,
    mode_sign_only: bool,
    last_value: String,
    counts: BTreeMap<String, i32>,
    entities: BTreeMap<String, Vec<EntityId>>,
    nb_nulls: i32,
    name: String,
}

impl SignatureList {
    /// `IFSelect_SignatureList(withlist)` (`hxx:46`).
    pub fn new(with_list: bool) -> Self {
        Self {
            with_list,
            mode_sign_only: false,
            last_value: String::new(),
            counts: BTreeMap::new(),
            entities: BTreeMap::new(),
            nb_nulls: 0,
            name: String::new(),
        }
    }

    pub fn set_list(&mut self, with_list: bool) {
        self.with_list = with_list;
    }

    pub fn mode_sign_only(&self) -> bool {
        self.mode_sign_only
    }

    pub fn set_mode_sign_only(&mut self, mode: bool) {
        self.mode_sign_only = mode;
    }

    pub fn clear(&mut self) {
        self.counts.clear();
        self.entities.clear();
        self.nb_nulls = 0;
        self.last_value.clear();
    }

    /// `Add` (`hxx:60-69`).
    pub fn add(&mut self, ent: Option<EntityId>, sign: &str) {
        if self.mode_sign_only {
            self.last_value = sign.to_string();
            return;
        }
        if sign.is_empty() {
            self.nb_nulls += 1;
            return;
        }
        *self.counts.entry(sign.to_string()).or_insert(0) += 1;
        if self.with_list {
            if let Some(id) = ent {
                self.entities.entry(sign.to_string()).or_default().push(id);
            }
        }
    }

    pub fn last_value(&self) -> &str {
        &self.last_value
    }

    pub fn list(&self, root: &str) -> Vec<String> {
        self.counts
            .keys()
            .filter(|k| root.is_empty() || k.starts_with(root))
            .cloned()
            .collect()
    }

    pub fn has_entities(&self) -> bool {
        self.with_list
    }

    pub fn nb_nulls(&self) -> i32 {
        self.nb_nulls
    }

    pub fn nb_times(&self, sign: &str) -> i32 {
        self.counts.get(sign).copied().unwrap_or(0)
    }

    pub fn set_name(&mut self, name: &str) {
        self.name = name.to_string();
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// Entities recorded for a signature value (`Entities`).
    pub fn entities_of(&self, sign: &str) -> Option<&[EntityId]> {
        self.entities.get(sign).map(|v| v.as_slice())
    }
}

impl Default for SignatureList {
    fn default() -> Self {
        Self::new(false)
    }
}
