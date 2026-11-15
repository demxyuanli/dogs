//! `Interface_Static` (`Interface_Static.cxx`).
//!
//! Global named static parameters (string / int / real / enum).

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// Static value kinds (`Interface_ParamType`-like for Static).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StaticKind {
    Text,
    Integer,
    Real,
    Enum,
}

#[derive(Debug, Clone)]
struct StaticEntry {
    kind: StaticKind,
    value: String,
    def: String,
    wild: Option<String>,
    enums: Vec<String>,
}

fn table() -> &'static Mutex<HashMap<String, StaticEntry>> {
    static T: OnceLock<Mutex<HashMap<String, StaticEntry>>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(HashMap::new()))
}

/// `Interface_Static` facade (`Init` / `Set` / `IsPresent` / getters).
pub struct Static;

impl Static {
    pub fn init(name: &str, kind: StaticKind, def: &str) -> bool {
        let mut t = table().lock().unwrap();
        if t.contains_key(name) {
            return false;
        }
        t.insert(
            name.to_string(),
            StaticEntry {
                kind,
                value: def.to_string(),
                def: def.to_string(),
                wild: None,
                enums: Vec::new(),
            },
        );
        true
    }

    pub fn init_enum(name: &str, def: &str, values: &[&str]) -> bool {
        let mut t = table().lock().unwrap();
        if t.contains_key(name) {
            return false;
        }
        t.insert(
            name.to_string(),
            StaticEntry {
                kind: StaticKind::Enum,
                value: def.to_string(),
                def: def.to_string(),
                wild: None,
                enums: values.iter().map(|s| (*s).to_string()).collect(),
            },
        );
        true
    }

    pub fn is_present(name: &str) -> bool {
        table().lock().unwrap().contains_key(name)
    }

    pub fn set_cval(name: &str, val: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        if e.kind == StaticKind::Enum && !e.enums.is_empty() && !e.enums.iter().any(|v| v == val) {
            return false;
        }
        e.value = val.to_string();
        true
    }

    pub fn set_ival(name: &str, val: i32) -> bool {
        Self::set_cval(name, &val.to_string())
    }

    pub fn set_rval(name: &str, val: f64) -> bool {
        Self::set_cval(name, &val.to_string())
    }

    pub fn cval(name: &str) -> String {
        table()
            .lock()
            .unwrap()
            .get(name)
            .map(|e| e.value.clone())
            .unwrap_or_default()
    }

    pub fn ival(name: &str) -> i32 {
        Self::cval(name).parse().unwrap_or(0)
    }

    pub fn rval(name: &str) -> f64 {
        Self::cval(name).parse().unwrap_or(0.0)
    }

    pub fn kind(name: &str) -> Option<StaticKind> {
        table().lock().unwrap().get(name).map(|e| e.kind)
    }

    pub fn reset(name: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        e.value = e.def.clone();
        true
    }

    pub fn set_wild(name: &str, wild: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        e.wild = Some(wild.to_string());
        true
    }

    pub fn items() -> Vec<String> {
        table().lock().unwrap().keys().cloned().collect()
    }

    /// `Interface_StaticStandards` residual — register common exchange keys.
    pub fn init_standards() {
        let _ = Self::init("read.precision.mode", StaticKind::Integer, "0");
        let _ = Self::init("read.precision.val", StaticKind::Real, "0.0001");
        let _ = Self::init("write.precision.mode", StaticKind::Integer, "0");
        let _ = Self::init("write.precision.val", StaticKind::Real, "0.0001");
        let _ = Self::init("read.iges.onlyvisible", StaticKind::Integer, "0");
        let _ = Self::init("read.step.product.mode", StaticKind::Integer, "1");
        let _ = Self::init("write.step.schema", StaticKind::Text, "AP214IS");
        let _ = Self::init("xstep.cascade.unit", StaticKind::Text, "MM");
        let _ = Self::init_enum("read.surfacecurve.mode", "0", &["0", "1", "2", "3"]);
    }
}
