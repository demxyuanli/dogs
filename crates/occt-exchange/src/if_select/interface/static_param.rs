//! `Interface_Static` (`Interface_Static.cxx` / `Interface_StaticStandards.cxx`).
//!
//! Global named static parameters (string / int / real / enum) with family,
//! wild-card, integer/real limits, unit def, and update flag.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// Static value kinds (`Interface_ParamType`-like for Static).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StaticKind {
    Text,
    Integer,
    Real,
    Enum,
    Ident,
    Misc,
}

#[derive(Debug, Clone)]
struct StaticEntry {
    family: String,
    kind: StaticKind,
    value: String,
    def: String,
    label: String,
    wild: Option<String>,
    enums: Vec<String>,
    enum_start: i32,
    enum_match: bool,
    imin: Option<i32>,
    imax: Option<i32>,
    rmin: Option<f64>,
    rmax: Option<f64>,
    unit: String,
    update: bool,
    satisfies_name: String,
}

fn table() -> &'static Mutex<HashMap<String, StaticEntry>> {
    static T: OnceLock<Mutex<HashMap<String, StaticEntry>>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(HashMap::new()))
}

static STANDARDS_DONE: OnceLock<Mutex<bool>> = OnceLock::new();

/// `Interface_Static` facade (`Init` / `Set` / `IsPresent` / getters).
pub struct Static;

impl Static {
    /// `Init(family, name, type, init)` (`cxx:154-185`).
    pub fn init_family(family: &str, name: &str, kind: StaticKind, def: &str) -> bool {
        if name.is_empty() {
            return false;
        }
        let mut t = table().lock().unwrap();
        if t.contains_key(name) {
            return false;
        }
        t.insert(
            name.to_string(),
            StaticEntry {
                family: family.to_string(),
                kind,
                value: def.to_string(),
                def: def.to_string(),
                label: String::new(),
                wild: None,
                enums: Vec::new(),
                enum_start: 0,
                enum_match: false,
                imin: None,
                imax: None,
                rmin: None,
                rmax: None,
                unit: String::new(),
                update: true,
                satisfies_name: String::new(),
            },
        );
        true
    }

    pub fn init(name: &str, kind: StaticKind, def: &str) -> bool {
        Self::init_family("", name, kind, def)
    }

    /// `Init` with char type (`cxx:187-290`).
    pub fn init_char(family: &str, name: &str, type_c: char, init: &str) -> bool {
        if type_c == '&' {
            return Self::edit_limit(name, init);
        }
        let kind = match type_c {
            'e' => StaticKind::Enum,
            'i' => StaticKind::Integer,
            'o' => StaticKind::Ident,
            'p' | 't' => StaticKind::Text,
            'r' => StaticKind::Real,
            '=' => StaticKind::Misc,
            _ => return false,
        };
        if kind == StaticKind::Misc {
            // Copy from another static named by `init`.
            let mut t = table().lock().unwrap();
            let other = t.get(init).cloned();
            let Some(other) = other else {
                return false;
            };
            if t.contains_key(name) {
                return false;
            }
            let mut item = other;
            item.family = family.to_string();
            t.insert(name.to_string(), item);
            return true;
        }
        Self::init_family(family, name, kind, init)
    }

    /// `&` edition arm (`cxx:216-270`): `imin`/`imax`/`rmin`/`rmax`/`unit`/`enum`/`ematch`/`eval`.
    fn edit_limit(name: &str, init: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        let iblc = init.find(' ').map(|i| i + 1).unwrap_or(init.len());
        let var = init.get(iblc..).unwrap_or("").trim();
        let bytes = init.as_bytes();
        if bytes.len() >= 3 && bytes[0] == b'i' && bytes[2] == b'i' {
            e.imin = var.parse().ok();
        } else if bytes.len() >= 3 && bytes[0] == b'i' && bytes[2] == b'a' {
            e.imax = var.parse().ok();
        } else if bytes.len() >= 3 && bytes[0] == b'r' && bytes[2] == b'i' {
            e.rmin = var.parse().ok();
        } else if bytes.len() >= 3 && bytes[0] == b'r' && bytes[2] == b'a' {
            e.rmax = var.parse().ok();
        } else if bytes.first() == Some(&b'u') {
            e.unit = var.to_string();
        } else if bytes.len() >= 2 && bytes[0] == b'e' && bytes[1] == b'm' {
            e.enum_start = var.parse().unwrap_or(0);
            e.enum_match = true;
        } else if bytes.len() >= 2 && bytes[0] == b'e' && bytes[1] == b'n' {
            e.enum_start = var.parse().unwrap_or(0);
            e.enum_match = false;
        } else if bytes.len() >= 2 && bytes[0] == b'e' && bytes[1] == b'v' {
            e.enums.push(var.to_string());
        } else {
            return false;
        }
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
                family: String::new(),
                kind: StaticKind::Enum,
                value: def.to_string(),
                def: def.to_string(),
                label: String::new(),
                wild: None,
                enums: values.iter().map(|s| (*s).to_string()).collect(),
                enum_start: 0,
                enum_match: false,
                imin: None,
                imax: None,
                rmin: None,
                rmax: None,
                unit: String::new(),
                update: true,
                satisfies_name: String::new(),
            },
        );
        true
    }

    pub fn is_present(name: &str) -> bool {
        table().lock().unwrap().contains_key(name)
    }

    /// `IsSet` (`cxx:430-447`).
    pub fn is_set(name: &str, proper: bool) -> bool {
        let t = table().lock().unwrap();
        let Some(item) = t.get(name) else {
            return false;
        };
        if !item.value.is_empty() || item.value == item.def {
            // IsSetValue: non-default or explicitly set — treat non-empty as set.
            if !item.value.is_empty() {
                return true;
            }
        }
        if proper {
            return false;
        }
        if let Some(w) = &item.wild {
            if let Some(wild) = t.get(w) {
                return !wild.value.is_empty();
            }
        }
        false
    }

    pub fn set_cval(name: &str, val: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        if e.kind == StaticKind::Enum && !e.enums.is_empty() && !e.enums.iter().any(|v| v == val) {
            // Allow numeric enum index as string.
            if let Ok(idx) = val.parse::<i32>() {
                let pos = idx - e.enum_start;
                if pos < 0 || pos as usize >= e.enums.len() {
                    return false;
                }
            } else {
                return false;
            }
        }
        if e.kind == StaticKind::Integer {
            if let Ok(v) = val.parse::<i32>() {
                if let Some(lo) = e.imin {
                    if v < lo {
                        return false;
                    }
                }
                if let Some(hi) = e.imax {
                    if v > hi {
                        return false;
                    }
                }
            }
        }
        if e.kind == StaticKind::Real {
            if let Ok(v) = val.parse::<f64>() {
                if let Some(lo) = e.rmin {
                    if v < lo {
                        return false;
                    }
                }
                if let Some(hi) = e.rmax {
                    if v > hi {
                        return false;
                    }
                }
            }
        }
        e.value = val.to_string();
        e.update = false;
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

    pub fn family(name: &str) -> String {
        table()
            .lock()
            .unwrap()
            .get(name)
            .map(|e| e.family.clone())
            .unwrap_or_default()
    }

    pub fn label(name: &str) -> String {
        table()
            .lock()
            .unwrap()
            .get(name)
            .map(|e| e.label.clone())
            .unwrap_or_default()
    }

    pub fn set_label(name: &str, label: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        e.label = label.to_string();
        true
    }

    pub fn reset(name: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        e.value = e.def.clone();
        e.update = true;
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

    pub fn wild(name: &str) -> Option<String> {
        table()
            .lock()
            .unwrap()
            .get(name)
            .and_then(|e| e.wild.clone())
    }

    pub fn set_uptodate(name: &str) -> bool {
        let mut t = table().lock().unwrap();
        let Some(e) = t.get_mut(name) else {
            return false;
        };
        e.update = true;
        true
    }

    pub fn updated_status(name: &str) -> bool {
        table()
            .lock()
            .unwrap()
            .get(name)
            .map(|e| e.update)
            .unwrap_or(false)
    }

    /// `CDef` (`cxx:304-379`).
    pub fn cdef(name: &str, part: &str) -> String {
        if part.is_empty() {
            return String::new();
        }
        let t = table().lock().unwrap();
        let Some(stat) = t.get(name) else {
            return String::new();
        };
        if part.starts_with("fa") {
            return stat.family.clone();
        }
        if part.starts_with("la") {
            return stat.label.clone();
        }
        if part.starts_with("sa") {
            return stat.satisfies_name.clone();
        }
        if part.starts_with("ty") {
            return match stat.kind {
                StaticKind::Integer => "integer".into(),
                StaticKind::Real => "real".into(),
                StaticKind::Text => "text".into(),
                StaticKind::Enum => "enum".into(),
                _ => "?type?".into(),
            };
        }
        if part.starts_with('e') {
            let mut nume = 0i32;
            for tok in part.split_whitespace().skip(1) {
                if let Ok(n) = tok.parse() {
                    nume = n;
                }
            }
            let idx = (nume - stat.enum_start) as usize;
            return stat.enums.get(idx).cloned().unwrap_or_default();
        }
        if part.starts_with('i') {
            let lim = if part.as_bytes().get(2) == Some(&b'a') {
                stat.imax
            } else {
                stat.imin
            };
            return lim.map(|v| v.to_string()).unwrap_or_default();
        }
        if part.starts_with('r') {
            let lim = if part.as_bytes().get(2) == Some(&b'a') {
                stat.rmax
            } else {
                stat.rmin
            };
            return lim.map(|v| v.to_string()).unwrap_or_default();
        }
        if part.starts_with('u') {
            return stat.unit.clone();
        }
        String::new()
    }

    /// `IDef` (`cxx:381-426`).
    pub fn idef(name: &str, part: &str) -> i32 {
        if part.is_empty() {
            return 0;
        }
        let t = table().lock().unwrap();
        let Some(stat) = t.get(name) else {
            return 0;
        };
        if part.starts_with('i') {
            let lim = if part.as_bytes().get(2) == Some(&b'a') {
                stat.imax
            } else {
                stat.imin
            };
            return lim.unwrap_or(0);
        }
        if part.starts_with('e') {
            let start = stat.enum_start;
            let end = start + stat.enums.len() as i32 - 1;
            match part.as_bytes().get(1) {
                Some(b's') => return start,
                Some(b'c') => return end - start + 1,
                Some(b'm') => return if stat.enum_match { 1 } else { 0 },
                Some(b'v') => {
                    let vale = part.split_whitespace().nth(1).unwrap_or("");
                    if let Some(pos) = stat.enums.iter().position(|e| e == vale) {
                        return start + pos as i32;
                    }
                    return -1;
                }
                _ => {}
            }
        }
        0
    }

    pub fn enum_val(name: &str, num: i32) -> String {
        Self::cdef(name, &format!("e {num}"))
    }

    pub fn items() -> Vec<String> {
        table().lock().unwrap().keys().cloned().collect()
    }

    pub fn items_of_family(family: &str) -> Vec<String> {
        table()
            .lock()
            .unwrap()
            .iter()
            .filter(|(_, e)| e.family == family)
            .map(|(k, _)| k.clone())
            .collect()
    }

    /// `Interface_Static::Standards` (`Interface_StaticStandards.cxx:22-104`).
    pub fn standards() {
        let flag = STANDARDS_DONE.get_or_init(|| Mutex::new(false));
        let mut done = flag.lock().unwrap();
        if *done {
            return;
        }
        *done = true;
        drop(done);

        let _ = Self::init_char("XSTEP", "read.precision.mode", 'e', "");
        let _ = Self::init_char("XSTEP", "read.precision.mode", '&', "ematch 0");
        let _ = Self::init_char("XSTEP", "read.precision.mode", '&', "eval File");
        let _ = Self::init_char("XSTEP", "read.precision.mode", '&', "eval User");
        let _ = Self::set_ival("read.precision.mode", 0);

        let _ = Self::init_char("XSTEP", "read.precision.val", 'r', "1.e-03");

        let _ = Self::init_char("XSTEP", "read.maxprecision.mode", 'e', "");
        let _ = Self::init_char("XSTEP", "read.maxprecision.mode", '&', "ematch 0");
        let _ = Self::init_char("XSTEP", "read.maxprecision.mode", '&', "eval Preferred");
        let _ = Self::init_char("XSTEP", "read.maxprecision.mode", '&', "eval Forced");
        let _ = Self::set_ival("read.maxprecision.mode", 0);

        let _ = Self::init_char("XSTEP", "read.maxprecision.val", 'r', "1.");
        let _ = Self::init_char("XSTEP", "read.encoderegularity.angle", 'r', "0.01");

        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", 'e', "");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "ematch -3");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval 3DUse_Forced");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval 2DUse_Forced");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval ?");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval Default");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval ?");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval 2DUse_Preferred");
        let _ = Self::init_char("XSTEP", "read.surfacecurve.mode", '&', "eval 3DUse_Preferred");
        let _ = Self::set_ival("read.surfacecurve.mode", 0);

        let _ = Self::init_char("XSTEP", "write.precision.mode", 'e', "");
        let _ = Self::init_char("XSTEP", "write.precision.mode", '&', "ematch -1");
        let _ = Self::init_char("XSTEP", "write.precision.mode", '&', "eval Min");
        let _ = Self::init_char("XSTEP", "write.precision.mode", '&', "eval Average");
        let _ = Self::init_char("XSTEP", "write.precision.mode", '&', "eval Max");
        let _ = Self::init_char("XSTEP", "write.precision.mode", '&', "eval User");
        let _ = Self::set_ival("write.precision.mode", 0);

        let _ = Self::init_char("XSTEP", "write.precision.val", 'r', "1.e-03");

        let _ = Self::init_char("XSTEP", "write.surfacecurve.mode", 'e', "");
        let _ = Self::init_char("XSTEP", "write.surfacecurve.mode", '&', "ematch 0");
        let _ = Self::init_char("XSTEP", "write.surfacecurve.mode", '&', "eval Off");
        let _ = Self::init_char("XSTEP", "write.surfacecurve.mode", '&', "eval On");
        let _ = Self::set_ival("write.surfacecurve.mode", 1);
    }

    /// Residual `init_standards` kept for prior callers.
    pub fn init_standards() {
        Self::standards();
        let _ = Self::init("read.iges.onlyvisible", StaticKind::Integer, "0");
        let _ = Self::init("read.step.product.mode", StaticKind::Integer, "1");
        let _ = Self::init("write.step.schema", StaticKind::Text, "AP214IS");
        // `STEPControl_Controller.cxx:151-164` default MM.
        let _ = Self::init("write.step.unit", StaticKind::Text, "MM");
        let _ = Self::init("xstep.cascade.unit", StaticKind::Text, "MM");
    }
}
