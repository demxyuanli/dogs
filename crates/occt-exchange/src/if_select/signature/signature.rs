//! `IFSelect_Signature` (`IFSelect_Signature.hxx` / `.cxx`).

use std::sync::Mutex;

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;

/// Thread-local style buffer for `IntValue` (`cxx:25`, `144-173`).
static INT_VALUE_BUF: Mutex<String> = Mutex::new(String::new());

/// `IFSelect_Signature` — characteristic string for an entity.
pub trait Signature: Send + Sync {
    fn name(&self) -> &str;

    /// `Value(ent, model)`.
    fn value(&self, ent: EntityId, model: &dyn InterfaceModel) -> String;

    fn label(&self) -> String {
        format!("Signature : {}", self.name())
    }

    /// `Matches` (`cxx:99-106`).
    fn matches(&self, ent: EntityId, model: &dyn InterfaceModel, text: &str, exact: bool) -> bool {
        match_value(&self.value(ent, model), text, exact)
    }
}

/// `MatchValue` (`cxx:108-142`).
pub fn match_value(val: &str, text: &str, exact: bool) -> bool {
    if exact {
        return val == text;
    }
    if text.is_empty() {
        return true;
    }
    let car_deb = text.chars().next().unwrap();
    let ln = text.chars().count();
    let val_chars: Vec<char> = val.chars().collect();
    let text_chars: Vec<char> = text.chars().collect();
    if val_chars.len() < ln {
        return false;
    }
    let lnt = val_chars.len() - ln;
    for i in 0..=lnt {
        if val_chars[i] == car_deb {
            let mut res = true;
            for j in 1..ln {
                if val_chars[i + j] != text_chars[j] {
                    res = false;
                    break;
                }
            }
            if res {
                return true;
            }
        }
    }
    false
}

/// `IntValue` (`cxx:144-173`).
pub fn int_value(val: i32) -> String {
    match val {
        0 => "0".to_string(),
        1 => "1".to_string(),
        2 => "2".to_string(),
        3 => "3".to_string(),
        4 => "4".to_string(),
        5 => "5".to_string(),
        6 => "6".to_string(),
        7 => "7".to_string(),
        8 => "8".to_string(),
        9 => "9".to_string(),
        _ => {
            let mut buf = INT_VALUE_BUF.lock().unwrap_or_else(|e| e.into_inner());
            *buf = format!("{val}");
            buf.clone()
        }
    }
}

/// Base fields shared by concrete Signature types (`thename`, `thecasi`, cases).
#[derive(Debug, Clone)]
pub struct SignatureBase {
    pub name: String,
    /// `thecasi[0..3]` — int-case flags / min / max.
    pub casi: [i32; 3],
    pub cases: Vec<String>,
}

impl SignatureBase {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            casi: [0, 0, 0],
            cases: Vec::new(),
        }
    }

    /// `SetIntCase` (`cxx:33-49`).
    pub fn set_int_case(&mut self, has_min: bool, val_min: i32, has_max: bool, val_max: i32) {
        self.casi[0] = 1;
        if has_min {
            self.casi[0] += 2;
            self.casi[1] = val_min;
        }
        if has_max {
            self.casi[0] += 4;
            self.casi[2] = val_max;
        }
    }

    /// `IsIntCase` (`cxx:51-70`).
    pub fn is_int_case(&self) -> Option<(bool, i32, bool, i32)> {
        if self.casi[0] == 0 {
            return None;
        }
        let mut has_min = false;
        let mut has_max = false;
        let mut val_min = 0;
        let mut val_max = 0;
        if self.casi[0] & 2 != 0 {
            has_min = true;
            val_min = self.casi[1];
        }
        if self.casi[0] & 4 != 0 {
            has_max = true;
            val_max = self.casi[2];
        }
        Some((has_min, val_min, has_max, val_max))
    }

    /// `AddCase` (`cxx:72-80`).
    pub fn add_case(&mut self, acase: &str) {
        self.cases.push(acase.to_string());
    }
}
