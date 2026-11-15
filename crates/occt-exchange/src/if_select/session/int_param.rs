//! `IFSelect_IntParam` (`IFSelect_IntParam.cxx`).

use std::sync::Mutex;

/// Minimal Static integer table stand-in (`Interface_Static` UNPORTED).
static STATICS: Mutex<Vec<(String, i32)>> = Mutex::new(Vec::new());

/// `IFSelect_IntParam`.
#[derive(Debug, Clone, Default)]
pub struct IntParam {
    val: i32,
    static_name: String,
}

impl IntParam {
    pub fn new() -> Self {
        Self::default()
    }

    /// `SetStaticName` (`cxx:25-29`).
    pub fn set_static_name(&mut self, name: &str) {
        self.static_name.clear();
        self.static_name.push_str(name);
    }

    pub fn static_name(&self) -> &str {
        &self.static_name
    }

    /// `Value` (`cxx:31-42`).
    pub fn value(&self) -> i32 {
        if self.static_name.is_empty() {
            return self.val;
        }
        let guard = STATICS.lock().unwrap_or_else(|e| e.into_inner());
        for (n, v) in guard.iter() {
            if n == &self.static_name {
                return *v;
            }
        }
        self.val
    }

    /// `SetValue` (`cxx:44-56`).
    pub fn set_value(&mut self, val: i32) {
        self.val = val;
        if self.static_name.is_empty() {
            return;
        }
        let mut guard = STATICS.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(slot) = guard.iter_mut().find(|(n, _)| n == &self.static_name) {
            slot.1 = val;
        }
    }
}
