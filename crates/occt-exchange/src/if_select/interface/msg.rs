//! `Interface_MSG` (`Interface_MSG.cxx`).
//!
//! Message key translation with optional sprintf-style variable inserts.
//! Dictionary load from `@key` / value line pairs.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

fn dictionary() -> &'static Mutex<HashMap<String, String>> {
    static DICT: OnceLock<Mutex<HashMap<String, String>>> = OnceLock::new();
    DICT.get_or_init(|| Mutex::new(HashMap::new()))
}

fn trace_fails() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(false))
}

fn translated() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(true))
}

/// `Interface_MSG` — key lookup + formatted value.
#[derive(Debug, Clone)]
pub struct Msg {
    key: String,
    value: String,
    original: String,
    edited: bool,
}

impl Msg {
    /// `Interface_MSG(key)` (`cxx` key-only ctor).
    pub fn new(key: &str) -> Self {
        let translated_text = translate(key);
        let edited = translated_text != key;
        Self {
            key: key.to_string(),
            value: translated_text.clone(),
            original: key.to_string(),
            edited,
        }
    }

    /// Key + one integer (`%d`).
    pub fn with_i1(key: &str, i1: i32) -> Self {
        let base = translate(key);
        let value = sprintf_i1(&base, i1);
        Self {
            key: key.to_string(),
            original: base,
            value,
            edited: true,
        }
    }

    /// Key + two integers.
    pub fn with_i2(key: &str, i1: i32, i2: i32) -> Self {
        let base = translate(key);
        let value = sprintf_i2(&base, i1, i2);
        Self {
            key: key.to_string(),
            original: base,
            value,
            edited: true,
        }
    }

    /// Key + one real (`intervals` rounds when >= 0).
    pub fn with_r1(key: &str, r1: f64, intervals: i32) -> Self {
        let base = translate(key);
        let r = if intervals >= 0 {
            intervals_round(r1, intervals)
        } else {
            r1
        };
        let value = sprintf_r1(&base, r);
        Self {
            key: key.to_string(),
            original: base,
            value,
            edited: true,
        }
    }

    /// Key + one string.
    pub fn with_str(key: &str, s: &str) -> Self {
        let base = translate(key);
        let value = sprintf_s1(&base, s);
        Self {
            key: key.to_string(),
            original: base,
            value,
            edited: true,
        }
    }

    /// Key + int then string.
    pub fn with_i_str(key: &str, ival: i32, s: &str) -> Self {
        let base = translate(key);
        let value = sprintf_i_s(&base, ival, s);
        Self {
            key: key.to_string(),
            original: base,
            value,
            edited: true,
        }
    }

    pub fn key(&self) -> &str {
        &self.key
    }

    pub fn value(&self) -> &str {
        &self.value
    }

    pub fn original(&self) -> &str {
        &self.original
    }

    pub fn is_edited(&self) -> bool {
        self.edited
    }

    /// `Interface_MSG::Read` file format: `@` key line then value line (`cxx` Read).
    pub fn read(text: &str) -> usize {
        let mut dict = dictionary().lock().unwrap();
        let mut n = 0usize;
        let mut lines = text.lines().peekable();
        while let Some(line) = lines.next() {
            let t = line.trim();
            if t.is_empty() || t.starts_with("@@") {
                continue;
            }
            if let Some(rest) = t.strip_prefix('@') {
                let key = rest.trim().to_string();
                if let Some(val) = lines.next() {
                    dict.insert(key, val.to_string());
                    n += 1;
                }
            }
        }
        n
    }

    /// Record a translation.
    pub fn record(key: &str, item: &str) {
        dictionary()
            .lock()
            .unwrap()
            .insert(key.to_string(), item.to_string());
    }

    /// `IsKey` — recorded?
    pub fn is_key(key: &str) -> bool {
        dictionary().lock().unwrap().contains_key(key)
    }

    pub fn set_trace(on: bool) {
        *trace_fails().lock().unwrap() = on;
    }

    pub fn set_translated(on: bool) {
        *translated().lock().unwrap() = on;
    }

    /// `Intervals` rounding helper (`cxx` Intervals).
    pub fn intervals(val: f64, order: i32) -> f64 {
        intervals_round(val, order)
    }

    /// Dump dictionary size.
    pub fn nb_recorded() -> usize {
        dictionary().lock().unwrap().len()
    }

    /// Print recorded keys (debug).
    pub fn print_trace() -> Vec<(String, String)> {
        dictionary()
            .lock()
            .unwrap()
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect()
    }
}

fn translate(key: &str) -> String {
    if !*translated().lock().unwrap() {
        return key.to_string();
    }
    let dict = dictionary().lock().unwrap();
    match dict.get(key) {
        Some(v) => v.clone(),
        None => {
            if *trace_fails().lock().unwrap() {
                eprintln!("Interface_MSG missing key: {key}");
            }
            key.to_string()
        }
    }
}

fn sprintf_i1(fmt: &str, i1: i32) -> String {
    if let Some((a, b)) = fmt.split_once("%d") {
        format!("{a}{i1}{b}")
    } else {
        format!("{fmt}{i1}")
    }
}

fn sprintf_i2(fmt: &str, i1: i32, i2: i32) -> String {
    let mut s = fmt.to_string();
    if let Some(pos) = s.find("%d") {
        s.replace_range(pos..pos + 2, &i1.to_string());
    }
    if let Some(pos) = s.find("%d") {
        s.replace_range(pos..pos + 2, &i2.to_string());
    }
    s
}

fn sprintf_r1(fmt: &str, r1: f64) -> String {
    for token in ["%f", "%e", "%g", "%F", "%E", "%G"] {
        if let Some((a, b)) = fmt.split_once(token) {
            return format!("{a}{r1}{b}");
        }
    }
    format!("{fmt}{r1}")
}

fn sprintf_s1(fmt: &str, s: &str) -> String {
    if let Some((a, b)) = fmt.split_once("%s") {
        format!("{a}{s}{b}")
    } else {
        format!("{fmt}{s}")
    }
}

fn sprintf_i_s(fmt: &str, i: i32, s: &str) -> String {
    let mut out = fmt.to_string();
    if let Some(pos) = out.find("%d") {
        out.replace_range(pos..pos + 2, &i.to_string());
    }
    if let Some(pos) = out.find("%s") {
        out.replace_range(pos..pos + 2, s);
    }
    out
}

fn intervals_round(val: f64, order: i32) -> f64 {
    if order < 0 {
        return val;
    }
    let base = 10f64.powi(order);
    if base == 0.0 {
        return val;
    }
    (val / base).round() * base
}
