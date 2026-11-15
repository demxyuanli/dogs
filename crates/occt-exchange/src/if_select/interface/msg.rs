//! `Interface_MSG` (`Interface_MSG.cxx`).
//!
//! Message key translation with optional sprintf-style variable inserts.
//! Dictionary load from `@key` / value line pairs; Intervalled / TDate / NDate /
//! Blanks / Write / PrintTrace residuals.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

fn dictionary() -> &'static Mutex<HashMap<String, String>> {
    static DICT: OnceLock<Mutex<HashMap<String, String>>> = OnceLock::new();
    DICT.get_or_init(|| Mutex::new(HashMap::new()))
}

fn miss_list() -> &'static Mutex<HashMap<String, i32>> {
    static L: OnceLock<Mutex<HashMap<String, i32>>> = OnceLock::new();
    L.get_or_init(|| Mutex::new(HashMap::new()))
}

fn dup_list() -> &'static Mutex<Vec<(String, String)>> {
    static D: OnceLock<Mutex<Vec<(String, String)>>> = OnceLock::new();
    D.get_or_init(|| Mutex::new(Vec::new()))
}

fn trace_fails() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(false))
}

fn record_misses() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(false))
}

fn translated() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(true))
}

fn raise_on_miss() -> &'static Mutex<bool> {
    static T: OnceLock<Mutex<bool>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(false))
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
            Self::intervalled(r1, intervals, false)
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
        let mut pending_key: Option<String> = None;
        while let Some(line) = lines.next() {
            let t = line.trim_end();
            if t.is_empty() || t.starts_with("@@") {
                continue;
            }
            if let Some(rest) = t.strip_prefix('@') {
                pending_key = Some(rest.to_string());
            } else if let Some(key) = pending_key.take() {
                dict.insert(key, t.to_string());
                n += 1;
            }
        }
        n
    }

    /// `Write` (`cxx:162-192`) — dump dictionary filtered by rootkey prefix.
    pub fn write(rootkey: &str) -> String {
        let dict = dictionary().lock().unwrap();
        let mut out = String::new();
        if !rootkey.is_empty() {
            out.push_str("@@ ROOT:");
            out.push_str(rootkey);
            out.push('\n');
        }
        let mut keys: Vec<_> = dict.keys().cloned().collect();
        keys.sort();
        for k in keys {
            if !k.starts_with(rootkey) {
                continue;
            }
            if let Some(v) = dict.get(&k) {
                out.push('@');
                out.push_str(&k);
                out.push('\n');
                out.push_str(v);
                out.push('\n');
            }
        }
        out
    }

    /// Record a translation (`cxx:237-269`).
    pub fn record(key: &str, item: &str) {
        let mut dict = dictionary().lock().unwrap();
        if dict.contains_key(key) {
            if *trace_fails().lock().unwrap() {
                eprintln!(" **  Interface_MSG:Record ?? {key} ** {item}  **");
            }
            if *record_misses().lock().unwrap() {
                dup_list()
                    .lock()
                    .unwrap()
                    .push((key.to_string(), item.to_string()));
            }
            dict.insert(key.to_string(), item.to_string());
        } else {
            dict.insert(key.to_string(), item.to_string());
        }
    }

    /// `IsKey` (`cxx:196-199`) — keys start with `^`.
    pub fn is_key(key: &str) -> bool {
        key.as_bytes().first() == Some(&b'^')
    }

    /// `SetTrace` (`cxx:271-275`).
    pub fn set_trace(toprint: bool, torecord: bool) {
        *trace_fails().lock().unwrap() = toprint;
        *record_misses().lock().unwrap() = torecord;
    }

    /// Backward-compatible single-flag trace.
    pub fn set_trace_print(on: bool) {
        *trace_fails().lock().unwrap() = on;
    }

    /// `SetMode` (`cxx:277-281`).
    pub fn set_mode(running: bool, raising: bool) {
        *translated().lock().unwrap() = running;
        *raise_on_miss().lock().unwrap() = raising;
    }

    pub fn set_translated(on: bool) {
        *translated().lock().unwrap() = on;
    }

    /// `Intervalled` (`cxx:312-468`).
    pub fn intervalled(val: f64, order: i32, upper: bool) -> f64 {
        let vl = if val > 0.0 { val } else { -val };
        let (mut bl, mut bu) = (1.0_f64, 1.0_f64);
        if vl >= 1.0 {
            bu = 10.0;
            for _ in 0..200 {
                if vl < bu {
                    break;
                }
                bl = bu;
                bu *= 10.0;
            }
        } else {
            bl = 0.1;
            for _ in 0..200 {
                if vl >= bl {
                    break;
                }
                bu = bl;
                bl /= 10.0;
            }
            if vl == 0.0 {
                return 0.0;
            }
        }
        let mut rst = vl / bl;
        if order <= 1 {
            rst = if upper { 10.0 } else { 1.0 };
        } else if order == 2 {
            rst = if rst <= 3.0 {
                if upper {
                    3.0
                } else {
                    1.0
                }
            } else if upper {
                10.0
            } else {
                3.0
            };
        } else if order == 3 {
            rst = if rst <= 2.0 {
                if upper {
                    2.0
                } else {
                    1.0
                }
            } else if rst <= 5.0 {
                if upper {
                    5.0
                } else {
                    2.0
                }
            } else if upper {
                10.0
            } else {
                5.0
            };
        } else if order == 4 {
            rst = if rst <= 2.0 {
                if upper {
                    2.0
                } else {
                    1.0
                }
            } else if rst <= 3.0 {
                if upper {
                    3.0
                } else {
                    2.0
                }
            } else if rst <= 6.0 {
                if upper {
                    6.0
                } else {
                    3.0
                }
            } else if upper {
                10.0
            } else {
                6.0
            };
        } else if order <= 6 {
            rst = if rst <= 1.5 {
                if upper {
                    1.5
                } else {
                    1.0
                }
            } else if rst <= 2.0 {
                if upper {
                    2.0
                } else {
                    1.5
                }
            } else if rst <= 3.0 {
                if upper {
                    3.0
                } else {
                    2.0
                }
            } else if rst <= 5.0 {
                if upper {
                    5.0
                } else {
                    3.0
                }
            } else if rst <= 7.0 {
                if upper {
                    7.0
                } else {
                    5.0
                }
            } else if upper {
                10.0
            } else {
                7.0
            };
        } else {
            rst = if rst <= 1.2 {
                if upper {
                    1.2
                } else {
                    1.0
                }
            } else if rst <= 1.5 {
                if upper {
                    1.5
                } else {
                    1.2
                }
            } else if rst <= 2.0 {
                if upper {
                    2.0
                } else {
                    1.5
                }
            } else if rst <= 2.5 {
                if upper {
                    2.5
                } else {
                    2.0
                }
            } else if rst <= 3.0 {
                if upper {
                    3.0
                } else {
                    2.5
                }
            } else if rst <= 4.0 {
                if upper {
                    4.0
                } else {
                    3.0
                }
            } else if rst <= 5.0 {
                if upper {
                    5.0
                } else {
                    4.0
                }
            } else if rst <= 6.0 {
                if upper {
                    6.0
                } else {
                    5.0
                }
            } else if rst <= 8.0 {
                if upper {
                    8.0
                } else {
                    6.0
                }
            } else if upper {
                10.0
            } else {
                8.0
            };
        }
        if val < 0.0 {
            -(bl * rst)
        } else {
            bl * rst
        }
    }

    /// Legacy `Intervals` rounding helper used by older call sites.
    pub fn intervals(val: f64, order: i32) -> f64 {
        if order < 0 {
            return val;
        }
        let base = 10f64.powi(order);
        if base == 0.0 {
            return val;
        }
        (val / base).round() * base
    }

    /// `TDate` (`cxx:472-523`) — format date fields; zero yy with non-zero ss
    /// would complete from system clock (UNPORTED wall-clock; leave zeros).
    pub fn tdate(yy: i32, mm: i32, dd: i32, hh: i32, mn: i32, ss: i32, format: &str) -> String {
        let (y2, m2, d2, h2, n2, s2) = (yy, mm, dd, hh, mn, ss);
        if format.is_empty() {
            return format!("{y2:04}-{m2:02}-{d2:02}:{h2:02}-{n2:02}-{s2:02}");
        }
        if (format.starts_with('c') || format.starts_with('C')) && format.as_bytes().get(1) == Some(&b':')
        {
            // Custom printf-like format after `c:` — approximate with default layout.
            let _ = &format[2..];
            return format!("{y2:04}-{m2:02}-{d2:02}:{h2:02}-{n2:02}-{s2:02}");
        }
        format!("{y2:04}-{m2:02}-{d2:02}:{h2:02}-{n2:02}-{s2:02}")
    }

    /// `NDate` (`cxx:525+`) — parse digits from mixed separators.
    pub fn ndate(text: &str) -> Option<(i32, i32, i32, i32, i32, i32)> {
        let mut yy = 0i32;
        let mut mm = 0;
        let mut dd = 0;
        let mut hh = 0;
        let mut mn = 0;
        let mut ss = 0;
        let mut num = 1i32;
        for ch in text.chars() {
            if ch.is_ascii_digit() {
                if num % 2 == 0 {
                    num += 1;
                }
                let digit = ch as i32 - 48;
                match num {
                    1 => yy = yy * 10 + digit,
                    3 => mm = mm * 10 + digit,
                    5 => dd = dd * 10 + digit,
                    7 => hh = hh * 10 + digit,
                    9 => mn = mn * 10 + digit,
                    11 => ss = ss * 10 + digit,
                    _ => {}
                }
            } else if num % 2 == 1 {
                num += 1;
            }
        }
        if yy == 0 && mm == 0 && dd == 0 {
            return None;
        }
        Some((yy, mm, dd, hh, mn, ss))
    }

    /// `Blanks` (`cxx` Blanks) — capped whitespace pad.
    pub fn blanks(n: i32) -> String {
        const MAX_BLANK: i32 = 76;
        let n = n.clamp(0, MAX_BLANK) as usize;
        " ".repeat(n)
    }

    /// Dump dictionary size.
    pub fn nb_recorded() -> usize {
        dictionary().lock().unwrap().len()
    }

    /// `PrintTrace` (`cxx:283-308`).
    pub fn print_trace() -> Vec<String> {
        let mut out = Vec::new();
        for (k, v) in dup_list().lock().unwrap().iter() {
            out.push(format!("** DUP:{k} ** {v}"));
        }
        for (k, n) in miss_list().lock().unwrap().iter() {
            out.push(format!("** MSG(NB={n}): {k}"));
        }
        out
    }

    /// Print recorded keys (debug).
    pub fn recorded_pairs() -> Vec<(String, String)> {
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
                eprintln!(" **  Interface_MSG:Translate ?? {key}  **");
            }
            if *record_misses().lock().unwrap() {
                let mut list = miss_list().lock().unwrap();
                *list.entry(key.to_string()).or_insert(0) += 1;
            }
            if *raise_on_miss().lock().unwrap() {
                // OCCT throws DomainError; port returns key (no panic in library path).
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
