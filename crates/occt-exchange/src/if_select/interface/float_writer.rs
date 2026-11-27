//! `Interface_FloatWriter` (`Interface_FloatWriter.cxx`).
//!
//! Converts a `Standard_Real` to the text an Interface writer puts into the
//! file. Both file writers own one and choose the digit count at construction:
//! `Interface_FloatWriter(12)` in `StepData_StepWriter`
//! (`StepData_StepWriter.cxx:72`) and `Interface_FloatWriter(9)` in
//! `IGESData_IGESWriter`.
//!
//! `SetDefaults(chars)` (`Interface_FloatWriter.cxx:50-70`) fixes the two
//! `Sprintf` formats and the range that picks between them:
//!
//! - `chars == 0`: `"%E"` / `"%f"`, otherwise `"%<chars+2>.<chars>E"` /
//!   `"%<chars+2>.<chars>f"`;
//! - the fixed format applies while `|val|` is in `[0.1, 1000)`, the
//!   exponential one outside it (`cxx:139-147`);
//! - zero suppression is on, so `Convert` strips the mantissa's trailing zeros
//!   and drops an `E+00` exponent but keeps the decimal point (`cxx:148-174`).
//!
//! C's `%f` / `%E` differ from Rust's `{:.12}` / `{:.12E}` in exactly two
//! places: the field width pads on the left with spaces, and the exponent
//! always carries a sign and at least two digits. Both are reproduced below.

/// `thefloatw`'s fixed-format range (`Interface_FloatWriter.cxx:50-70`).
const RANGE_MIN: f64 = 0.1;
const RANGE_MAX: f64 = 1000.0;

#[derive(Debug, Clone)]
pub struct FloatWriter {
    main_form: String,
    range_form: String,
    zerosup: bool,
    range: bool,
    range_min: f64,
    range_max: f64,
}

impl Default for FloatWriter {
    fn default() -> Self {
        Self::new()
    }
}

impl FloatWriter {
    /// `Interface_FloatWriter(0)`: `SetDefaults(0)`, i.e. `"%E"` / `"%f"`.
    pub fn new() -> Self {
        Self::with_chars(0)
    }

    /// `Interface_FloatWriter(int chars)` (`cxx:23-27` -> `SetDefaults`,
    /// `cxx:50-70`).
    pub fn with_chars(chars: usize) -> Self {
        let (main_form, range_form) = if chars == 0 {
            ("%E".to_string(), "%f".to_string())
        } else {
            let width = chars + 2;
            (
                format!("%{width}.{chars}E"),
                format!("%{width}.{chars}f"),
            )
        };
        Self {
            main_form,
            range_form,
            zerosup: true,
            range: true,
            range_min: RANGE_MIN,
            range_max: RANGE_MAX,
        }
    }

    /// `SetFormat` (`cxx:36-52`): a new main format cancels the range format.
    pub fn set_format(&mut self, form: &str) {
        self.main_form = form.to_string();
        self.range = false;
    }

    /// `SetFormatForRange` (`cxx:56-64`): `0. <= R1 < R2` is required.
    pub fn set_format_for_range(&mut self, form: &str, rmin: f64, rmax: f64) {
        if rmin >= 0.0 && rmin < rmax && !form.is_empty() {
            self.range_form = form.to_string();
            self.range_min = rmin;
            self.range_max = rmax;
            self.range = true;
        } else {
            self.range = false;
        }
    }

    /// `SetZeroSuppress` (`cxx:70-73`).
    pub fn set_zero_suppress(&mut self, mode: bool) {
        self.zerosup = mode;
    }

    /// `Options` (`cxx:77-82`).
    pub fn options(&self) -> (bool, bool, f64, f64) {
        (self.zerosup, self.range, self.range_min, self.range_max)
    }

    pub fn main_format(&self) -> &str {
        &self.main_form
    }

    pub fn format_for_range(&self) -> &str {
        &self.range_form
    }

    /// `Write` (`cxx` `Write`): pick the format by range, `Sprintf`, then zero
    /// suppress.
    pub fn write(&self, val: f64) -> String {
        let form = if self.in_range(val) {
            self.range_form.as_str()
        } else {
            self.main_form.as_str()
        };
        let mut s = format_real(form, val);
        if self.zerosup {
            s = zero_suppress(&s);
        }
        s
    }

    /// Static `Convert` (`cxx` `Convert`). `range_form` is always active; a
    /// caller that cancelled it passes the same text as `main_form`.
    pub fn convert(
        val: f64,
        zerosup: bool,
        range1: f64,
        range2: f64,
        main_form: &str,
        range_form: &str,
    ) -> String {
        let in_range = range1 >= 0.0
            && range1 < range2
            && (val.abs() >= range1 && val.abs() < range2);
        let form = if in_range { range_form } else { main_form };
        let mut s = format_real(form, val);
        if zerosup {
            s = zero_suppress(&s);
        }
        s
    }

    /// `|val|` in `[R1, R2)`; `Convert` compares `Abs(val)` against a
    /// non-negative range only (`cxx:139-147`).
    fn in_range(&self, val: f64) -> bool {
        self.range
            && self.range_min >= 0.0
            && self.range_min < self.range_max
            && val.abs() >= self.range_min
            && val.abs() < self.range_max
    }
}

/// One `Sprintf` of a `printf` float format: `%[width][.prec]<conv>`.
struct FormSpec {
    width: Option<usize>,
    precision: Option<usize>,
    conv: char,
}

fn parse_form(form: &str) -> FormSpec {
    let bytes = form.as_bytes();
    let mut spec = FormSpec {
        width: None,
        precision: None,
        conv: 'f',
    };
    let Some(start) = form.find('%') else {
        return spec;
    };
    let mut i = start + 1;
    let mut width = String::new();
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        width.push(bytes[i] as char);
        i += 1;
    }
    if !width.is_empty() {
        spec.width = width.parse().ok();
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        let mut prec = String::new();
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            prec.push(bytes[i] as char);
            i += 1;
        }
        spec.precision = Some(prec.parse().unwrap_or(0));
    }
    if i < bytes.len() {
        spec.conv = bytes[i] as char;
    }
    spec
}

fn format_real(form: &str, val: f64) -> String {
    let spec = parse_form(form);
    let upper = spec.conv.is_ascii_uppercase();
    match spec.conv.to_ascii_lowercase() {
        'f' => fixed(val, spec.width, spec.precision.unwrap_or(6)),
        'e' => sci(val, spec.width, spec.precision.unwrap_or(6), upper),
        'g' => general(val, spec.width, spec.precision.unwrap_or(6), upper),
        _ => fixed(val, spec.width, spec.precision.unwrap_or(6)),
    }
}

/// `Sprintf("%[w].[p]f")`: fixed notation, left padded with spaces.
fn fixed(val: f64, width: Option<usize>, prec: usize) -> String {
    match width {
        Some(w) => format!("{val:>w$.prec$}", w = w, prec = prec),
        None => format!("{val:.prec$}", prec = prec),
    }
}

/// `Sprintf("%[w].[p]E")`: scientific notation with C's exponent layout
/// (explicit sign, at least two digits).
fn sci(val: f64, width: Option<usize>, prec: usize, upper: bool) -> String {
    let raw = format!("{val:.prec$e}", prec = prec);
    let (mantissa, exp) = match raw.split_once('e') {
        Some((m, e)) => (m, e),
        None => (raw.as_str(), "0"),
    };
    let (sign, digits) = match exp.strip_prefix('-') {
        Some(d) => ('-', d),
        None => ('+', exp),
    };
    let pad = if digits.len() < 2 { "0" } else { "" };
    let marker = if upper { 'E' } else { 'e' };
    let text = format!("{mantissa}{marker}{sign}{pad}{digits}");
    match width {
        Some(w) => format!("{text:>w$}", w = w),
        None => text,
    }
}

/// `Sprintf("%[w].[p]G")`: `%E` when the exponent is `<-4` or `>=p`, else `%f`,
/// with trailing zeros removed unless `#` is given.
fn general(val: f64, width: Option<usize>, prec: usize, upper: bool) -> String {
    let prec = prec.max(1);
    let text = if val == 0.0 {
        "0".to_string()
    } else {
        let mantissa = format!("{val:.*e}", prec - 1);
        let exp: i32 = mantissa
            .split_once('e')
            .and_then(|(_, e)| e.parse().ok())
            .unwrap_or(0);
        if exp < -4 || exp >= prec as i32 {
            let marker = if upper { 'E' } else { 'e' };
            match sci(val, None, prec - 1, upper).split_once(marker) {
                Some((mant, e)) => format!("{}{marker}{e}", trim_zeros(mant)),
                None => sci(val, None, prec - 1, upper),
            }
        } else {
            let decimals = (prec as i32 - 1 - exp).max(0) as usize;
            trim_zeros(&format!("{val:.decimals$}"))
        }
    };
    match width {
        Some(w) => format!("{text:>w$}", w = w),
        None => text,
    }
}

fn trim_zeros(s: &str) -> String {
    if !s.contains('.') {
        return s.to_string();
    }
    let mut out = s.trim_end_matches('0').to_string();
    if out.ends_with('.') {
        out.pop();
    }
    out
}

/// `Convert`'s zero suppression (`Interface_FloatWriter.cxx:148-174`): split at
/// the exponent marker, drop the mantissa's trailing zeros (the decimal point
/// stays, so `1` becomes `1.`), and restore the exponent unless it is exactly
/// `+00`.
///
/// `Convert` scans only the first 16 characters of the `Sprintf` output
/// (`cxx:150`), and then writes the terminator at the position where the scan
/// stopped (`cxx:171-173`). A fixed-point text longer than 15 characters - any
/// value that does not fit the `"%14.12f"` width, e.g. `114.668131856027` -
/// therefore loses its last character, and the zero suppression runs over the
/// truncated text. That is OCCT's own output: `data/occ/a3n00.stp` written back
/// through `STEPControl_Writer` carries `114.66813185602` and
/// `-57.33406592801`.
fn zero_suppress(text: &str) -> String {
    let bytes = text.as_bytes();
    // `for (int i = 0; i < 16; i++)`: the scan window is 16 characters.
    let scan = bytes.len().min(16);
    let mut cut = bytes.len();
    let mut exp = String::new();
    let mut marker = false;
    for i in 0..scan {
        if bytes[i] == b'e' || bytes[i] == b'E' {
            let e: String = std::iter::once('E').chain(text[i + 1..].chars()).collect();
            if e != "E+00" {
                exp = e;
            }
            cut = i;
            marker = true;
            break;
        }
    }
    if !marker && bytes.len() >= 16 {
        // The loop exhausted its window without finding the terminator: `i0`
        // stays at 15 and the terminator is written over index 15.
        cut = 15;
    }
    let mut end = cut;
    while end > 0 && bytes[end - 1] == b'0' {
        end -= 1;
    }
    format!("{}{}", &text[..end], exp)
}
