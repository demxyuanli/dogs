//! `Interface_FloatWriter` (`Interface_FloatWriter.cxx`).

/// Float formatting for Interface writers (`hxx` / `cxx`).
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
    pub fn new() -> Self {
        Self {
            main_form: "%G".into(),
            range_form: "%f".into(),
            zerosup: true,
            range: false,
            range_min: 0.0,
            range_max: 0.0,
        }
    }

    pub fn set_format(&mut self, form: &str) {
        self.main_form = form.to_string();
        self.range = false;
    }

    pub fn set_format_for_range(&mut self, form: &str, rmin: f64, rmax: f64) {
        if rmin < rmax && !form.is_empty() {
            self.range_form = form.to_string();
            self.range_min = rmin;
            self.range_max = rmax;
            self.range = true;
        } else {
            self.range = false;
        }
    }

    pub fn set_zero_suppress(&mut self, mode: bool) {
        self.zerosup = mode;
    }

    pub fn options(&self) -> (bool, bool, f64, f64) {
        (self.zerosup, self.range, self.range_min, self.range_max)
    }

    pub fn main_format(&self) -> &str {
        &self.main_form
    }

    pub fn format_for_range(&self) -> &str {
        &self.range_form
    }

    /// `Write` (`cxx` Write) — format real into buffer, return length.
    pub fn write(&self, val: f64) -> String {
        let use_range = self.range && val >= self.range_min && val <= self.range_max;
        let form = if use_range {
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

    /// Static `Convert` (`cxx` Convert).
    pub fn convert(val: f64, form: &str, zerosup: bool) -> String {
        let mut s = format_real(form, val);
        if zerosup {
            s = zero_suppress(&s);
        }
        s
    }
}

fn format_real(form: &str, val: f64) -> String {
    match form {
        "%f" | "%F" => format!("{val:.6}"),
        "%e" | "%E" => format!("{val:e}"),
        "%g" | "%G" => format_g(val),
        _ if form.contains('e') || form.contains('E') => format!("{val:e}"),
        _ if form.contains('f') || form.contains('F') => format!("{val:.6}"),
        _ => format_g(val),
    }
}

/// C-like `%g`: fixed unless exponent is outside `[-4, 6)`.
fn format_g(val: f64) -> String {
    if !val.is_finite() {
        return format!("{val}");
    }
    if val == 0.0 {
        return "0".into();
    }
    let exp = val.abs().log10().floor() as i32;
    if exp < -4 || exp >= 6 {
        format!("{val:e}")
    } else {
        format!("{val}")
    }
}

fn zero_suppress(s: &str) -> String {
    if !s.contains('.') {
        return s.to_string();
    }
    let mut out = s.trim_end_matches('0').to_string();
    if out.ends_with('.') {
        out.pop();
    }
    if out.is_empty() || out == "-" {
        "0".into()
    } else {
        out
    }
}
