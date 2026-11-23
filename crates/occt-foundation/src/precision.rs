//! Precision constants — exact OCCT values.
//! Source: `src/FoundationClasses/TKernel/Precision/Precision.hxx`

pub const ANGULAR: f64 = 1e-12;
pub const CONFUSION: f64 = 1e-7;
pub const SQUARE_CONFUSION: f64 = CONFUSION * CONFUSION;
pub const COMPUTATIONAL: f64 = f64::EPSILON;
pub const SQUARE_COMPUTATIONAL: f64 = COMPUTATIONAL * COMPUTATIONAL;
pub const INTERSECTION: f64 = CONFUSION * 0.01;
pub const APPROXIMATION: f64 = CONFUSION * 10.0;
pub const INFINITE: f64 = 2e100;
pub const PCONFUSION: f64 = CONFUSION * 0.01;
pub const PINTERSECTION: f64 = INTERSECTION * 0.01;
pub const PAPPROXIMATION: f64 = APPROXIMATION * 0.01;
/// NOT an OCCT constant: `gp::Resolution()` is `RealSmall()` = `DBL_MIN`
/// (`gp.hxx:60`, `Standard_Real.hxx:132-135`), i.e. `REAL_SMALL` below. The only
/// `Precision::` member equal to 1e-12 is `Precision::Angular()`
/// (`Precision.hxx:124`), which is `ANGULAR`. A site whose OCCT counterpart calls
/// `gp::Resolution()` must use `REAL_SMALL`, never this value.
pub const RESOLUTION: f64 = 1e-12;
/// `RealEpsilon()` (`Standard_Real.hxx:120-123`, `DBL_EPSILON`) — the value
/// every `BRep_TVertex` / `BRep_TEdge` / `BRep_TFace` constructor stores as its
/// initial tolerance (`BRep_TVertex.cxx:27`, `BRep_TEdge.cxx:33`,
/// `BRep_TFace.cxx:29`). It is numerically identical to
/// [`COMPUTATIONAL`] (`Precision::Computational()`), but the name marks the
/// `Standard_Real` source: a freshly built sub-shape is never at tolerance 0,
/// so `BRepAdaptor_Surface::Tolerance()` (`BRepAdaptor_Surface.cxx:92-95` ->
/// `BRep_Tool::Tolerance(face)`) answers `RealEpsilon()` for an untouched face.
pub const REAL_EPSILON: f64 = f64::EPSILON;
/// `RealSmall()` (`Standard_Real.hxx:132-135`) = `DBL_MIN`.
pub const REAL_SMALL: f64 = f64::MIN_POSITIVE;

pub struct Precision;

impl Precision {
    pub const ANGULAR: f64 = ANGULAR;
    pub const CONFUSION: f64 = CONFUSION;
    pub const SQUARE_CONFUSION: f64 = SQUARE_CONFUSION;
    pub const COMPUTATIONAL: f64 = COMPUTATIONAL;
    pub const SQUARE_COMPUTATIONAL: f64 = SQUARE_COMPUTATIONAL;
    pub const INTERSECTION: f64 = INTERSECTION;
    pub const APPROXIMATION: f64 = APPROXIMATION;
    pub const INFINITE: f64 = INFINITE;
    pub const PCONFUSION: f64 = PCONFUSION;
    pub const PINTERSECTION: f64 = PINTERSECTION;
    pub const PAPPROXIMATION: f64 = PAPPROXIMATION;
    #[inline] pub const fn parametric(p: f64, t: f64) -> f64 { p / t }
    #[inline] pub fn is_infinite(r: f64) -> bool { r.abs() >= (0.5 * INFINITE) }
    #[inline] pub const fn is_positive_infinite(r: f64) -> bool { r >= (0.5 * INFINITE) }
    #[inline] pub const fn is_negative_infinite(r: f64) -> bool { r <= -(0.5 * INFINITE) }
}

/// `Epsilon(theValue)` (`Standard_Real.hxx:242-246`).
pub fn epsilon(value: f64) -> f64 {
    if value == 0.0 {
        return f64::MIN_POSITIVE;
    }
    if !value.is_finite() {
        return f64::NAN;
    }
    let next = f64::from_bits(value.to_bits() + 1);
    if value >= 0.0 {
        next - value
    } else {
        value - next
    }
}

/// Format a real the way OCCT ASCII writers do: `ostream` with
/// `precision(17)` and `defaultfloat` (same family as `printf("%.17g")`).
///
/// Used by `GeomTools` / `TopLoc_LocationSet` writers so values such as
/// `1e-30` are not flushed to fixed-point zeros (`GeomTools.cxx` precision
/// setup; audit A-06).
pub fn format_ostream_real(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v}");
    }
    if v == 0.0 {
        return "0".into();
    }
    let abs = v.abs();
    let exp = abs.log10().floor() as i32;
    // `%g`: scientific when exponent < -4 or >= precision.
    if exp < -4 || exp >= 17 {
        format!("{v:.16e}")
    } else {
        let frac = (16 - exp).clamp(0, 17) as usize;
        let mut s = format!("{v:.frac$}");
        if s.contains('.') {
            while s.ends_with('0') {
                s.pop();
            }
            if s.ends_with('.') {
                s.pop();
            }
        }
        if s == "-0" {
            "0".into()
        } else {
            s
        }
    }
}
