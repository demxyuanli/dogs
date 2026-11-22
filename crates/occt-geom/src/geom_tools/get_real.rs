//! `GeomTools::GetReal` and compact point/dir tokens.
//!
//! Source: `GeomTools.cxx:90-107`, `GeomTools_CurveSet.cxx` stream helpers.

use occt_core::gp::{GpDir, GpDir2d, GpPnt, GpPnt2d};

/// `GeomTools::GetReal` (`GeomTools.cxx:90-107`): read one floating token.
/// On EOF / parse failure returns `0.0` (OCCT `Strtod` null end).
pub fn get_real(tokens: &mut dyn Iterator<Item = String>) -> f64 {
    match tokens.next() {
        Some(s) => parse_real(&s),
        None => 0.0,
    }
}

fn parse_real(s: &str) -> f64 {
    // OCCT uses `Strtod`; accept the same decimal / scientific forms.
    s.parse::<f64>().unwrap_or(0.0)
}

/// Compact `gp_Pnt` write (`Print(gp_Pnt)`, compact = true).
pub fn write_pnt(p: &GpPnt, out: &mut String) {
    write_real(p.x(), out);
    out.push(' ');
    write_real(p.y(), out);
    out.push(' ');
    write_real(p.z(), out);
    out.push(' ');
}

/// Compact `gp_Dir` write.
pub fn write_dir(d: &GpDir, out: &mut String) {
    write_real(d.x(), out);
    out.push(' ');
    write_real(d.y(), out);
    out.push(' ');
    write_real(d.z(), out);
    out.push(' ');
}

/// Compact real write — OCCT `ostream` with `precision(17)`.
pub fn write_real(v: f64, out: &mut String) {
    // Match iostream at precision 17.
    out.push_str(&format!("{:.17}", v));
}

pub fn read_pnt(tokens: &mut dyn Iterator<Item = String>) -> GpPnt {
    let x = get_real(tokens);
    let y = get_real(tokens);
    let z = get_real(tokens);
    GpPnt::new(x, y, z)
}

pub fn read_dir(tokens: &mut dyn Iterator<Item = String>) -> GpDir {
    let x = get_real(tokens);
    let y = get_real(tokens);
    let z = get_real(tokens);
    GpDir::new(x, y, z).unwrap_or_else(|_| GpDir::new(1.0, 0.0, 0.0).expect("unit X"))
}

/// Compact `gp_Pnt2d` write (`GeomTools_Curve2dSet.cxx`).
pub fn write_pnt2d(p: &GpPnt2d, out: &mut String) {
    write_real(p.x(), out);
    out.push(' ');
    write_real(p.y(), out);
    out.push(' ');
}

/// Compact `gp_Dir2d` write.
pub fn write_dir2d(d: &GpDir2d, out: &mut String) {
    write_real(d.x, out);
    out.push(' ');
    write_real(d.y, out);
    out.push(' ');
}

pub fn read_pnt2d(tokens: &mut dyn Iterator<Item = String>) -> GpPnt2d {
    let x = get_real(tokens);
    let y = get_real(tokens);
    GpPnt2d::new(x, y)
}

pub fn read_dir2d(tokens: &mut dyn Iterator<Item = String>) -> GpDir2d {
    let x = get_real(tokens);
    let y = get_real(tokens);
    GpDir2d::new(x, y).unwrap_or_else(|_| GpDir2d::default())
}

/// Split an ASCII `.brep` geometry stream into whitespace tokens.
pub fn tokenize(input: &str) -> impl Iterator<Item = String> + '_ {
    input.split_whitespace().map(|s| s.to_string())
}
