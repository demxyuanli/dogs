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

/// Compact real write — OCCT `ostream` with `precision(17)` + `defaultfloat`.
pub fn write_real(v: f64, out: &mut String) {
    out.push_str(&occt_core::format_ostream_real(v));
}

/// Compact real write at an explicit stream precision.
///
/// `TopTools_ShapeSet::Write` raises the stream to `precision(15)`
/// (`TopTools_ShapeSet.cxx:513`) for everything it writes, so the per-shape
/// geometry (`WriteGeometry(S, OS)`) and the mesh tables
/// (`WritePolygon3D` / `WritePolygonOnTriangulation` / `WriteTriangulation`)
/// inherit 15 significant digits. Only the geometry tables raise it again:
/// `GeomTools_CurveSet` / `GeomTools_SurfaceSet` / `GeomTools_Curve2dSet` each
/// set `precision(17)` on their own (`GeomTools_CurveSet.cxx:656`,
/// `GeomTools_SurfaceSet.cxx:827`, `GeomTools_Curve2dSet.cxx:631`).
pub fn write_real_at(v: f64, prec: usize, out: &mut String) {
    out.push_str(&occt_core::format_ostream_real_precision(v, prec));
}

pub fn read_pnt(tokens: &mut dyn Iterator<Item = String>) -> GpPnt {
    let x = get_real(tokens);
    let y = get_real(tokens);
    let z = get_real(tokens);
    GpPnt::new(x, y, z)
}

/// `operator>>(gp_Dir)` (`GeomTools_CurveSet.cxx:682-689`): `D.SetCoord` throws
/// `Standard_ConstructionError` on a near-zero vector. Port returns `None`
/// so `ReadCurve` can catch-equivalent to a null handle (cxx:946-954).
pub fn read_dir(tokens: &mut dyn Iterator<Item = String>) -> Option<GpDir> {
    let x = get_real(tokens);
    let y = get_real(tokens);
    let z = get_real(tokens);
    GpDir::new(x, y, z).ok()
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

/// 2D counterpart of [`read_dir`] — fail on near-zero instead of defaulting.
pub fn read_dir2d(tokens: &mut dyn Iterator<Item = String>) -> Option<GpDir2d> {
    let x = get_real(tokens);
    let y = get_real(tokens);
    GpDir2d::new(x, y).ok()
}

/// Split an ASCII `.brep` geometry stream into whitespace tokens.
pub fn tokenize(input: &str) -> impl Iterator<Item = String> + '_ {
    input.split_whitespace().map(|s| s.to_string())
}
