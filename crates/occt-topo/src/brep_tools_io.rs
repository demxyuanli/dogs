//! `BRepTools::Write` / `BRepTools::Read` — ASCII `.brep` entry points.
//!
//! Source: `BRepTools.cxx:605-692`. Triangulation dump remains in
//! [`crate::brep_tools_write`] (not shape `.brep`).

use std::fs;
use std::path::Path;

use occt_topology::shape::TopoShape;
use occt_topology::top_tools_shape_set::FORMAT_VERSION_CURRENT;

use crate::brep_tools_shape_set::BRepShapeSet;

/// Draw / DBRep file banner (`BRepTools::Write` file form, `cxx:656`).
pub const DBREP_HEADER: &str = "DBRep_DrawableShape";

/// Diagnostic error for ASCII `.brep` Read (audit A-15).
///
/// OCCT's `BRepTools::Read` returns `bool`; the port surfaces *why* so empty
/// files, missing banners, and bad root refs are not collapsed into `None`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BrepReadError {
    /// Input was blank after optional Draw banner stripping.
    EmptyInput,
    /// No `CASCADE Topology V*` banner / ShapeSet produced zero shapes.
    MissingVersionOrShapes,
    /// Shape table was non-empty but no root shape ref tokens followed.
    MissingRootRef,
    /// Root ref tokens present but could not resolve to a shape.
    BadRootRef,
}

impl std::fmt::Display for BrepReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyInput => write!(f, "BRepTools::Read: empty input"),
            Self::MissingVersionOrShapes => {
                write!(f, "BRepTools::Read: missing version banner or empty TShapes")
            }
            Self::MissingRootRef => {
                write!(f, "BRepTools::Read: missing root shape reference after TShapes")
            }
            Self::BadRootRef => write!(f, "BRepTools::Read: bad root shape reference"),
        }
    }
}

impl std::error::Error for BrepReadError {}

/// `BRepTools::Write` to a string (`cxx:605-617`) without the Draw banner.
///
/// Defaults match OCCT wrappers: `WithTriangles=true`, `WithNormals=false`,
/// format CURRENT (`BRepTools.hxx:284-288`).
pub fn write_shape_to_string(shape: &TopoShape) -> String {
    write_shape_to_string_ex(shape, true, false, FORMAT_VERSION_CURRENT)
}

/// `BRepTools::Write` stream form with explicit flags (`cxx:605-617`).
pub fn write_shape_to_string_ex(
    shape: &TopoShape,
    with_triangles: bool,
    with_normals: bool,
    format_nb: i32,
) -> String {
    let mut ss = BRepShapeSet::new()
        .with_triangles(with_triangles)
        .with_normals(with_normals);
    ss.set_format_nb(format_nb);
    ss.add(shape);
    let mut out = String::new();
    ss.write(&mut out);
    ss.write_root_ref(shape, &mut out);
    out
}

/// `BRepTools::Write` file form (`cxx:633-671`): `DBRep_DrawableShape` banner
/// then ShapeSet + root ref.
///
/// Defaults match OCCT: `WithTriangles=true`, `WithNormals=false`
/// (`BRepTools.hxx:323-327`).
pub fn write_brep_file(shape: &TopoShape, path: &Path) -> std::io::Result<()> {
    write_brep_file_ex(shape, path, true, false, FORMAT_VERSION_CURRENT)
}

/// File Write with explicit triangle / normals / format flags.
pub fn write_brep_file_ex(
    shape: &TopoShape,
    path: &Path,
    with_triangles: bool,
    with_normals: bool,
    format_nb: i32,
) -> std::io::Result<()> {
    let diag = std::env::var_os("DOGS_BREP_TIME").is_some();
    let t_add = std::time::Instant::now();
    let mut ss = BRepShapeSet::new()
        .with_triangles(with_triangles)
        .with_normals(with_normals);
    ss.set_format_nb(format_nb);
    ss.add(shape);
    let add_s = t_add.elapsed().as_secs_f64();
    let t_write = std::time::Instant::now();
    let mut text = String::with_capacity(128 * 1024 * 1024);
    text.push_str(DBREP_HEADER);
    text.push('\n');
    ss.write(&mut text);
    ss.write_root_ref(shape, &mut text);
    let body_s = t_write.elapsed().as_secs_f64();
    let t_fs = std::time::Instant::now();
    let res = fs::write(path, &text);
    if diag {
        eprintln!(
            "DOGS_BREP_WRITE add={:.2}s stream={:.2}s bytes={} write={:.2}s",
            add_s,
            body_s,
            text.len(),
            t_fs.elapsed().as_secs_f64()
        );
    }
    res
}

/// `BRepTools::Read` from a string (`cxx:621-629`).
///
/// Accepts an optional leading `DBRep_DrawableShape` line.
/// Returns a diagnostic [`BrepReadError`] instead of collapsing every failure
/// into `None` (audit A-15).
pub fn read_shape_from_string(input: &str) -> Result<TopoShape, BrepReadError> {
    let mut rest = input;
    // Skip blank lines / optional Draw banner (`cxx:656` Write counterpart).
    loop {
        let trimmed = rest.trim_start_matches(['\r', '\n', ' ', '\t']);
        if trimmed.is_empty() {
            return Err(BrepReadError::EmptyInput);
        }
        if let Some(after) = trimmed.strip_prefix(DBREP_HEADER) {
            rest = after.trim_start_matches(['\r', '\n']);
            continue;
        }
        // Version line starts with "CASCADE" — stop stripping.
        break;
    }
    let mut ss = BRepShapeSet::new();
    let trailing = ss.read(rest);
    if ss.extent() == 0 {
        return Err(BrepReadError::MissingVersionOrShapes);
    }
    if trailing.is_empty() {
        // Do not silently fall back to the last shape (audit A-15).
        return Err(BrepReadError::MissingRootRef);
    }
    ss.read_root_ref(&trailing)
        .ok_or(BrepReadError::BadRootRef)
}

/// `BRepTools::Read` file form (`cxx:675-692`).
pub fn read_brep_file(path: &Path) -> Result<TopoShape, Box<dyn std::error::Error>> {
    let text = fs::read_to_string(path)?;
    Ok(read_shape_from_string(&text)?)
}
