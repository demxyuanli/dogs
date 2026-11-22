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

/// `BRepTools::Write` to a string (`cxx:605-617`) without the Draw banner.
///
/// Uses `WithTriangles=false`, `WithNormals=false`, format V3.
pub fn write_shape_to_string(shape: &TopoShape) -> String {
    write_shape_to_string_ex(shape, false, FORMAT_VERSION_CURRENT)
}

/// `BRepTools::Write` stream form with explicit flags (`cxx:605-617`).
pub fn write_shape_to_string_ex(
    shape: &TopoShape,
    with_triangles: bool,
    format_nb: i32,
) -> String {
    let mut ss = BRepShapeSet::new().with_triangles(with_triangles);
    ss.set_format_nb(format_nb);
    ss.add(shape);
    let mut out = String::new();
    ss.write(&mut out);
    ss.write_root_ref(shape, &mut out);
    out
}

/// `BRepTools::Write` file form (`cxx:633-671`): `DBRep_DrawableShape` banner
/// then ShapeSet + root ref.
pub fn write_brep_file(shape: &TopoShape, path: &Path) -> std::io::Result<()> {
    write_brep_file_ex(shape, path, false, FORMAT_VERSION_CURRENT)
}

/// File Write with explicit triangle / format flags.
pub fn write_brep_file_ex(
    shape: &TopoShape,
    path: &Path,
    with_triangles: bool,
    format_nb: i32,
) -> std::io::Result<()> {
    let body = write_shape_to_string_ex(shape, with_triangles, format_nb);
    let mut text = String::new();
    text.push_str(DBREP_HEADER);
    text.push('\n');
    text.push_str(&body);
    fs::write(path, text)
}

/// `BRepTools::Read` from a string (`cxx:621-629`).
///
/// Accepts an optional leading `DBRep_DrawableShape` line.
pub fn read_shape_from_string(input: &str) -> Option<TopoShape> {
    let mut rest = input;
    // Skip blank lines / optional Draw banner (`cxx:656` Write counterpart).
    loop {
        let trimmed = rest.trim_start_matches(['\r', '\n', ' ', '\t']);
        if trimmed.is_empty() {
            return None;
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
        return None;
    }
    if trailing.is_empty() {
        // No root ref: return last shape (compound roots usually have a ref).
        return ss.shape(ss.extent()).cloned();
    }
    ss.read_root_ref(&trailing)
}

/// `BRepTools::Read` file form (`cxx:675-692`).
pub fn read_brep_file(path: &Path) -> std::io::Result<Option<TopoShape>> {
    let text = fs::read_to_string(path)?;
    Ok(read_shape_from_string(&text))
}
