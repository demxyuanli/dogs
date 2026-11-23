//! `BinTools::Write` / `BinTools::Read` — binary `.brep` entry points.
//! Source: `ModelingData/TKBRep/BinTools/BinTools.cxx` (OCCT 8.0.1).

use std::fs;
use std::path::Path;

use occt_topology::shape::TopoShape;

use super::format_version::FORMAT_VERSION_CURRENT;
use super::istream::BinIStream;
use super::ostream::BinOStream;
use super::shape_set::{BinShapeError, BinShapeSet};

/// `BinTools::Write` to bytes.
///
/// Defaults match OCCT wrappers: `WithTriangles=true`, `WithNormals=false`,
/// format CURRENT (`BinTools.hxx:62-66`).
pub fn write_shape_to_bytes(shape: &TopoShape) -> Vec<u8> {
    write_shape_to_bytes_ex(shape, true, false, FORMAT_VERSION_CURRENT.as_i32())
}

/// `BinTools::Write` with explicit flags (`BinTools.hxx:80-88`).
pub fn write_shape_to_bytes_ex(
    shape: &TopoShape,
    with_triangles: bool,
    with_normals: bool,
    format_nb: i32,
) -> Vec<u8> {
    let mut ss = BinShapeSet::new()
        .with_triangles(with_triangles)
        .with_normals(with_normals);
    ss.set_format_nb(format_nb);
    ss.add(shape);
    let mut out = BinOStream::new();
    ss.write(&mut out);
    ss.write_shape_ref(shape, &mut out);
    out.into_vec()
}

/// `BinTools::Write` file form.
pub fn write_brep_bin_file(shape: &TopoShape, path: &Path) -> std::io::Result<()> {
    let bytes = write_shape_to_bytes(shape);
    fs::write(path, bytes)
}

/// `BinTools::Read` from bytes.
pub fn read_shape_from_bytes(data: &[u8]) -> Result<TopoShape, BinShapeError> {
    let mut ss = BinShapeSet::new().with_triangles(true); // OCCT Read sets WithTriangles true
    let mut is = BinIStream::new(data);
    ss.read(&mut is)?;
    ss.read_root(&mut is)
}

/// `BinTools::Read` file form.
pub fn read_brep_bin_file(path: &Path) -> std::io::Result<Option<TopoShape>> {
    let data = fs::read(path)?;
    Ok(read_shape_from_bytes(&data).ok())
}
