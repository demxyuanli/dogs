//! `BinTools` — binary `.brep` stream primitives and (later) ShapeSet IO.
//!
//! Source: `BinTools.cxx`, `BinTools_OStream.cxx`, `BinTools_IStream.cxx`,
//! `BinTools_ObjectType.hxx`, `BinTools_FormatVersion.hxx`.
//!
//! Host little-endian; `DO_INVERSE` byte-swap path is not compiled (same as
//! typical OCCT LE builds).

mod ascii_header;
mod curve2d_set;
mod curve_set;
mod format_version;
mod io;
mod istream;
mod location_set;
mod mesh_sets;
mod object_type;
mod ostream;
mod put_get;
mod shape_set;
mod surface_set;

pub use curve2d_set::{write_curve2d, BinCurve2dError, BinCurve2dSet};
pub use curve_set::{write_curve, BinCurveError, BinCurveSet};
pub use format_version::{FormatVersion, FORMAT_VERSION_CURRENT};
pub use io::{
    read_brep_bin_file, read_shape_from_bytes, write_brep_bin_file, write_shape_to_bytes,
    write_shape_to_bytes_ex,
};
pub use istream::{BinIStream, BinStreamError};
pub use location_set::{BinLocError, BinLocationSet};
pub use mesh_sets::{BinPolygon2DSet, BinPolygon3DSet, BinPotSet, BinTriangulationSet};
pub use object_type::ObjectType;
pub use ostream::BinOStream;
pub use put_get::{
    get_bool, get_ext_char, get_integer, get_real, get_short_real, put_bool, put_ext_char,
    put_integer, put_real, put_short_real,
};
pub use shape_set::{BinShapeError, BinShapeSet, BIN_ASCII_VERSIONS};
pub use surface_set::{write_surface, BinSurfaceError, BinSurfaceSet};
