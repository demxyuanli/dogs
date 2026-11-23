//! `BinTools_FormatVersion` — binary brep format enumeration.
//! Source: `BinTools_FormatVersion.hxx`.

/// Binary shape format version (`BinTools_FormatVersion_LOWER` .. `UPPER`).
#[repr(i32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FormatVersion {
    /// OCCT 6.3.0 — no UV points, no triangles normals.
    V1 = 1,
    /// OCCT 6.4.0 — UV points, no triangles normals.
    V2 = 2,
    /// OCCT 7.6.0 — UV points and triangles normals.
    V3 = 3,
    /// OCCT 7.6.0 — per-vertex normals on triangulation.
    V4 = 4,
}

/// Current write version (`BinTools_FormatVersion_CURRENT` = VERSION_4).
/// Matches OCCT 8.0.1 `BinTools_FormatVersion.hxx:30`.
pub const FORMAT_VERSION_CURRENT: FormatVersion = FormatVersion::V4;

impl FormatVersion {
    pub fn from_i32(v: i32) -> Option<Self> {
        match v {
            1 => Some(Self::V1),
            2 => Some(Self::V2),
            3 => Some(Self::V3),
            4 => Some(Self::V4),
            _ => None,
        }
    }

    pub fn as_i32(self) -> i32 {
        self as i32
    }
}
