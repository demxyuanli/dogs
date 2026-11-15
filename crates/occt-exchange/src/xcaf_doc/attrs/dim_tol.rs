//! `XCAFDoc_DimTol` / Dimension / Datum / GeomTolerance attribute payloads.

use occt_core::gp::GpPnt;

/// Legacy `XCAFDoc_DimTol` (`XCAFDoc_DimTol.cxx`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DimTolData {
    pub kind: i32,
    pub values: Vec<f64>,
    pub name: Option<String>,
    pub description: Option<String>,
}

/// `XCAFDoc_Dimension` presentation / semantic data (subset used by DimTolTool).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DimensionData {
    pub name: Option<String>,
    pub description: Option<String>,
    pub values: Vec<f64>,
    pub qualifiers: Vec<String>,
    pub points: Vec<GpPnt>,
    /// `XCAFDimTolObjects_DimensionType` discriminant (`0` = unset / LocationNone).
    pub dim_type: i32,
}

/// `XCAFDoc_Datum`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DatumData {
    pub name: Option<String>,
    pub description: Option<String>,
    pub identification: Option<String>,
}

/// `XCAFDoc_GeomTolerance`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeomToleranceData {
    pub name: Option<String>,
    pub description: Option<String>,
    pub values: Vec<f64>,
    pub modifiers: Vec<i32>,
    /// `XCAFDimTolObjects_GeomToleranceType` discriminant (`0` = None).
    pub tol_type: i32,
}

/// Discriminant stored on a DGT label.
#[derive(Debug, Clone, PartialEq)]
pub enum DgtAttr {
    DimTol(DimTolData),
    Dimension(DimensionData),
    Datum(DatumData),
    GeomTolerance(GeomToleranceData),
}
