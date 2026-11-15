//! `XCAFDoc_DimTol` / Dimension / Datum / GeomTolerance attribute payloads.

use occt_core::gp::{GpAx2, GpPnt};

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
    /// Annotation plane (`SetPlane`, `cxx:2839`).
    pub plane: Option<GpAx2>,
    /// Text attach point (`SetPointTextAttach`, `cxx:2887`).
    pub text_attach: Option<GpPnt>,
    /// Presentation name from DMIA (`cxx:2888`).
    pub presentation_name: Option<String>,
}

/// `XCAFDoc_Datum`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DatumData {
    pub name: Option<String>,
    pub description: Option<String>,
    pub identification: Option<String>,
    pub position: i32,
    pub is_datum_target: bool,
    pub datum_target_number: i32,
    pub datum_target_length: Option<f64>,
    pub datum_target_width: Option<f64>,
    pub datum_target_axis: Option<GpAx2>,
    /// Simple datum modifiers (`cxx:3727-3731`).
    pub modifiers: Vec<i32>,
    /// Modifier-with-value type + scaled value (`cxx:3733-3759`).
    pub modifier_with_value: Option<(i32, f64)>,
    pub plane: Option<GpAx2>,
    pub text_attach: Option<GpPnt>,
    pub presentation_name: Option<String>,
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
    pub plane: Option<GpAx2>,
    pub text_attach: Option<GpPnt>,
    pub presentation_name: Option<String>,
    pub axis: Option<GpAx2>,
}

/// Discriminant stored on a DGT label.
#[derive(Debug, Clone, PartialEq)]
pub enum DgtAttr {
    DimTol(DimTolData),
    Dimension(DimensionData),
    Datum(DatumData),
    GeomTolerance(GeomToleranceData),
}
