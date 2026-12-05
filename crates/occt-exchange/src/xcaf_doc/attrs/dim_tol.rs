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

/// `XCAFDoc_Dimension` payload mirroring `XCAFDimTolObjects_DimensionObject`
/// (`XCAFDimTolObjects_DimensionObject.cxx`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DimensionData {
    pub name: Option<String>,
    pub description: Option<String>,
    /// `myVal`: length 1 = nominal only (`cxx` `IsDimWithRange()` false and
    /// `IsDimWithPlusMinusTolerance()` false), length 2 = range
    /// (`IsDimWithRange()`), length 3 = plus/minus
    /// (`IsDimWithPlusMinusTolerance()`); `XCAFDimTolObjects_DimensionObject
    /// .cxx` `IsDimWithRange` / `IsDimWithPlusMinusTolerance`.
    pub values: Vec<f64>,
    /// `XCAFDimTolObjects_DimensionType` discriminant (OCCT enum order).
    pub dim_type: i32,
    /// `GetQualifier()` as `XCAFDimTolObjects_DimensionQualifier`
    /// (`None`=0, `Min`=1, `Max`=2, `Avg`=3). `qualifiers` keeps the raw
    /// description strings for attribute dumps.
    pub qualifier: i32,
    pub qualifiers: Vec<String>,
    /// `GetAngularQualifier()` as `XCAFDimTolObjects_AngularQualifier`
    /// (`None`=0, `Small`=1, `Large`=2, `Equal`=3).
    pub angular_qualifier: i32,
    /// `GetNbOfDecimalPlaces(theL, theR)`.
    pub decimal_places: (i32, i32),
    /// `GetModifiers()` as `XCAFDimTolObjects_DimensionModif` discriminants.
    pub modifiers: Vec<i32>,
    /// `GetClassOfTolerance(theHole, theFormVariance, theGrade)`: hole flag,
    /// `DimensionFormVariance` and `DimensionGrade` discriminants.
    pub tolerance_class: Option<(bool, i32, i32)>,
    /// `GetDirection(theDir)` for `Location_Oriented`.
    pub direction: Option<occt_core::gp::GpDir>,
    /// `NCollection_Sequence<...>` of `(GetDescriptionName(i), GetDescription(i))`.
    pub descriptions: Vec<(String, String)>,
    /// `GetPath()` for `Location_WithPath` / `Size_WithPath`
    /// (`SetPath`, `cxx:4962`); a document label in the port.
    pub path: Option<usize>,
    /// `HasPoint()` / `GetPoint()` (`readConnectionPoints` `cxx:3014-3016`).
    pub point: Option<GpPnt>,
    /// `HasPoint2()` / `GetPoint2()` (`cxx:3075-3077`).
    pub point2: Option<GpPnt>,
    /// `GetConnectionAxis()` when the connection item is an
    /// `AXIS2_PLACEMENT_3D` instead of a point (`cxx:3019-3021`).
    pub connection_axis: Option<GpAx2>,
    pub connection_axis2: Option<GpAx2>,
    pub connection_name: Option<String>,
    pub connection_name2: Option<String>,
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
    /// `XCAFDimTolObjects_DatumTargetType` discriminant
    /// (`Point`=0, `Line`=1, `Rectangle`=2, `Circle`=3, `Area`=4).
    pub datum_target_type: i32,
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
    /// `GetTypeOfValue()` as `XCAFDimTolObjects_GeomToleranceTypeValue`
    /// (`None`=0, `Diameter`=1, `SphericalDiameter`=2).
    pub type_of_value: i32,
    /// `GetZoneModifier()` as `XCAFDimTolObjects_GeomToleranceZoneModif`
    /// (`None`=0, `Projected`=1, `Runout`=2, `NonUniform`=3).
    pub zone_modifier: i32,
    /// `GetValueOfZoneModifier()` (projection length or runout angle).
    pub value_of_zone_modifier: Option<f64>,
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
