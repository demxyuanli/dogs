//! Dimension / datum / qualifier name tables (`cxx:680-1070`, `:1199-1265`).

use super::enums::{
    DatumTargetType, DimensionModif, DimensionQualifier, DimensionType, GeomToleranceTypeValue,
};

/// `GetDimType` (`cxx:680-789`).
pub fn get_dim_type(name: &str) -> Option<DimensionType> {
    let a = name.to_ascii_lowercase();
    let ty = match a.as_str() {
        "curve length" => DimensionType::SizeCurveLength,
        "diameter" => DimensionType::SizeDiameter,
        "spherical diameter" => DimensionType::SizeSphericalDiameter,
        "radius" => DimensionType::SizeRadius,
        "spherical radius" => DimensionType::SizeSphericalRadius,
        "toroidal minor diameter" => DimensionType::SizeToroidalMinorDiameter,
        "toroidal major diameter" => DimensionType::SizeToroidalMajorDiameter,
        "toroidal minor radius" => DimensionType::SizeToroidalMinorRadius,
        "toroidal major radius" => DimensionType::SizeToroidalMajorRadius,
        "toroidal high major diameter" => DimensionType::SizeToroidalHighMajorDiameter,
        "toroidal low major diameter" => DimensionType::SizeToroidalLowMajorDiameter,
        "toroidal high major radius" => DimensionType::SizeToroidalHighMajorRadius,
        "toroidal low major radius" => DimensionType::SizeToroidalLowMajorRadius,
        "thickness" => DimensionType::SizeThickness,
        "curved distance" => DimensionType::LocationCurvedDistance,
        "linear distance" => DimensionType::LocationLinearDistance,
        "linear distance centre outer" => DimensionType::LocationLinearDistanceFromCenterToOuter,
        "linear distance centre inner" => DimensionType::LocationLinearDistanceFromCenterToInner,
        "linear distance outer centre" => DimensionType::LocationLinearDistanceFromOuterToCenter,
        "linear distance outer outer" => DimensionType::LocationLinearDistanceFromOuterToOuter,
        "linear distance outer inner" => DimensionType::LocationLinearDistanceFromOuterToInner,
        "linear distance inner centre" => DimensionType::LocationLinearDistanceFromInnerToCenter,
        "linear distance inner outer" => DimensionType::LocationLinearDistanceFromInnerToOuter,
        "linear distance inner inner" => DimensionType::LocationLinearDistanceFromInnerToInner,
        _ => return None,
    };
    Some(ty)
}

/// `GetDimTypeName` (`cxx:881-`).
pub fn get_dim_type_name(ty: DimensionType) -> &'static str {
    match ty {
        DimensionType::SizeCurveLength => "curve length",
        DimensionType::SizeDiameter => "diameter",
        DimensionType::SizeSphericalDiameter => "spherical diameter",
        DimensionType::SizeRadius => "radius",
        DimensionType::SizeSphericalRadius => "spherical radius",
        DimensionType::SizeToroidalMinorDiameter => "toroidal minor diameter",
        DimensionType::SizeToroidalMajorDiameter => "toroidal major diameter",
        DimensionType::SizeToroidalMinorRadius => "toroidal minor radius",
        DimensionType::SizeToroidalMajorRadius => "toroidal major radius",
        DimensionType::SizeToroidalHighMajorDiameter => "toroidal high major diameter",
        DimensionType::SizeToroidalLowMajorDiameter => "toroidal low major diameter",
        DimensionType::SizeToroidalHighMajorRadius => "toroidal high major radius",
        DimensionType::SizeToroidalLowMajorRadius => "toroidal low major radius",
        DimensionType::SizeThickness => "thickness",
        DimensionType::LocationCurvedDistance => "curved distance",
        DimensionType::LocationLinearDistance => "linear distance",
        DimensionType::LocationLinearDistanceFromCenterToOuter => "linear distance centre outer",
        DimensionType::LocationLinearDistanceFromCenterToInner => "linear distance centre inner",
        DimensionType::LocationLinearDistanceFromOuterToCenter => "linear distance outer centre",
        DimensionType::LocationLinearDistanceFromOuterToOuter => "linear distance outer outer",
        DimensionType::LocationLinearDistanceFromOuterToInner => "linear distance outer inner",
        DimensionType::LocationLinearDistanceFromInnerToCenter => "linear distance inner centre",
        DimensionType::LocationLinearDistanceFromInnerToOuter => "linear distance inner outer",
        DimensionType::LocationLinearDistanceFromInnerToInner => "linear distance inner inner",
        DimensionType::LocationNone
        | DimensionType::CommonLabel
        | DimensionType::LocationAngular
        | DimensionType::LocationOriented
        | DimensionType::LocationWithPath
        | DimensionType::SizeAngular
        | DimensionType::SizeWithPath
        | DimensionType::DimensionPresentation => "",
    }
}

/// `XCAFDimTolObjects_DimensionObject::IsDimensionalLocation`
/// (`XCAFDimTolObjects_DimensionObject.cxx`).
pub fn is_dimensional_location(ty: DimensionType) -> bool {
    matches!(
        ty,
        DimensionType::LocationNone
            | DimensionType::LocationCurvedDistance
            | DimensionType::LocationLinearDistance
            | DimensionType::LocationLinearDistanceFromCenterToOuter
            | DimensionType::LocationLinearDistanceFromCenterToInner
            | DimensionType::LocationLinearDistanceFromOuterToCenter
            | DimensionType::LocationLinearDistanceFromOuterToOuter
            | DimensionType::LocationLinearDistanceFromOuterToInner
            | DimensionType::LocationLinearDistanceFromInnerToCenter
            | DimensionType::LocationLinearDistanceFromInnerToOuter
            | DimensionType::LocationLinearDistanceFromInnerToInner
            | DimensionType::LocationOriented
    )
}

/// `XCAFDimTolObjects_DimensionObject::IsDimensionalSize`
/// (`XCAFDimTolObjects_DimensionObject.cxx`).
pub fn is_dimensional_size(ty: DimensionType) -> bool {
    matches!(
        ty,
        DimensionType::SizeCurveLength
            | DimensionType::SizeDiameter
            | DimensionType::SizeSphericalDiameter
            | DimensionType::SizeRadius
            | DimensionType::SizeSphericalRadius
            | DimensionType::SizeToroidalMinorDiameter
            | DimensionType::SizeToroidalMajorDiameter
            | DimensionType::SizeToroidalMinorRadius
            | DimensionType::SizeToroidalMajorRadius
            | DimensionType::SizeToroidalHighMajorDiameter
            | DimensionType::SizeToroidalLowMajorDiameter
            | DimensionType::SizeToroidalHighMajorRadius
            | DimensionType::SizeToroidalLowMajorRadius
            | DimensionType::SizeThickness
    )
}

/// `XCAFDimTolObjects_DimensionType` discriminant -> enum (OCCT enum order).
pub fn dimension_type_from_code(code: i32) -> DimensionType {
    match code {
        1 => DimensionType::LocationCurvedDistance,
        2 => DimensionType::LocationLinearDistance,
        3 => DimensionType::LocationLinearDistanceFromCenterToOuter,
        4 => DimensionType::LocationLinearDistanceFromCenterToInner,
        5 => DimensionType::LocationLinearDistanceFromOuterToCenter,
        6 => DimensionType::LocationLinearDistanceFromOuterToOuter,
        7 => DimensionType::LocationLinearDistanceFromOuterToInner,
        8 => DimensionType::LocationLinearDistanceFromInnerToCenter,
        9 => DimensionType::LocationLinearDistanceFromInnerToOuter,
        10 => DimensionType::LocationLinearDistanceFromInnerToInner,
        11 => DimensionType::LocationAngular,
        12 => DimensionType::LocationOriented,
        13 => DimensionType::LocationWithPath,
        14 => DimensionType::SizeCurveLength,
        15 => DimensionType::SizeDiameter,
        16 => DimensionType::SizeSphericalDiameter,
        17 => DimensionType::SizeRadius,
        18 => DimensionType::SizeSphericalRadius,
        19 => DimensionType::SizeToroidalMinorDiameter,
        20 => DimensionType::SizeToroidalMajorDiameter,
        21 => DimensionType::SizeToroidalMinorRadius,
        22 => DimensionType::SizeToroidalMajorRadius,
        23 => DimensionType::SizeToroidalHighMajorDiameter,
        24 => DimensionType::SizeToroidalLowMajorDiameter,
        25 => DimensionType::SizeToroidalHighMajorRadius,
        26 => DimensionType::SizeToroidalLowMajorRadius,
        27 => DimensionType::SizeThickness,
        28 => DimensionType::SizeAngular,
        29 => DimensionType::SizeWithPath,
        30 => DimensionType::CommonLabel,
        31 => DimensionType::DimensionPresentation,
        _ => DimensionType::LocationNone,
    }
}

/// `GetDatumTargetType` (`cxx:793-825`).
pub fn get_datum_target_type(description: &str) -> Option<DatumTargetType> {
    match description.to_ascii_lowercase().as_str() {
        "area" => Some(DatumTargetType::Area),
        "line" => Some(DatumTargetType::Line),
        "circle" => Some(DatumTargetType::Circle),
        "rectangle" => Some(DatumTargetType::Rectangle),
        "point" => Some(DatumTargetType::Point),
        _ => None,
    }
}

/// `GetDatumTargetName` (`cxx:1199+`).
pub fn get_datum_target_name(ty: DatumTargetType) -> &'static str {
    match ty {
        DatumTargetType::Area => "area",
        DatumTargetType::Line => "line",
        DatumTargetType::Circle => "circle",
        DatumTargetType::Rectangle => "rectangle",
        DatumTargetType::Point => "point",
    }
}

/// `XCAFDimTolObjects_DatumTargetType` discriminants (OCCT declaration order:
/// `Point, Line, Rectangle, Circle, Area`).
pub mod datum_target_code {
    pub const POINT: i32 = 0;
    pub const LINE: i32 = 1;
    pub const RECTANGLE: i32 = 2;
    pub const CIRCLE: i32 = 3;
    pub const AREA: i32 = 4;
}

/// `XCAFDimTolObjects_DatumTargetType` discriminant. The OCCT declaration
/// order is `Point, Line, Rectangle, Circle, Area`, which differs from this
/// crate's enum order, so the values are mapped explicitly.
pub fn datum_target_type_code(ty: DatumTargetType) -> i32 {
    match ty {
        DatumTargetType::Point => datum_target_code::POINT,
        DatumTargetType::Line => datum_target_code::LINE,
        DatumTargetType::Rectangle => datum_target_code::RECTANGLE,
        DatumTargetType::Circle => datum_target_code::CIRCLE,
        DatumTargetType::Area => datum_target_code::AREA,
    }
}

/// Discriminant -> `DatumTargetType`.
pub fn datum_target_type_from_code(code: i32) -> DatumTargetType {
    match code {
        datum_target_code::POINT => DatumTargetType::Point,
        datum_target_code::LINE => DatumTargetType::Line,
        datum_target_code::RECTANGLE => DatumTargetType::Rectangle,
        datum_target_code::CIRCLE => DatumTargetType::Circle,
        _ => DatumTargetType::Area,
    }
}

/// `GetDimQualifierType` (`cxx:829-853`).
pub fn get_dim_qualifier_type(description: &str) -> Option<DimensionQualifier> {
    match description.to_ascii_lowercase().as_str() {
        "maximum" => Some(DimensionQualifier::Max),
        "minimum" => Some(DimensionQualifier::Min),
        "average" => Some(DimensionQualifier::Avg),
        _ => None,
    }
}

/// `GetDimQualifierName` (`cxx:970+`).
pub fn get_dim_qualifier_name(q: DimensionQualifier) -> &'static str {
    match q {
        DimensionQualifier::None => "",
        DimensionQualifier::Max => "maximum",
        DimensionQualifier::Min => "minimum",
        DimensionQualifier::Avg => "average",
    }
}

/// `GetTolValueType` from description (`cxx:857-877`).
pub fn get_tol_value_type(description: &str) -> Option<GeomToleranceTypeValue> {
    match description.to_ascii_lowercase().as_str() {
        "cylindrical or circular" => Some(GeomToleranceTypeValue::Diameter),
        "spherical" => Some(GeomToleranceTypeValue::SphericalDiameter),
        _ => None,
    }
}

/// `GetTolValueType` to name (`cxx:1519-1532`).
pub fn get_tol_value_type_name(ty: GeomToleranceTypeValue) -> &'static str {
    match ty {
        // The `default:` arm returns `"unknown"`, it is not empty
        // (`cxx:1527-1528`).
        GeomToleranceTypeValue::None => "unknown",
        GeomToleranceTypeValue::Diameter => "cylindrical or circular",
        GeomToleranceTypeValue::SphericalDiameter => "spherical",
    }
}

/// `XCAFDimTolObjects_GeomToleranceTypeValue` discriminant -> enum
/// (OCCT enum order: None, Diameter, SphericalDiameter).
pub fn tol_value_type_from_code(code: i32) -> GeomToleranceTypeValue {
    match code {
        1 => GeomToleranceTypeValue::Diameter,
        2 => GeomToleranceTypeValue::SphericalDiameter,
        _ => GeomToleranceTypeValue::None,
    }
}

/// `GetDimModifierName` (`cxx:993+`).
pub fn get_dim_modifier_name(m: DimensionModif) -> &'static str {
    match m {
        DimensionModif::ControlledRadius => "controlled radius",
        DimensionModif::Square => "square",
        DimensionModif::StatisticalTolerance => "statistical",
        DimensionModif::ContinuousFeature => "continuous feature",
        DimensionModif::TwoPointSize => "two point size",
        DimensionModif::LocalSizeDefinedBySphere => "local size defined by a sphere",
        DimensionModif::LeastSquaresAssociationCriterion => "least squares association criteria",
        DimensionModif::MaximumInscribedAssociation => "maximum inscribed association criteria",
        DimensionModif::MinimumCircumscribedAssociation => {
            "minimum circumscribed association criteria"
        }
        DimensionModif::CircumferenceDiameter => "circumference diameter calculated size",
        DimensionModif::AreaDiameter => "area diameter calculated size",
        DimensionModif::VolumeDiameter => "volume diameter calculated size",
        DimensionModif::MaximumSize => "maximum rank order size",
        DimensionModif::MinimumSize => "minimum rank order size",
        DimensionModif::AverageSize => "average rank order size",
        DimensionModif::MedianSize => "median rank order size",
        DimensionModif::MidRangeSize => "mid range rank order size",
        DimensionModif::RangeOfSizes => "range rank order size",
        DimensionModif::AnyRestrictedPortionOfFeature => "any part of the feature",
        DimensionModif::AnyCrossSection => "any cross section",
        DimensionModif::SpecificFixedCrossSection => "specific fixed cross section",
        DimensionModif::CommonTolerance => "common tolerance",
        DimensionModif::FreeStateCondition => "free state condition",
    }
}
