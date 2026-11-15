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
        DimensionType::LocationNone | DimensionType::CommonLabel => "",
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

/// `GetTolValueType` to name (`cxx:1519+`).
pub fn get_tol_value_type_name(ty: GeomToleranceTypeValue) -> &'static str {
    match ty {
        GeomToleranceTypeValue::None => "",
        GeomToleranceTypeValue::Diameter => "cylindrical or circular",
        GeomToleranceTypeValue::SphericalDiameter => "spherical",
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
