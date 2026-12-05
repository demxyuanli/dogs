//! XCAFDimTolObjects enums used by GDTProperty.

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DimensionType {
    /// `XCAFDimTolObjects_DimensionType_Location_None` (discriminant 0).
    #[default]
    LocationNone,
    LocationCurvedDistance,
    LocationLinearDistance,
    LocationLinearDistanceFromCenterToOuter,
    LocationLinearDistanceFromCenterToInner,
    LocationLinearDistanceFromOuterToCenter,
    LocationLinearDistanceFromOuterToOuter,
    LocationLinearDistanceFromOuterToInner,
    LocationLinearDistanceFromInnerToCenter,
    LocationLinearDistanceFromInnerToOuter,
    LocationLinearDistanceFromInnerToInner,
    LocationAngular,
    LocationOriented,
    LocationWithPath,
    SizeCurveLength,
    SizeDiameter,
    SizeSphericalDiameter,
    SizeRadius,
    SizeSphericalRadius,
    SizeToroidalMinorDiameter,
    SizeToroidalMajorDiameter,
    SizeToroidalMinorRadius,
    SizeToroidalMajorRadius,
    SizeToroidalHighMajorDiameter,
    SizeToroidalLowMajorDiameter,
    SizeToroidalHighMajorRadius,
    SizeToroidalLowMajorRadius,
    SizeThickness,
    SizeAngular,
    SizeWithPath,
    CommonLabel,
    DimensionPresentation,
}

/// `XCAFDimTolObjects_AngularQualifier`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AngularQualifier {
    #[default]
    None,
    Small,
    Large,
    Equal,
}

/// `XCAFDimTolObjects_DimensionQualifier` discriminants (OCCT enum order:
/// `None`, `Min`, `Max`, `Avg`).
pub mod dimension_qualifier_code {
    pub const NONE: i32 = 0;
    pub const MIN: i32 = 1;
    pub const MAX: i32 = 2;
    pub const AVG: i32 = 3;
}

/// `XCAFDimTolObjects_AngularQualifier` discriminants (OCCT enum order:
/// `None`, `Small`, `Large`, `Equal`).
pub mod angular_qualifier_code {
    pub const NONE: i32 = 0;
    pub const SMALL: i32 = 1;
    pub const LARGE: i32 = 2;
    pub const EQUAL: i32 = 3;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DimensionQualifier {
    #[default]
    None,
    Max,
    Min,
    Avg,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DatumTargetType {
    #[default]
    Area,
    Line,
    Circle,
    Rectangle,
    Point,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeomToleranceTypeValue {
    #[default]
    None,
    Diameter,
    SphericalDiameter,
}

/// `XCAFDimTolObjects_GeomToleranceZoneModif` (OCCT enum order:
/// None, Projected, Runout, NonUniform).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeomToleranceZoneModif {
    #[default]
    None,
    Projected,
    Runout,
    NonUniform,
}

/// `XCAFDimTolObjects_GeomToleranceZoneModif` discriminants.
pub mod zone_modif_code {
    pub const NONE: i32 = 0;
    pub const PROJECTED: i32 = 1;
    pub const RUNOUT: i32 = 2;
    pub const NON_UNIFORM: i32 = 3;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DimensionModif {
    #[default]
    ControlledRadius,
    Square,
    StatisticalTolerance,
    ContinuousFeature,
    TwoPointSize,
    LocalSizeDefinedBySphere,
    LeastSquaresAssociationCriterion,
    MaximumInscribedAssociation,
    MinimumCircumscribedAssociation,
    CircumferenceDiameter,
    AreaDiameter,
    VolumeDiameter,
    MaximumSize,
    MinimumSize,
    AverageSize,
    MedianSize,
    MidRangeSize,
    RangeOfSizes,
    AnyRestrictedPortionOfFeature,
    AnyCrossSection,
    SpecificFixedCrossSection,
    CommonTolerance,
    FreeStateCondition,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DimensionFormVariance {
    #[default]
    None,
    A,
    B,
    C,
    Cd,
    D,
    E,
    Ef,
    F,
    Fg,
    G,
    H,
    Js,
    J,
    K,
    M,
    N,
    P,
    R,
    S,
    T,
    U,
    V,
    X,
    Y,
    Z,
    Za,
    Zb,
    Zc,
    Zd,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DimensionGrade {
    #[default]
    None,
    IT01,
    IT0,
    IT1,
    IT2,
    IT3,
    IT4,
    IT5,
    IT6,
    IT7,
    IT8,
    IT9,
    IT10,
    IT11,
    IT12,
    IT13,
    IT14,
    IT15,
    IT16,
    IT17,
    IT18,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeomToleranceType {
    #[default]
    None,
    Position,
    Concentricity,
    /// OCCT `XCAFDimTolObjects_GeomToleranceType_Coaxiality` (`getTolType`).
    Coaxiality,
    Symmetry,
    Parallelism,
    Perpendicularity,
    Angularity,
    Cylindricity,
    Flatness,
    Roundness,
    Straightness,
    ProfileOfSurface,
    ProfileOfLine,
    Circularity,
    CircularRunout,
    TotalRunout,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeomToleranceModif {
    #[default]
    None,
    Any_Cross_Section,
    Common_Zone,
    Each_Radial_Element,
    Free_State,
    Least_Material_Requirement,
    Line_Element,
    Major_Diameter,
    Maximum_Material_Requirement,
    Minor_Diameter,
    Not_Convex,
    Pitch_Diameter,
    Reciprocity_Requirement,
    Separate_Requirement,
    Statistical_Tolerance,
    Tangent_Plane,
}
