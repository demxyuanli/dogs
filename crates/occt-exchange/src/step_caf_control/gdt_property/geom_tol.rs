//! GeomTolerance type / modifier maps (`cxx:1270-1380`).

use super::enums::{GeomToleranceModif, GeomToleranceType};

/// `GetGeomToleranceType` XCAF -> STEP-ish discriminant (`cxx:1270+`).
pub fn get_geom_tolerance_type_from_xcaf(ty: GeomToleranceType) -> i32 {
    match ty {
        GeomToleranceType::None => 0,
        GeomToleranceType::Position => 1,
        GeomToleranceType::Concentricity => 2,
        GeomToleranceType::Coaxiality => 16,
        GeomToleranceType::Symmetry => 3,
        GeomToleranceType::Parallelism => 4,
        GeomToleranceType::Perpendicularity => 5,
        GeomToleranceType::Angularity => 6,
        GeomToleranceType::Cylindricity => 7,
        GeomToleranceType::Flatness => 8,
        GeomToleranceType::Roundness => 9,
        GeomToleranceType::Straightness => 10,
        GeomToleranceType::ProfileOfSurface => 11,
        GeomToleranceType::ProfileOfLine => 12,
        GeomToleranceType::Circularity => 13,
        GeomToleranceType::CircularRunout => 14,
        GeomToleranceType::TotalRunout => 15,
    }
}

/// Reverse map (`cxx` overload).
pub fn get_geom_tolerance_type_to_xcaf(step_ty: i32) -> GeomToleranceType {
    match step_ty {
        1 => GeomToleranceType::Position,
        2 => GeomToleranceType::Concentricity,
        3 => GeomToleranceType::Symmetry,
        4 => GeomToleranceType::Parallelism,
        5 => GeomToleranceType::Perpendicularity,
        6 => GeomToleranceType::Angularity,
        7 => GeomToleranceType::Cylindricity,
        8 => GeomToleranceType::Flatness,
        9 => GeomToleranceType::Roundness,
        10 => GeomToleranceType::Straightness,
        11 => GeomToleranceType::ProfileOfSurface,
        12 => GeomToleranceType::ProfileOfLine,
        13 => GeomToleranceType::Circularity,
        14 => GeomToleranceType::CircularRunout,
        15 => GeomToleranceType::TotalRunout,
        16 => GeomToleranceType::Coaxiality,
        _ => GeomToleranceType::None,
    }
}

/// `GetGeomToleranceModifier` (`cxx`).
pub fn get_geom_tolerance_modifier(m: GeomToleranceModif) -> i32 {
    match m {
        GeomToleranceModif::None => 0,
        GeomToleranceModif::Any_Cross_Section => 1,
        GeomToleranceModif::Common_Zone => 2,
        GeomToleranceModif::Each_Radial_Element => 3,
        GeomToleranceModif::Free_State => 4,
        GeomToleranceModif::Least_Material_Requirement => 5,
        GeomToleranceModif::Line_Element => 6,
        GeomToleranceModif::Major_Diameter => 7,
        GeomToleranceModif::Maximum_Material_Requirement => 8,
        GeomToleranceModif::Minor_Diameter => 9,
        GeomToleranceModif::Not_Convex => 10,
        GeomToleranceModif::Pitch_Diameter => 11,
        GeomToleranceModif::Reciprocity_Requirement => 12,
        GeomToleranceModif::Separate_Requirement => 13,
        GeomToleranceModif::Statistical_Tolerance => 14,
        GeomToleranceModif::Tangent_Plane => 15,
    }
}

/// Human-readable geom-tolerance name for AttributeInfo-style dumps.
pub fn geom_tolerance_type_name(ty: GeomToleranceType) -> &'static str {
    match ty {
        GeomToleranceType::None => "",
        GeomToleranceType::Position => "position",
        GeomToleranceType::Concentricity => "concentricity",
        GeomToleranceType::Coaxiality => "coaxiality",
        GeomToleranceType::Symmetry => "symmetry",
        GeomToleranceType::Parallelism => "parallelism",
        GeomToleranceType::Perpendicularity => "perpendicularity",
        GeomToleranceType::Angularity => "angularity",
        GeomToleranceType::Cylindricity => "cylindricity",
        GeomToleranceType::Flatness => "flatness",
        GeomToleranceType::Roundness => "roundness",
        GeomToleranceType::Straightness => "straightness",
        GeomToleranceType::ProfileOfSurface => "profile of surface",
        GeomToleranceType::ProfileOfLine => "profile of line",
        GeomToleranceType::Circularity => "circularity",
        GeomToleranceType::CircularRunout => "circular runout",
        GeomToleranceType::TotalRunout => "total runout",
    }
}
