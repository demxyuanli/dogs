//! GDT entity kind classification and `getTolType`
//! (`STEPCAFControl_Reader.cxx:5001-5107`).

use crate::step_caf_control::gdt_property::{
    get_geom_tolerance_type_from_xcaf, GeomToleranceType,
};

/// Coarse STEP entity class used by `ReadGDTs` / `createGDTObjectInXCAF`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GdtEntKind {
    DimensionalSize,
    DimensionalLocation,
    GeometricTolerance,
    DraughtingCallout,
    AnnotationOccurrence,
    TessellatedAnnotationOccurrence,
}

/// Finer geometric-tolerance subtype for `getTolType` (`cxx:5001-5107`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeomTolSubtype {
    Generic,
    Angularity,
    CircularRunout,
    Roundness,
    Coaxiality,
    Concentricity,
    Cylindricity,
    Flatness,
    Parallelism,
    Perpendicularity,
    Position,
    LineProfile,
    SurfaceProfile,
    Straightness,
    Symmetry,
    TotalRunout,
    /// Complex `GeoTolAndGeoTolWthDatRef*` family — type from member enum.
    WithDatRef(i32),
    WithMaxTol(i32),
    WithMod(i32),
    WithDatRefAndMaxTol(i32),
    WithDatRefAndMod(i32),
    WithDatRefAndUneqDis(i32),
    WithDatRefAndModGeoTolAndPosTol,
}

/// Classify a STEP type name (upper case) into a GDT entity kind.
pub fn classify_gdt_type_name(type_name: &str) -> Option<GdtEntKind> {
    let t = type_name.trim();
    let u = t.to_ascii_uppercase();
    match u.as_str() {
        "DIMENSIONAL_SIZE"
        | "DIMENSIONAL_SIZE_WITH_PATH"
        | "EDGE_SIZE"
        | "MEASURE_QUALIFICATION" => Some(GdtEntKind::DimensionalSize),
        "DIMENSIONAL_LOCATION"
        | "DIMENSIONAL_LOCATION_WITH_PATH"
        | "ANGULAR_LOCATION"
        | "DIRECTED_DIMENSIONAL_LOCATION" => Some(GdtEntKind::DimensionalLocation),
        "DRAUGHTING_CALLOUT" => Some(GdtEntKind::DraughtingCallout),
        "ANNOTATION_OCCURRENCE" | "STYLED_ITEM" => Some(GdtEntKind::AnnotationOccurrence),
        "TESSELLATED_ANNOTATION_OCCURRENCE" => Some(GdtEntKind::TessellatedAnnotationOccurrence),
        _ if is_geometric_tolerance_type(&u) => Some(GdtEntKind::GeometricTolerance),
        _ => None,
    }
}

fn is_geometric_tolerance_type(u: &str) -> bool {
    u.contains("GEOMETRIC_TOLERANCE")
        || u.ends_with("_TOLERANCE")
            && (u.contains("ANGULARITY")
                || u.contains("RUNOUT")
                || u.contains("ROUNDNESS")
                || u.contains("COAXIALITY")
                || u.contains("CONCENTRICITY")
                || u.contains("CYLINDRICITY")
                || u.contains("FLATNESS")
                || u.contains("PARALLELISM")
                || u.contains("PERPENDICULARITY")
                || u.contains("POSITION")
                || u.contains("LINE_PROFILE")
                || u.contains("SURFACE_PROFILE")
                || u.contains("STRAIGHTNESS")
                || u.contains("SYMMETRY")
                || u.contains("CIRCULARITY"))
        || u.starts_with("GEO_TOL_AND_")
}

/// Map a STEP type name to a geom-tolerance subtype (`getTolType` arms).
pub fn geom_tol_subtype(type_name: &str) -> GeomTolSubtype {
    let u = type_name.trim().to_ascii_uppercase();
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_DAT_REF_AND_MOD_GEO_TOL_AND_POS_TOL") {
        return GeomTolSubtype::WithDatRefAndModGeoTolAndPosTol;
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_DAT_REF_AND_GEO_TOL_WTH_MAX_TOL") {
        return GeomTolSubtype::WithDatRefAndMaxTol(0);
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_DAT_REF_AND_GEO_TOL_WTH_MOD") {
        return GeomTolSubtype::WithDatRefAndMod(0);
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_DAT_REF_AND_UNEQ_DIS") {
        return GeomTolSubtype::WithDatRefAndUneqDis(0);
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_DAT_REF") {
        return GeomTolSubtype::WithDatRef(0);
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_MAX_TOL") {
        return GeomTolSubtype::WithMaxTol(0);
    }
    if u.contains("GEO_TOL_AND_GEO_TOL_WTH_MOD") {
        return GeomTolSubtype::WithMod(0);
    }
    if u.contains("ANGULARITY") {
        return GeomTolSubtype::Angularity;
    }
    if u.contains("CIRCULAR_RUNOUT") {
        return GeomTolSubtype::CircularRunout;
    }
    if u.contains("TOTAL_RUNOUT") {
        return GeomTolSubtype::TotalRunout;
    }
    if u.contains("ROUNDNESS") || u.contains("CIRCULARITY") {
        return GeomTolSubtype::Roundness;
    }
    if u.contains("COAXIALITY") {
        return GeomTolSubtype::Coaxiality;
    }
    if u.contains("CONCENTRICITY") {
        return GeomTolSubtype::Concentricity;
    }
    if u.contains("CYLINDRICITY") {
        return GeomTolSubtype::Cylindricity;
    }
    if u.contains("FLATNESS") {
        return GeomTolSubtype::Flatness;
    }
    if u.contains("PARALLELISM") {
        return GeomTolSubtype::Parallelism;
    }
    if u.contains("PERPENDICULARITY") {
        return GeomTolSubtype::Perpendicularity;
    }
    if u.contains("POSITION") {
        return GeomTolSubtype::Position;
    }
    if u.contains("LINE_PROFILE") {
        return GeomTolSubtype::LineProfile;
    }
    if u.contains("SURFACE_PROFILE") {
        return GeomTolSubtype::SurfaceProfile;
    }
    if u.contains("STRAIGHTNESS") {
        return GeomTolSubtype::Straightness;
    }
    if u.contains("SYMMETRY") {
        return GeomTolSubtype::Symmetry;
    }
    GeomTolSubtype::Generic
}

/// `getTolType` (`cxx:5001-5107`).
///
/// For `WithDatRef*` / `WithMaxTol*` / `WithMod*` arms, `member_type` is the
/// `GetToleranceType()` integer from the STEP complex entity. When the typed
/// STEP table is absent, pass `0` and the subtype name arms still apply.
pub fn get_tol_type(subtype: GeomTolSubtype, member_type: i32) -> Option<GeomToleranceType> {
    let ty = match subtype {
        GeomTolSubtype::WithDatRef(t)
        | GeomTolSubtype::WithMaxTol(t)
        | GeomTolSubtype::WithMod(t)
        | GeomTolSubtype::WithDatRefAndMaxTol(t)
        | GeomTolSubtype::WithDatRefAndMod(t)
        | GeomTolSubtype::WithDatRefAndUneqDis(t) => {
            let use_t = if member_type != 0 { member_type } else { t };
            crate::step_caf_control::gdt_property::get_geom_tolerance_type_to_xcaf(use_t)
        }
        GeomTolSubtype::WithDatRefAndModGeoTolAndPosTol | GeomTolSubtype::Position => {
            GeomToleranceType::Position
        }
        GeomTolSubtype::Angularity => GeomToleranceType::Angularity,
        GeomTolSubtype::CircularRunout => GeomToleranceType::CircularRunout,
        GeomTolSubtype::Roundness => GeomToleranceType::Roundness,
        GeomTolSubtype::Coaxiality => GeomToleranceType::Coaxiality,
        GeomTolSubtype::Concentricity => GeomToleranceType::Concentricity,
        GeomTolSubtype::Cylindricity => GeomToleranceType::Cylindricity,
        GeomTolSubtype::Flatness => GeomToleranceType::Flatness,
        GeomTolSubtype::Parallelism => GeomToleranceType::Parallelism,
        GeomTolSubtype::Perpendicularity => GeomToleranceType::Perpendicularity,
        GeomTolSubtype::LineProfile => GeomToleranceType::ProfileOfLine,
        GeomTolSubtype::SurfaceProfile => GeomToleranceType::ProfileOfSurface,
        GeomTolSubtype::Straightness => GeomToleranceType::Straightness,
        GeomTolSubtype::Symmetry => GeomToleranceType::Symmetry,
        GeomTolSubtype::TotalRunout => GeomToleranceType::TotalRunout,
        GeomTolSubtype::Generic => GeomToleranceType::None,
    };
    Some(ty)
}

/// Encode `GeomToleranceType` as the i32 stored on `GeomToleranceData::tol_type`.
pub fn tol_type_code(ty: GeomToleranceType) -> i32 {
    get_geom_tolerance_type_from_xcaf(ty)
}

/// Legacy AP214 `kind` codes used by `SetDimTol` (`cxx:4200-4299`).
#[allow(dead_code)]
pub fn legacy_dim_tol_kind(subtype: GeomTolSubtype) -> Option<i32> {
    match subtype {
        GeomTolSubtype::Angularity => Some(24),
        GeomTolSubtype::CircularRunout => Some(25),
        GeomTolSubtype::Coaxiality => Some(26),
        GeomTolSubtype::Concentricity => Some(27),
        GeomTolSubtype::Parallelism => Some(28),
        GeomTolSubtype::Perpendicularity => Some(29),
        GeomTolSubtype::Symmetry => Some(30),
        GeomTolSubtype::TotalRunout => Some(31),
        GeomTolSubtype::Cylindricity => Some(38),
        GeomTolSubtype::Flatness => Some(39),
        GeomTolSubtype::LineProfile => Some(40),
        GeomTolSubtype::Position | GeomTolSubtype::WithDatRefAndModGeoTolAndPosTol => Some(41),
        GeomTolSubtype::Roundness => Some(42),
        GeomTolSubtype::Straightness => Some(43),
        GeomTolSubtype::SurfaceProfile => Some(44),
        _ => None,
    }
}
