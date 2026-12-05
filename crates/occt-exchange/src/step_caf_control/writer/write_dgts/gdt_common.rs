//! Shared helpers of `writeDGTsAP242`: OCCT name/enum tables, unit lookups and
//! the label -> attribute accessors used by the datum / tolerance / dimension
//! arms.

use super::*;

/// `StepDimTol_GeometricToleranceModifier` enum literals
/// (`RWStepDimTol_RWGeometricToleranceWithModifiers.cxx:180-232`).
pub(super) fn modifier_name(m: i32) -> &'static str {
    match m {
        1 => ".ANY_CROSS_SECTION.",
        2 => ".COMMON_ZONE.",
        3 => ".EACH_RADIAL_ELEMENT.",
        4 => ".FREE_STATE.",
        5 => ".LEAST_MATERIAL_REQUIREMENT.",
        6 => ".LINE_ELEMENT.",
        7 => ".MAJOR_DIAMETER.",
        8 => ".MAXIMUM_MATERIAL_REQUIREMENT.",
        9 => ".MINOR_DIAMETER.",
        10 => ".NOT_CONVEX.",
        11 => ".PITCH_DIAMETER.",
        12 => ".RECIPROCITY_REQUIREMENT.",
        13 => ".SEPARATE_REQUIREMENT.",
        14 => ".STATISTICAL_TOLERANCE.",
        15 => ".TANGENT_PLANE.",
        _ => ".MAXIMUM_MATERIAL_REQUIREMENT.",
    }
}

/// `STEPCAFControl_GDTProperty::GetGeomTolerance` (`cxx:1312-1333`) subtype.
pub(super) fn geom_tolerance_type_name(tol_type: i32) -> Option<&'static str> {
    // `XCAFDimTolObjects_GeomToleranceType`.
    match tol_type {
        1 => Some("POSITION_TOLERANCE"),
        3 => Some("SYMMETRY_TOLERANCE"),
        4 => Some("PARALLELISM_TOLERANCE"),
        5 => Some("PERPENDICULARITY_TOLERANCE"),
        6 => Some("ANGULARITY_TOLERANCE"),
        7 => Some("CYLINDRICITY_TOLERANCE"),
        8 => Some("FLATNESS_TOLERANCE"),
        9 => Some("ROUNDNESS_TOLERANCE"),
        10 => Some("STRAIGHTNESS_TOLERANCE"),
        11 => Some("SURFACE_PROFILE_TOLERANCE"),
        12 => Some("LINE_PROFILE_TOLERANCE"),
        13 => Some("CIRCULARITY_TOLERANCE"),
        14 => Some("CIRCULAR_RUNOUT_TOLERANCE"),
        15 => Some("TOTAL_RUNOUT_TOLERANCE"),
        16 => Some("COAXIALITY_TOLERANCE"),
        _ => None,
    }
}

/// `XCAFDoc_DimTolTool::GetDatumWithObjectOfTolerLabels` (`cxx:465-478`).
pub(super) fn datum_labels_of_toler(doc: &XcafDocument, tol_l: usize) -> Vec<usize> {
    let tool = DimTolTool { base: 0 };
    doc.get(tol_l)
        .map(|l| {
            l.dim_tol_links
                .iter()
                .copied()
                .filter(|&d| tool.is_datum(doc, d))
                .collect()
        })
        .unwrap_or_default()
}

/// Auxiliary `SHAPE_ASPECT` name computation (`cxx:3096-3112`): the label name
/// minus everything up to and including its first space.
pub(super) fn shape_aspect_name(name: &str) -> String {
    match name.find(' ') {
        Some(i) => name[i + 1..].to_string(),
        None => String::new(),
    }
}

/// Length unit entity for measure values (`GetUnit(theRC)`, `cxx:4305`).
///
/// `GetUnit` returns the representation context's unit; reuse an existing
/// length unit from the text when there is one, otherwise emit the millimetre
/// complex instance.
pub(super) fn ensure_mm_unit(
    records: &HashMap<usize, crate::step::Record>,
    output: &mut String,
    next_id: &mut usize,
) -> usize {
    if let Some((&id, _)) = records
        .iter()
        .find(|(_, r)| r.type_name.to_ascii_uppercase().contains("LENGTH_UNIT"))
    {
        return id;
    }
    let id = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{id}=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n"
    ));
    id
}

/// Plane-angle unit for angular measures (`GetUnit(theRC, true)`, `cxx:3614`,
/// `:4261`): the `StepBasic_SiUnitAndPlaneAngleUnit` /
/// `ConversionBasedUnitAndPlaneAngleUnit` from the representation context's
/// unit list. Falls back to emitting the radian complex instance when the
/// context carries no plane-angle unit (`GetUnit` then returns a null unit,
/// i.e. `$`; the port keeps a concrete radian so the reference stays valid).
pub(super) fn ensure_plane_angle_unit(
    records: &HashMap<usize, crate::step::Record>,
    context: Option<usize>,
    cache: &mut HashMap<Option<usize>, usize>,
    output: &mut String,
    next_id: &mut usize,
) -> usize {
    if let Some(&id) = cache.get(&context) {
        return id;
    }
    let found = context.and_then(|ctx| {
        let rec = records.get(&ctx)?;
        let mut units: Vec<usize> = Vec::new();
        for a in &rec.args {
            units.extend(crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str())));
        }
        units.into_iter().find(|u| {
            records
                .get(u)
                .map(|r| {
                    let t = r.type_name.to_ascii_uppercase();
                    t.contains("PLANE_ANGLE_UNIT")
                        || r.members
                            .iter()
                            .any(|(mt, _)| mt.to_ascii_uppercase().contains("PLANE_ANGLE_UNIT"))
                })
                .unwrap_or(false)
        })
    });
    let id = match found {
        Some(u) => u,
        None => {
            let u = *next_id;
            *next_id += 1;
            output.push_str(&format!(
                "#{u}=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n"
            ));
            u
        }
    };
    cache.insert(context, id);
    id
}

/// STEP real literal.
pub(super) fn step_num(v: f64) -> String {
    if v.fract() == 0.0 {
        format!("{:.1}", v)
    } else {
        format!("{v}")
    }
}

pub(super) fn ref_list(ids: &[usize]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// `myGDTCommonPDS` (`cxx:4935-4940`): the first `PRODUCT_DEFINITION_SHAPE` of
/// the model.
pub(super) fn first_pds(records: &HashMap<usize, crate::step::Record>) -> Option<usize> {
    records.iter().find_map(|(&id, r)| {
        r.type_name
            .eq_ignore_ascii_case("PRODUCT_DEFINITION_SHAPE")
            .then_some(id)
    })
}

/// `XCAFDimTolObjects_DimensionType` discriminant -> STEP `ANGLE_RELATOR`
/// (`cxx:5170-5189`, `:5210-5229`).
pub(super) fn angle_relator(angular_qualifier: i32) -> &'static str {
    use crate::step_caf_control::gdt_property::angular_qualifier_code as c;
    match angular_qualifier {
        c::SMALL => ".SMALL.",
        c::LARGE => ".LARGE.",
        _ => ".EQUAL.",
    }
}

/// `context_of_items` of a representation entity, i.e. the `dummyRC` OCCT keeps
/// from the last `writeShapeAspect` (`cxx:3121-3126`).
pub(super) fn representation_context_of(
    records: &HashMap<usize, crate::step::Record>,
    repr: Option<usize>,
) -> Option<usize> {
    let rec = records.get(&repr?)?;
    crate::step::dim_tol::parse_util::opt_ref(rec.args.last().map(String::as_str))
}

/// `STEPCAFControl_GDTProperty::GetDimModifierName` (`cxx:993-1060`).
pub(super) fn dimension_modif_name(code: i32) -> &'static str {
    use crate::step_caf_control::gdt_property::{get_dim_modifier_name, DimensionModif};
    // `XCAFDimTolObjects_DimensionModif` follows the port enum order.
    let m = match code {
        0 => DimensionModif::ControlledRadius,
        1 => DimensionModif::Square,
        2 => DimensionModif::StatisticalTolerance,
        3 => DimensionModif::ContinuousFeature,
        4 => DimensionModif::TwoPointSize,
        5 => DimensionModif::LocalSizeDefinedBySphere,
        6 => DimensionModif::LeastSquaresAssociationCriterion,
        7 => DimensionModif::MaximumInscribedAssociation,
        8 => DimensionModif::MinimumCircumscribedAssociation,
        9 => DimensionModif::CircumferenceDiameter,
        10 => DimensionModif::AreaDiameter,
        11 => DimensionModif::VolumeDiameter,
        12 => DimensionModif::MaximumSize,
        13 => DimensionModif::MinimumSize,
        14 => DimensionModif::AverageSize,
        15 => DimensionModif::MedianSize,
        16 => DimensionModif::MidRangeSize,
        17 => DimensionModif::RangeOfSizes,
        18 => DimensionModif::AnyRestrictedPortionOfFeature,
        19 => DimensionModif::AnyCrossSection,
        20 => DimensionModif::SpecificFixedCrossSection,
        21 => DimensionModif::CommonTolerance,
        _ => DimensionModif::FreeStateCondition,
    };
    get_dim_modifier_name(m)
}

pub(super) struct DatumAttr {
    pub(super) data: crate::xcaf_doc::attrs::dim_tol::DatumData,
}

pub(super) fn datum_attr(doc: &XcafDocument, label: usize) -> Option<DatumAttr> {
    match doc.get(label)?.dgt.as_ref()? {
        crate::xcaf_doc::attrs::dim_tol::DgtAttr::Datum(d) => Some(DatumAttr { data: d.clone() }),
        _ => None,
    }
}

pub(super) struct GeomTolAttr {
    pub(super) data: crate::xcaf_doc::attrs::dim_tol::GeomToleranceData,
}

pub(super) fn geom_tol_attr(doc: &XcafDocument, label: usize) -> Option<GeomTolAttr> {
    match doc.get(label)?.dgt.as_ref()? {
        crate::xcaf_doc::attrs::dim_tol::DgtAttr::GeomTolerance(g) => {
            Some(GeomTolAttr { data: g.clone() })
        }
        _ => None,
    }
}

pub(super) struct DimensionAttr {
    pub(super) data: crate::xcaf_doc::attrs::dim_tol::DimensionData,
}

pub(super) fn dimension_attr(doc: &XcafDocument, label: usize) -> Option<DimensionAttr> {
    match doc.get(label)?.dgt.as_ref()? {
        crate::xcaf_doc::attrs::dim_tol::DgtAttr::Dimension(d) => {
            Some(DimensionAttr { data: d.clone() })
        }
        _ => None,
    }
}
