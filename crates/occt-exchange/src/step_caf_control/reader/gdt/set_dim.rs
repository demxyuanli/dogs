//! `setDimObjectToXCAF` (`STEPCAFControl_Reader.cxx:4490-4998`).

use crate::step::construct::scale_measure_value;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::step_caf_control::gdt_property::{
    dimension_qualifier_code, get_dim_modifiers, get_dim_qualifier_type, get_dim_type,
    DimensionQualifier,
};
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DimensionData};
use crate::xcaf_doc::XcafDocument;

use super::annotation::read_annotation;
use super::super::CafReader;

/// Values collected for a dimension object before `SetObject` (`cxx:4775-`).
#[derive(Debug, Clone, Default)]
pub struct DimObjectInput {
    pub values: Vec<f64>,
    /// Name attribute of the `DIMENSIONAL_SIZE` / `DIMENSIONAL_LOCATION`
    /// entity (`aDimSize->Name()` / `aDimLocation->Name()`, `cxx:4844-4852`).
    pub type_name: Option<String>,
    pub qualifier_name: Option<String>,
    pub modifier_descriptions: Vec<String>,
    pub descriptions: Vec<(String, String)>,
    pub is_plus_minus: bool,
    pub ent_id: usize,
    /// `(hole, form_variance, grade)` from a `LimitsAndFits`
    /// (`cxx:4768-4771`, `:4824-4832`).
    pub tolerance_class: Option<(bool, i32, i32)>,
    /// `(left, right)` from the `ValueFormatTypeQualifier` (`cxx:4813-4822`).
    pub decimal_places: (i32, i32),
    /// `ANGULAR_SIZE` / `ANGULAR_LOCATION` `angle_selection`
    /// (`cxx:4855-4898`).
    pub angular_qualifier: i32,
    /// `XCAFDimTolObjects_DimensionType` override for the arms `GetDimType`
    /// cannot name (`cxx:4855-4922`).
    pub type_override: Option<i32>,
    /// `DimensionalSizeWithPath::Path()` / `DimensionalLocationWithPath::Path()`
    /// (`cxx:4906-4921`).
    pub path_shape_aspect: Option<usize>,
    /// `SetDirection(theDir)` for an `AXIS2_PLACEMENT_3D` named "orientation"
    /// (`cxx:4961-4981`).
    pub direction: Option<(f64, f64, f64)>,
    /// `anAP` -- the `StepGeom_Axis2Placement3d` seen among the representation
    /// items (`cxx:4667-4668`).
    pub axis2_placement: Option<usize>,
    /// `readConnectionPoints` output (`cxx:2954-3086`): derived geometry
    /// points / axes and their names.
    pub connection: ConnectionPoints,
}

/// `XCAFDimTolObjects_DimensionObject` connection-point setters
/// (`readConnectionPoints` `cxx:3014-3021`, `:3064-3082`).
#[derive(Debug, Clone, Default)]
pub struct ConnectionPoints {
    pub point: Option<occt_core::gp::GpPnt>,
    pub point2: Option<occt_core::gp::GpPnt>,
    pub axis: Option<occt_core::gp::GpAx2>,
    pub axis2: Option<occt_core::gp::GpAx2>,
    pub name: Option<String>,
    pub name2: Option<String>,
}

/// Collect dimension measure / qualifier graph (`cxx:4523-4773`, `:4780-4984`).
pub fn collect_dim_object_input(idx: &GdtEntityIndex, ent_id: usize) -> DimObjectInput {
    let mut input = DimObjectInput {
        ent_id,
        ..Default::default()
    };
    // `cxx:4844-4852`: the type comes from the entity's `name` attribute, not
    // from the entity type.
    input.type_name = dimension_entity_name(idx, ent_id);
    // `cxx:4855-4922`: angular quantifier / with-path fallbacks when
    // `GetDimType` did not recognise the name.
    classify_dimension_entity(idx, ent_id, &mut input);

    for &sharer in idx.sharings_of(ent_id) {
        let Some(sty) = idx.type_name(sharer).map(type_upper) else {
            continue;
        };
        if sty.contains("PLUS_MINUS_TOLERANCE") {
            input.is_plus_minus = true;
            // ToleranceMethodDefinition select (`cxx:4680-4771`): case 1 is a
            // `ToleranceValue`, case 2 a `LimitsAndFits`.
            for &shared in idx.shareds_of(sharer) {
                collect_plus_minus_bounds(idx, shared, &mut input);
            }
            // `aLAF = aTMD.LimitsAndFits()` (`cxx:4768-4770`).
            let args = idx
                .records
                .get(&sharer)
                .map(|r| r.args.clone())
                .unwrap_or_default();
            for arg in &args {
                for id in crate::step::dim_tol::parse_util::ref_or_list(Some(arg.as_str())) {
                    if let Some((hole, form, grade)) = read_limits_and_fits(idx, id) {
                        input.tolerance_class = Some((hole, form, grade));
                    }
                }
            }
            continue;
        }
        if !sty.contains("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION") {
            continue;
        }
        for &repr in idx.shareds_of(sharer) {
            if !idx.is_kind_of(repr, |t| {
                let u = type_upper(t);
                u.contains("SHAPE_DIMENSION_REPRESENTATION") || u.contains("REPRESENTATION")
            }) {
                continue;
            }
            collect_repr_items(idx, repr, &mut input);
        }
        for &repr in idx.sharings_of(sharer) {
            collect_repr_items(idx, repr, &mut input);
        }
    }

    // `orientation` axis placement -> `SetDirection` (`cxx:4966-4981`).
    if let Some(ap) = input.axis2_placement {
        input.direction = read_orientation_direction(idx, ap);
    }
    // `readConnectionPoints(theTR, theEnt, aDimObj, ...)` (`cxx:4993`).
    input.connection = read_connection_points(idx, ent_id);
    input
}

/// `readConnectionPoints` (`cxx:2954-3086`): derived geometry of a semantic
/// dimension.
///
/// `aFact` comes from `PrepareUnits(aSDR, ...)` in OCCT (`cxx:2986-2991`); the
/// port scales with `1.0`, matching `read_annotation`.
fn read_connection_points(idx: &GdtEntityIndex, ent_id: usize) -> ConnectionPoints {
    let mut out = ConnectionPoints::default();
    let ty = type_upper(idx.type_name(ent_id).unwrap_or(""));
    let end = if ty.contains("DIMENSIONAL_LOCATION") {
        3 // `RelatingShapeAspect` / `RelatedShapeAspect` (`cxx:3030-3033`).
    } else {
        0 // `DIMENSIONAL_SIZE::AppliesTo()` (`cxx:2997-2998`).
    };
    let rec = idx.records.get(&ent_id);
    let sa_at = |i: usize| -> Option<usize> {
        rec.and_then(|r| r.args.get(i))
            .and_then(|a| crate::step::dim_tol::parse_util::opt_ref(Some(a.as_str())))
            .filter(|id| {
                idx.type_name(*id)
                    .map(|t| type_upper(t).contains("DERIVED_SHAPE_ASPECT"))
                    .unwrap_or(false)
            })
    };
    let first = sa_at(end);
    let second = if end == 3 { sa_at(end + 1) } else { None };
    // `if (aDSA1.IsNull() && aDSA2.IsNull()) return;` (`cxx:3035-3038`).
    if first.is_none() && second.is_none() {
        return out;
    }
    if let Some(item) = first.and_then(|dsa| connection_item_of(idx, dsa)) {
        if item.is_point {
            out.point = item.point;
        } else {
            out.axis = item.axis;
        }
        out.name = item.name;
    }
    if let Some(item) = second.and_then(|dsa| connection_item_of(idx, dsa)) {
        if item.is_point {
            out.point2 = item.point;
        } else {
            out.axis2 = item.axis;
        }
        out.name2 = item.name;
    }
    out
}

/// `retrieveConnectionPointFromGISU` (`cxx:2910-2951`).
struct ConnectionItem {
    is_point: bool,
    point: Option<occt_core::gp::GpPnt>,
    axis: Option<occt_core::gp::GpAx2>,
    name: Option<String>,
}

fn connection_item_of(idx: &GdtEntityIndex, dsa: usize) -> Option<ConnectionItem> {
    // `Sharings(aDSA)` -> first `GeometricItemSpecificUsage`
    // (`cxx:3003-3008`, `:3042-3058`).
    let gisu = idx
        .sharings_of(dsa)
        .iter()
        .copied()
        .find(|id| idx.gisus.contains_key(id))?;
    let item = *idx.gisus.get(&gisu)?.identified_item.first()?;
    let name = idx
        .records
        .get(&item)
        .map(|r| crate::step::dim_tol::parse_util::req_str(r.args.first().map(String::as_str)));
    let item_ty = type_upper(idx.type_name(item).unwrap_or(""));
    if item_ty.contains("CARTESIAN_POINT") {
        // `gp_Pnt aLoc(coords * theFact)` (`cxx:2926-2932`).
        let point = super::annotation::cartesian_point(idx, item, 1.0)?;
        return Some(ConnectionItem {
            is_point: true,
            point: Some(point),
            axis: None,
            name,
        });
    }
    if item_ty.contains("AXIS2_PLACEMENT") {
        // `StepToGeom::MakeAxis2Placement` (`cxx:2943-2948`).
        let axis = super::annotation::axis2_from_a2p3d(idx, item, 1.0)?;
        return Some(ConnectionItem {
            is_point: false,
            point: None,
            axis: Some(axis),
            name,
        });
    }
    None
}

/// `AXIS2_PLACEMENT_3D('orientation', loc, #axis, #ref_dir)` ->
/// `(x, y, z)` from `RefDirection` (`cxx:4966-4981`).
///
/// OCCT requires a non-null `RefDirection`, a non-null `Axis` and the exact
/// name `"orientation"`; the writer stores the direction in `Axis` with
/// `HasRefDirection = false` (`cxx:3773-3775`), so files produced by OCCT
/// itself do not satisfy this arm -- the port keeps that control flow.
fn read_orientation_direction(idx: &GdtEntityIndex, ap: usize) -> Option<(f64, f64, f64)> {
    let rec = idx.records.get(&ap)?;
    let name = crate::step::dim_tol::parse_util::req_str(rec.args.first().map(String::as_str));
    if name != "orientation" {
        return None;
    }
    let axis_present = rec
        .args
        .get(2)
        .map(|a| !a.trim().is_empty() && a.trim() != "$")
        .unwrap_or(false);
    if !axis_present {
        return None;
    }
    let ref_dir = crate::step::dim_tol::parse_util::ref_or_list(
        rec.args.get(3).map(String::as_str),
    )
    .into_iter()
    .next()?;
    // `DirectionRatios()` with `NbDirectionRatios() >= 3`, or `== 2`
    // (z = 0).
    let dir_rec = idx.records.get(&ref_dir)?;
    let list = dir_rec.args.get(1).map(String::as_str).unwrap_or("");
    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
    let values: Vec<f64> = inner
        .split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect();
    match values.len() {
        n if n >= 3 => Some((values[0], values[1], values[2])),
        2 => Some((values[0], values[1], 0.0)),
        _ => None,
    }
}

/// `aDimSize->Name()` / `aDimLocation->Name()` (`cxx:4844-4852`).
fn dimension_entity_name(idx: &GdtEntityIndex, ent_id: usize) -> Option<String> {
    let rec = idx.records.get(&ent_id)?;
    let ty = type_upper(idx.type_name(ent_id).unwrap_or(""));
    // `DIMENSIONAL_SIZE(applies_to, name)`; everything else keeps the name in
    // the first attribute (`DIMENSIONAL_LOCATION(name, ...)`).
    let raw = if ty.contains("DIMENSIONAL_SIZE") {
        rec.args.get(1)
    } else {
        rec.args.first()
    }?;
    let name = crate::step::dim_tol::parse_util::req_str(Some(raw.as_str()));
    if name.is_empty() {
        None
    } else {
        Some(name)
    }
}

/// `cxx:4855-4922`: angular qualifier plus `Size_WithPath` /
/// `Location_WithPath` detection through the concrete STEP subtype.
fn classify_dimension_entity(idx: &GdtEntityIndex, ent_id: usize, input: &mut DimObjectInput) {
    use crate::step_caf_control::gdt_property::{get_dim_type, DimensionType};

    let ty = type_upper(idx.type_name(ent_id).unwrap_or(""));
    let known = input
        .type_name
        .as_deref()
        .and_then(get_dim_type)
        .is_some();
    let is_size = ty.contains("DIMENSIONAL_SIZE");
    if !known {
        if is_size && ty.contains("ANGULAR_SIZE") {
            input.type_override = Some(DimensionType::SizeAngular as i32);
            input.angular_qualifier = angle_selection_code(idx, ent_id, 2);
        } else if !is_size && ty.contains("ANGULAR_LOCATION") {
            input.type_override = Some(DimensionType::LocationAngular as i32);
            input.angular_qualifier = angle_selection_code(idx, ent_id, 5);
        } else if is_size && ty.contains("DIMENSIONAL_SIZE_WITH_PATH") {
            input.type_override = Some(DimensionType::SizeWithPath as i32);
        } else if !is_size && ty.contains("DIMENSIONAL_LOCATION_WITH_PATH") {
            input.type_override = Some(DimensionType::LocationWithPath as i32);
        }
    }
    // `aPSA = aDimSizeWithPath->Path()` / `aDimLocWithPath->Path()`
    // (`cxx:4906-4921`): 3rd argument of `DIMENSIONAL_SIZE_WITH_PATH`
    // (`applies_to, name, path`) and 5th of `DIMENSIONAL_LOCATION_WITH_PATH`
    // (`name, description, sa1, sa2, path`, `RWStepShape_RWDimensionalLocation
    // WithPath.cxx`).
    let path_arg = if is_size && ty.contains("DIMENSIONAL_SIZE_WITH_PATH") {
        2
    } else if !is_size && ty.contains("DIMENSIONAL_LOCATION_WITH_PATH") {
        4
    } else {
        return;
    };
    input.path_shape_aspect = idx
        .records
        .get(&ent_id)
        .and_then(|r| r.args.get(path_arg))
        .and_then(|a| {
            crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str()))
                .into_iter()
                .next()
        });
}

/// `ANGLE_RELATOR` argument of `ANGULAR_SIZE` / `ANGULAR_LOCATION`
/// (`RWStepShape_RWAngularSize` / `RWStepShape_RWAngularLocation`).
fn angle_selection_code(idx: &GdtEntityIndex, ent_id: usize, arg: usize) -> i32 {
    use crate::step_caf_control::gdt_property::angular_qualifier_code as c;
    let Some(rec) = idx.records.get(&ent_id) else {
        return c::NONE;
    };
    let Some(raw) = rec.args.get(arg) else {
        return c::NONE;
    };
    match raw.trim().trim_matches('.').to_ascii_uppercase().as_str() {
        "SMALL" => c::SMALL,
        "LARGE" => c::LARGE,
        "EQUAL" => c::EQUAL,
        _ => c::NONE,
    }
}

fn collect_plus_minus_bounds(idx: &GdtEntityIndex, ent: usize, input: &mut DimObjectInput) {    let ty = idx.type_name(ent).map(type_upper).unwrap_or_default();
    if ty.contains("TOLERANCE_VALUE") || ty.contains("MEASURE") || ty.contains("REPR_ITEM") {
        if let Some(v) = read_measure_value_scaled(idx, ent) {
            input.values.push(v);
        }
    }
    for &s in idx.shareds_of(ent) {
        if let Some(v) = read_measure_value_scaled(idx, s) {
            input.values.push(v);
        }
    }
}

fn collect_repr_items(idx: &GdtEntityIndex, repr: usize, input: &mut DimObjectInput) {
    let item_ids: Vec<usize> = if let Some(rec) = idx.records.get(&repr) {
        let mut ids = crate::step::dim_tol::parse_util::ref_or_list(
            rec.args.get(1).map(String::as_str),
        );
        if ids.is_empty() {
            ids = idx.shareds_of(repr).to_vec();
        }
        ids
    } else {
        idx.shareds_of(repr).to_vec()
    };

    for item in item_ids {
        let Some(ity) = idx.type_name(item).map(type_upper) else {
            continue;
        };
        if ity.contains("MEASURE_WITH_UNIT") || ity.contains("REPR_ITEM_AND") {
            if let Some(v) = read_measure_value_scaled(idx, item) {
                let name = idx
                    .records
                    .get(&item)
                    .and_then(|r| r.args.first())
                    .map(|s| crate::step::dim_tol::parse_util::req_str(Some(s.as_str())))
                    .unwrap_or_default();
                if name.to_ascii_lowercase().contains("upper") {
                    if input.values.len() < 2 {
                        input.values.push(v);
                    } else {
                        input.values[1] = v;
                    }
                } else if input.values.is_empty() {
                    input.values.push(v);
                } else {
                    input.values.push(v);
                }
            }
        } else if ity.contains("QUALIFIED_REPRESENTATION_ITEM") {
            for &q in idx.shareds_of(item) {
                if let Some(rec) = idx.records.get(&q) {
                    if let Some(n) = rec.args.first() {
                        let name = crate::step::dim_tol::parse_util::req_str(Some(n.as_str()));
                        if !name.is_empty() {
                            input.qualifier_name = Some(name);
                        }
                    }
                }
            }
        } else if ity.contains("VALUE_FORMAT_TYPE_QUALIFIER") {
            // `cxx:4813-4822`: `NR2 L.R`.
            if let Some(rec) = idx.records.get(&item) {
                if let Some(fmt) = rec.args.first() {
                    let text = crate::step::dim_tol::parse_util::req_str(Some(fmt.as_str()));
                    input.decimal_places = parse_decimal_places(&text);
                }
            }
        } else if ity.contains("TYPE_QUALIFIER") {
            if let Some(rec) = idx.records.get(&item) {
                if let Some(n) = rec.args.first() {
                    let name = crate::step::dim_tol::parse_util::req_str(Some(n.as_str()));
                    if !name.is_empty() {
                        input.qualifier_name = Some(name);
                    }
                }
            }
        } else if ity.contains("DESCRIPTIVE_REPRESENTATION_ITEM") {
            if let Some(rec) = idx.records.get(&item) {
                let desc = crate::step::dim_tol::parse_util::req_str(
                    rec.args.get(1).map(String::as_str),
                );
                let name = crate::step::dim_tol::parse_util::req_str(
                    rec.args.first().map(String::as_str),
                );
                input.descriptions.push((desc, name));
            }
        } else if ity.contains("AXIS2_PLACEMENT_3D") {
            // `anAP = down_cast<StepGeom_Axis2Placement3d>(aDRI)`
            // (`cxx:4667-4668`); consumed by the `orientation` arm.
            input.axis2_placement = Some(item);
        }
    }
}

/// `'NR2 L.R'` -> `(L, R)` (`cxx:4813-4822`).
fn parse_decimal_places(format: &str) -> (i32, i32) {
    // `aFormat.Location(1, ' ', 1, len)` then `SubString(i+1,i+1)` and
    // `SubString(i+3,i+3)`, i.e. the two single digits around the dot.
    let Some(space) = format.find(' ') else {
        return (0, 0);
    };
    let rest = &format[space + 1..];
    let left = rest.chars().next().and_then(|c| c.to_digit(10));
    let right = rest.chars().nth(2).and_then(|c| c.to_digit(10));
    (
        left.map(|v| v as i32).unwrap_or(0),
        right.map(|v| v as i32).unwrap_or(0),
    )
}

/// `LIMITS_AND_FITS(form_variance, zone, grade, name)` ->
/// `GetDimClassOfTolerance` (`cxx:4824-4832`).
fn read_limits_and_fits(idx: &GdtEntityIndex, id: usize) -> Option<(bool, i32, i32)> {
    let rec = idx.records.get(&id)?;
    // `ToleranceMethodDefinition` case 2 is the `LimitsAndFits` arm
    // (`cxx:4767-4770`); case 1 is a `ToleranceValue`.
    let ty = idx.type_name(id).map(type_upper).unwrap_or_default();
    if !ty.contains("LIMITS_AND_FITS") {
        return None;
    }
    let form = crate::step::dim_tol::parse_util::req_str(rec.args.first().map(String::as_str));
    let grade = crate::step::dim_tol::parse_util::req_str(rec.args.get(2).map(String::as_str));
    Some(crate::step_caf_control::gdt_property::get_dim_class_of_tolerance(
        &form, &grade,
    ))
}

fn read_measure_value_scaled(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let raw = read_measure_value(idx, item)?;
    Some(scale_measure_value(&idx.records, item, raw, 1.0))
}

fn read_measure_value(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let rec = idx.records.get(&item)?;
    for a in &rec.args {
        let t = a.trim();
        if let Ok(v) = t.parse::<f64>() {
            return Some(v);
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            if let Ok(v) = a.trim().parse::<f64>() {
                return Some(v);
            }
        }
    }
    for &r in idx.shareds_of(item) {
        if let Some(v) = read_measure_value(idx, r) {
            return Some(v);
        }
    }
    None
}

impl CafReader {
    /// Resolve `Dimensional*WithPath::Path()` to a document label
    /// (`cxx:4923-4963`): `Sharings(aPSA)` -> `GEOMETRIC_ITEM_SPECIFIC_USAGE` ->
    /// `IdentifiedItem(1)` -> `Sharings(aGRI)` -> `REPRESENTATION_ITEM` ->
    /// `getShapeLabel`.
    fn resolve_dimension_path(
        &mut self,
        doc: &mut XcafDocument,
        psa: usize,
    ) -> Option<usize> {
        let idx = self.gdt_index.as_ref()?;
        // `anIterDSWP` -> first `GeometricItemSpecificUsage` sharing the path.
        let gisu_id = idx
            .sharings_of(psa)
            .iter()
            .copied()
            .find(|id| idx.gisus.contains_key(id))?;
        // `aPGISU->IdentifiedItemValue(1)`.
        let gri = idx.gisus.get(&gisu_id)?.identified_item.first().copied()?;
        // `anIterGRI` -> `StepRepr_RepresentationItem` sharing the identified
        // item.
        let pri = idx
            .sharings_of(gri)
            .iter()
            .copied()
            .find(|id| {
                idx.is_kind_of(*id, |t| {
                    let u = type_upper(t);
                    u.contains("REPRESENTATION_ITEM")
                })
            })?;
        let mut s_tool = crate::xcaf_doc::ShapeTool::set(doc, doc.root);
        let tp = self.transient_process();
        let entity_labels = self.entity_labels.clone();
        let idx = self.gdt_index.as_ref()?;
        super::shareds::get_shape_label(
            idx,
            pri,
            tp.as_deref(),
            &mut s_tool,
            doc,
            &entity_labels,
        )
    }

    /// Apply resolved dimension values onto an existing dimension label
    /// (`cxx:4775-4998` SetObject arm).
    pub fn set_dim_object_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        dim_l: usize,
        input: &DimObjectInput,
    ) -> bool {
        if input.values.is_empty() || input.values[0] < 0.0 {
            return false;
        }

        let mut data = DimensionData::default();
        data.values = normalize_dim_values(&input.values, input.is_plus_minus);

        if let Some(ref name) = input.type_name {
            if let Some(ty) = get_dim_type(name) {
                data.dim_type = ty as i32;
                data.name = Some(name.clone());
            }
        }
        // `cxx:4855-4922`: arms `GetDimType` cannot name.
        if let Some(code) = input.type_override {
            data.dim_type = code;
        }
        data.angular_qualifier = input.angular_qualifier;
        data.decimal_places = input.decimal_places;
        if let Some(class) = input.tolerance_class {
            data.tolerance_class = Some(class);
        }
        if let Some((x, y, z)) = input.direction {
            data.direction = occt_core::gp::GpDir::new(x, y, z).ok();
        }
        // Connection points (`cxx:3014-3021`, `:3064-3082`).
        data.point = input.connection.point;
        data.point2 = input.connection.point2;
        data.connection_axis = input.connection.axis;
        data.connection_axis2 = input.connection.axis2;
        data.connection_name = input.connection.name.clone();
        data.connection_name2 = input.connection.name2.clone();

        if let Some(ref q) = input.qualifier_name {
            if let Some(qual) = get_dim_qualifier_type(q) {
                // `XCAFDimTolObjects_DimensionQualifier` OCCT enum order:
                // None=0, Min=1, Max=2, Avg=3.
                data.qualifier = match qual {
                    DimensionQualifier::None => dimension_qualifier_code::NONE,
                    DimensionQualifier::Min => dimension_qualifier_code::MIN,
                    DimensionQualifier::Max => dimension_qualifier_code::MAX,
                    DimensionQualifier::Avg => dimension_qualifier_code::AVG,
                };
                data.qualifiers.push(format!("{qual:?}"));
            }
        }
        let mods = get_dim_modifiers(&input.modifier_descriptions);
        for m in mods {
            data.modifiers.push(m as i32);
            data.qualifiers.push(format!("{m:?}"));
        }
        for (desc, name) in &input.descriptions {
            data.description = Some(desc.clone());
            if data.name.is_none() {
                data.name = Some(name.clone());
            }
            data.descriptions.push((name.clone(), desc.clone()));
        }

        // `Path` for `Location_WithPath` / `Size_WithPath` (`cxx:4923-4963`).
        // OCCT returns from `setDimObjectToXCAF` when the path chain cannot be
        // resolved, so the dimension attribute is never written.
        if let Some(psa) = input.path_shape_aspect {
            let Some(path_l) = self.resolve_dimension_path(doc, psa) else {
                return false;
            };
            data.path = Some(path_l);
        }

        // Annotation plane / presentation (`cxx:4840-4992` via readAnnotation).
        if let Some(idx) = self.gdt_index.as_ref() {
            let ann = read_annotation(idx, input.ent_id, 1.0);
            if ann.has_plane {
                data.plane = ann.plane;
                data.text_attach = ann.text_attach;
                data.presentation_name = ann.present_name;
            }
        }

        if let Some(l) = doc.get_mut(dim_l) {
            l.dgt = Some(DgtAttr::Dimension(data));
        }
        true
    }
}

fn normalize_dim_values(values: &[f64], is_plus_minus: bool) -> Vec<f64> {
    match values.len() {
        0 => Vec::new(),
        1 => vec![values[0]],
        2 => {
            if values[1] < 0.0 {
                vec![values[0]]
            } else {
                vec![values[0], values[1]]
            }
        }
        _ => {
            let a = values[0];
            let mut b = values[1];
            let mut c = values[2];
            if !is_plus_minus {
                b = a - b;
                c -= a;
            }
            vec![a, b, c]
        }
    }
}
