//! `writeDIM` (`cxx:5010-5252`): characteristic selection, `WriteDimValues`
//! (`cxx:3601-3858`) and `WriteDerivedGeometry` (`cxx:3861-3945`).

use super::super::transfer::step_quote;
use super::*;

/// `writeDIM` (`cxx:5010-5252`) for one dimension label.
///
/// Ported: the `CommonLabel` / `DimensionPresentation` shape-aspect links, all
/// four characteristic arms (location / angular location / size / angular
/// size), the two `*_WITH_PATH` arms, `WriteDimValues`,
/// `WriteDerivedGeometry` and `writeToleranceZone`.
///
/// UNPORTED arm, kept out of this function on purpose:
/// `DimensionType_CommonLabel` / `DimensionPresentation` text-only presentation
/// (`cxx:5024-5041`, `:5131-5143`): they only call `writePresentation`, whose
/// first gate is the tessellated presentation shape that the port never
/// materializes.
#[allow(clippy::too_many_arguments)]
pub(super) fn write_dimension(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    dim_l: usize,
    data: &crate::xcaf_doc::attrs::dim_tol::DimensionData,
    unit: usize,
    angle_cache: &mut HashMap<Option<usize>, usize>,
    connection_points: &mut Vec<usize>,
    dummy_repr: &mut Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) {
    use crate::step_caf_control::gdt_property::{
        dimension_type_from_code, get_dim_type_name, is_dimensional_location,
        is_dimensional_size, DimensionType,
    };

    let ty_code = data.dim_type;
    let ty = dimension_type_from_code(ty_code);
    if matches!(
        ty,
        DimensionType::CommonLabel | DimensionType::DimensionPresentation
    ) {
        return;
    }

    let mut first_labels: Vec<usize> = Vec::new();
    let mut second_labels: Vec<usize> = Vec::new();
    collect_ref_shapes(doc, dim_l, &mut first_labels, &mut second_labels);
    if first_labels.is_empty() {
        return;
    }

    // Shape aspects for the referenced shapes (`cxx:5047-5128`).
    let mut rc: Option<usize> = None;
    let mut sas: Vec<usize> = Vec::new();
    for &shape_l in &first_labels {
        if let Some((pds, ctx, repr)) = label_shape_aspect_target(doc, records, shape_l) {
            if rc.is_none() {
                rc = ctx;
            }
            if let Some(sa) = write_shape_aspect(doc, records, dim_l, pds, repr, next_id, output) {
                sas.push(sa);
                *dummy_repr = Some(repr);
            }
        }
    }
    let mut first_sa = match compose_shape_aspects(
        &sas,
        records,
        shape_l_pds(doc, records, &first_labels),
        next_id,
        output,
    ) {
        Some(sa) => sa,
        None => return,
    };
    let mut second_sas: Vec<usize> = Vec::new();
    for &shape_l in &second_labels {
        if let Some((pds, ctx, repr)) = label_shape_aspect_target(doc, records, shape_l) {
            if rc.is_none() {
                rc = ctx;
            }
            if let Some(sa) = write_shape_aspect(doc, records, dim_l, pds, repr, next_id, output) {
                second_sas.push(sa);
                *dummy_repr = Some(repr);
            }
        }
    }
    let mut second_sa = compose_shape_aspects(
        &second_sas,
        records,
        shape_l_pds(doc, records, &second_labels),
        next_id,
        output,
    );

    // `WriteDerivedGeometry` (`cxx:5147-5154`).
    if data.point.is_some() || data.point2.is_some() {
        let of_shape = shape_l_pds(doc, records, &first_labels).unwrap_or(0);
        if let Some(repr) = *dummy_repr {
            if of_shape != 0 {
                write_derived_geometry(
                    data,
                    of_shape,
                    repr,
                    &mut first_sa,
                    &mut second_sa,
                    connection_points,
                    next_id,
                    output,
                );
            }
        }
    }

    // Dimension characteristic (`cxx:5155-5246`).
    let characteristic = *next_id;
    *next_id += 1;
    let type_name = get_dim_type_name(ty);
    if is_dimensional_location(ty) {
        // `DIMENSIONAL_LOCATION(name, $, sa1, sa2)`
        // (`RWStepShape_RWDimensionalLocation.cxx`, `cxx:5161-5168`).
        let sa2 = second_sa
            .map(|s| format!("#{s}"))
            .unwrap_or_else(|| "$".into());
        output.push_str(&format!(
            "#{characteristic}=DIMENSIONAL_LOCATION({},$,#{first_sa},{sa2});\n",
            step_quote(type_name)
        ));
    } else if ty == DimensionType::LocationAngular {
        // `ANGULAR_LOCATION('', $, sa1, sa2, relator)`
        // (`RWStepShape_RWAngularLocation.cxx`, `cxx:5170-5190`).
        let sa2 = second_sa
            .map(|s| format!("#{s}"))
            .unwrap_or_else(|| "$".into());
        output.push_str(&format!(
            "#{characteristic}=ANGULAR_LOCATION('',$,#{first_sa},{sa2},{});\n",
            angle_relator(data.angular_qualifier)
        ));
    } else if is_dimensional_size(ty) {
        // `DIMENSIONAL_SIZE(sa1, name)` (`cxx:5203-5208`).
        output.push_str(&format!(
            "#{characteristic}=DIMENSIONAL_SIZE(#{first_sa},{});\n",
            step_quote(type_name)
        ));
    } else if ty == DimensionType::LocationWithPath {
        // `DIMENSIONAL_LOCATION_WITH_PATH('', $, sa1, sa2, path)`
        // (`cxx:5192-5201`, `RWStepShape_RWDimensionalLocationWithPath.cxx`).
        let Some(path_sa) = write_dimension_path(doc, records, data, dim_l, rc, next_id, output)
        else {
            return;
        };
        let sa2 = second_sa
            .map(|s| format!("#{s}"))
            .unwrap_or_else(|| "$".into());
        output.push_str(&format!(
            "#{characteristic}=DIMENSIONAL_LOCATION_WITH_PATH('',$,#{first_sa},{sa2},#{path_sa});\n"
        ));
    } else if ty == DimensionType::SizeWithPath {
        // `DIMENSIONAL_SIZE_WITH_PATH(sa1, name, path)` (`cxx:5231-5240`,
        // `RWStepShape_RWDimensionalSizeWithPath.cxx`).
        let Some(path_sa) = write_dimension_path(doc, records, data, dim_l, rc, next_id, output)
        else {
            return;
        };
        output.push_str(&format!(
            "#{characteristic}=DIMENSIONAL_SIZE_WITH_PATH(#{first_sa},{},#{path_sa});\n",
            step_quote(type_name)
        ));
    } else if ty == DimensionType::SizeAngular {
        // `ANGULAR_SIZE(sa1, '', relator)` (`cxx:5210-5229`).
        output.push_str(&format!(
            "#{characteristic}=ANGULAR_SIZE(#{first_sa},'',{});\n",
            angle_relator(data.angular_qualifier)
        ));
    } else {
        return;
    }

    let is_angle = matches!(
        ty,
        DimensionType::LocationAngular | DimensionType::SizeAngular
    );
    let measure_unit = if is_angle {
        ensure_plane_angle_unit(records, rc, angle_cache, output, next_id)
    } else {
        unit
    };

    // `WriteDimValues` (`cxx:3601-3858`).
    write_dim_values(data, characteristic, measure_unit, rc, next_id, output);
}

/// `writeShapeAspect(theWS, aDimensionL, anObject->GetPath(), ...)`
/// (`cxx:5197-5198`, `:5236-5237`): the `Path` shape aspect of a
/// `*_WITH_PATH` dimension.
fn write_dimension_path(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    data: &crate::xcaf_doc::attrs::dim_tol::DimensionData,
    dim_l: usize,
    rc: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) -> Option<usize> {
    let path_l = data.path?;
    let (pds, _ctx, srep) = label_shape_aspect_target(doc, records, path_l)?;
    let _ = rc;
    write_shape_aspect(doc, records, dim_l, pds, srep, next_id, output)
}

/// `XCAFDoc_DimTolTool::GetRefShapeLabel(dgt, first, second)` (`cxx:480-534`).
///
/// `DimensionRefFirstGUID` / `DimensionRefSecondGUID` fathers go to the two
/// slots; when the label was linked via `DimTolRefGUID` (`SetDimTol`), OCCT
/// appends that father to the first slot (`cxx:486-534`).
fn collect_ref_shapes(
    doc: &XcafDocument,
    dgt_l: usize,
    first: &mut Vec<usize>,
    second: &mut Vec<usize>,
) {
    let Some(l) = doc.get(dgt_l) else { return };
    first.extend(l.dim_tol_first_refs.iter().copied());
    second.extend(l.dim_tol_second_refs.iter().copied());
    if first.is_empty() && second.is_empty() {
        first.extend(l.dim_tol_users.iter().copied());
    }
}

/// `WriteDerivedGeometry` (`cxx:3861-3945`): turn connection points into
/// `DERIVED_SHAPE_ASPECT` + `GEOMETRIC_ITEM_SPECIFIC_USAGE` +
/// `SHAPE_ASPECT_DERIVING_RELATIONSHIP`, and collect the
/// `CARTESIAN_POINT`s for the shared `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`.
fn write_derived_geometry(
    data: &crate::xcaf_doc::attrs::dim_tol::DimensionData,
    of_shape: usize,
    repr: usize,
    first_sa: &mut usize,
    second_sa: &mut Option<usize>,
    points: &mut Vec<usize>,
    next_id: &mut usize,
    output: &mut String,
) {
    if let Some(p) = data.point {
        let pnt = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{pnt}=CARTESIAN_POINT('',({},{},{}));\n",
            step_num(p.x()),
            step_num(p.y()),
            step_num(p.z())
        ));
        points.push(pnt);
        let dsa = *next_id;
        *next_id += 1;
        let gisu = *next_id;
        *next_id += 1;
        let sadr = *next_id;
        *next_id += 1;
        // `aDSA->Init('','', theFirstSA->OfShape(), .F.)` (`cxx:3881-3885`).
        output.push_str(&format!(
            "#{dsa}=DERIVED_SHAPE_ASPECT('','',#{of_shape},.F.);\n"
        ));
        output.push_str(&format!(
            "#{gisu}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{dsa},#{repr},(#{pnt}));\n"
        ));
        output.push_str(&format!(
            "#{sadr}=SHAPE_ASPECT_DERIVING_RELATIONSHIP('','',#{dsa},#{first_sa});\n"
        ));
        *first_sa = dsa;
    }
    // Second point (locations only) (`cxx:3911-3944`).
    if let Some(p) = data.point2 {
        let pnt = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{pnt}=CARTESIAN_POINT('',({},{},{}));\n",
            step_num(p.x()),
            step_num(p.y()),
            step_num(p.z())
        ));
        points.push(pnt);
        let dsa = *next_id;
        *next_id += 1;
        let gisu = *next_id;
        *next_id += 1;
        let sadr = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{dsa}=DERIVED_SHAPE_ASPECT('','',#{of_shape},.F.);\n"
        ));
        output.push_str(&format!(
            "#{gisu}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{dsa},#{repr},(#{pnt}));\n"
        ));
        let related = second_sa
            .map(|s| format!("#{s}"))
            .unwrap_or_else(|| "$".into());
        output.push_str(&format!(
            "#{sadr}=SHAPE_ASPECT_DERIVING_RELATIONSHIP('','',#{dsa},{related});\n"
        ));
    }
}

/// `WriteDimValues` (`STEPCAFControl_Writer.cxx:3601-3858`).
fn write_dim_values(
    data: &crate::xcaf_doc::attrs::dim_tol::DimensionData,
    dimension: usize,
    unit: usize,
    context_of_items: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) {
    use crate::step_caf_control::gdt_property::{dimension_type_from_code, DimensionType};

    let ty = dimension_type_from_code(data.dim_type);
    let is_angle = matches!(
        ty,
        DimensionType::LocationAngular | DimensionType::SizeAngular
    );
    // `cxx:3615-3625`.
    let measure_name = if is_angle {
        "POSITIVE_PLANE_ANGLE_MEASURE"
    } else {
        "POSITIVE_LENGTH_MEASURE"
    };
    // `isDimWithRange` / `isDimWithPlusMinusTolerance` are functions of the
    // `myVal` length (`XCAFDimTolObjects_DimensionObject.cxx`).
    let is_range = data.values.len() == 2;
    let is_plus_minus = data.values.len() == 3;
    // `GetValue()`: length 1 and 3 return `Value(1)`; length 2 returns the
    // midpoint of `Value(1)` and `Value(2)` (`XCAFDimTolObjects_DimensionObject
    // .cxx` `GetValue`). `GetLowerBound` / `GetUpperBound` return `Value(1)` /
    // `Value(2)`.
    let (nominal, lower_bound, upper_bound) = match data.values.len() {
        2 => (
            (data.values[0] + data.values[1]) / 2.0,
            data.values[0],
            data.values[1],
        ),
        n if n >= 1 => (data.values[0], 0.0, 0.0),
        _ => (0.0, 0.0, 0.0),
    };

    // Nominal value, optionally behind a `QUALIFIED_REPRESENTATION_ITEM`
    // (`cxx:3647-3713`).
    let (left_digits, right_digits) = data.decimal_places;
    let mut qualifier_items: Vec<usize> = Vec::new();
    // `HasQualifier() && !isAngle` -> `TypeQualifier` (`cxx:3667-3673`).
    if data.qualifier != 0 && !is_angle {
        let q = *next_id;
        *next_id += 1;
        let name = match data.qualifier {
            1 => "minimum",
            2 => "maximum",
            _ => "average",
        };
        output.push_str(&format!("#{q}=TYPE_QUALIFIER({});\n", step_quote(name)));
        qualifier_items.push(q);
    }
    // Number of decimal places -> `ValueFormatTypeQualifier('NR2 L.R')`
    // (`cxx:3676-3688`).
    if left_digits > 0 || right_digits > 0 {
        let q = *next_id;
        *next_id += 1;
        let f = format!("NR2 {left_digits}.{right_digits}");
        output.push_str(&format!(
            "#{q}=VALUE_FORMAT_TYPE_QUALIFIER({});\n",
            step_quote(&f)
        ));
        qualifier_items.push(q);
    }

    let nominal_item = create_dim_value(
        nominal,
        unit,
        "nominal value",
        measure_name,
        is_angle,
        if qualifier_items.is_empty() {
            None
        } else {
            Some(&qualifier_items)
        },
        next_id,
        output,
    );

    let mut items: Vec<usize> = vec![nominal_item];
    // Ranges (`cxx:3716-3734`): lower / upper limit straight from
    // `GetLowerBound()` / `GetUpperBound()`.
    if is_range {
        let lower = create_dim_value(
            lower_bound,
            unit,
            "lower limit",
            measure_name,
            is_angle,
            None,
            next_id,
            output,
        );
        let upper = create_dim_value(
            upper_bound,
            unit,
            "upper limit",
            measure_name,
            is_angle,
            None,
            next_id,
            output,
        );
        items.push(lower);
        items.push(upper);
    }

    // Modifiers (`cxx:3736-3757`): one `COMPOUND_REPRESENTATION_ITEM` holding a
    // `DESCRIPTIVE_REPRESENTATION_ITEM` per modifier.
    if !data.modifiers.is_empty() {
        let mut modif_ids: Vec<usize> = Vec::new();
        for &m in &data.modifiers {
            let name = dimension_modif_name(m);
            let id = *next_id;
            *next_id += 1;
            output.push_str(&format!(
                "#{id}=DESCRIPTIVE_REPRESENTATION_ITEM('',{});\n",
                step_quote(name)
            ));
            modif_ids.push(id);
        }
        let compound = *next_id;
        *next_id += 1;
        let list = modif_ids
            .iter()
            .map(|m| format!("#{m}"))
            .collect::<Vec<_>>()
            .join(",");
        output.push_str(&format!(
            "#{compound}=COMPOUND_REPRESENTATION_ITEM('',({list}));\n"
        ));
        items.push(compound);
    }

    // Orientation for `Location_Oriented` (`cxx:3759-3777`).
    if ty == DimensionType::LocationOriented {
        if let Some(dir) = data.direction {
            let loc = *next_id;
            *next_id += 1;
            let axis = *next_id;
            *next_id += 1;
            let orientation = *next_id;
            *next_id += 1;
            output.push_str(&format!("#{loc}=CARTESIAN_POINT('',(0.,0.,0.));\n"));
            output.push_str(&format!(
                "#{axis}=DIRECTION('',({},{},{}));\n",
                step_num(dir.x()),
                step_num(dir.y()),
                step_num(dir.z())
            ));
            // `anOrientation->Init('orientation', loc, true, axis, false,
            // nullptr)` (`cxx:3773-3775`) -> `RWStepGeom_RWAxis2Placement3d`
            // writes `name, location, axis, ref_direction`; the ref direction
            // is undefined here.
            output.push_str(&format!(
                "#{orientation}=AXIS2_PLACEMENT_3D('orientation',#{loc},#{axis},$);\n"
            ));
            items.push(orientation);
        }
    }

    // Descriptions (`cxx:3780-3790`).
    for (name, value) in &data.descriptions {
        let id = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{id}=DESCRIPTIVE_REPRESENTATION_ITEM({},{});\n",
            step_quote(name),
            step_quote(value)
        ));
        items.push(id);
    }

    // `SHAPE_DIMENSION_REPRESENTATION` + `DIMENSIONAL_CHARACTERISTIC_
    // REPRESENTATION` (`cxx:3794-3806`).
    let list = items
        .iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let repr = *next_id;
    *next_id += 1;
    let context = context_of_items
        .map(|c| format!("#{c}"))
        .unwrap_or_else(|| "$".into());
    output.push_str(&format!(
        "#{repr}=SHAPE_DIMENSION_REPRESENTATION('',({list}),{context});\n"
    ));
    let dcr = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{dcr}=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dimension},#{repr});\n"
    ));

    // Plus_Minus_Tolerance (`cxx:3808-3838`).
    if is_plus_minus {
        // `aDummyName.SubString(9, len)` drops the `POSITIVE_` prefix.
        let kind = measure_name.trim_start_matches("POSITIVE_");
        let lower_raw = data.values[1];
        let upper_raw = data.values[2];
        let upper_mwu = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{upper_mwu}=MEASURE_WITH_UNIT({}({}),#{unit});\n",
            kind,
            step_num(upper_raw)
        ));
        let lower_mwu = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{lower_mwu}=MEASURE_WITH_UNIT({}({}),#{unit});\n",
            kind,
            step_num(-lower_raw)
        ));
        let tol_value = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{tol_value}=TOLERANCE_VALUE(#{lower_mwu},#{upper_mwu});\n"
        ));
        let pmt = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{pmt}=PLUS_MINUS_TOLERANCE(#{tol_value},#{dimension});\n"
        ));
    }

    // Tolerance class (`cxx:3839-3856`): `LIMITS_AND_FITS` plus a second
    // `PLUS_MINUS_TOLERANCE` keyed on the same dimension.
    if let Some((is_hole, form, grade)) = data.tolerance_class {
        let (form_str, zone, grade_str) =
            crate::step_caf_control::gdt_property::get_limits_and_fits(is_hole, form, grade);
        let laf = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{laf}=LIMITS_AND_FITS({},{},{},'');\n",
            step_quote(&form_str),
            step_quote(zone),
            step_quote(&grade_str)
        ));
        let pmt = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{pmt}=PLUS_MINUS_TOLERANCE(#{laf},#{dimension});\n"
        ));
    }
}

/// `CreateDimValue` (`cxx:2998-3053`): a `REPR_ITEM_AND_*MEASURE_WITH_UNIT`
/// complex instance, with the qualifier list when supplied.
///
/// The instance is complex, so the measure value and unit are inline in the
/// `MEASURE_WITH_UNIT(v, u)` component rather than a separate entity
/// (`RWStepRepr_RWReprItemAnd*MeasureWithUnit.cxx` WriteStep order).
#[allow(clippy::too_many_arguments)]
pub(super) fn create_dim_value(
    value: f64,
    unit: usize,
    name: &str,
    measure_name: &str,
    is_angle: bool,
    qualifiers: Option<&[usize]>,
    next_id: &mut usize,
    output: &mut String,
) -> usize {
    let item = *next_id;
    *next_id += 1;
    let name_q = step_quote(name);
    let measure = format!("{measure_name}({})", step_num(value));
    match (is_angle, qualifiers) {
        // `RWStepRepr_RWReprItemAndPlaneAngleMeasureWithUnitAndQRI.cxx`.
        (true, Some(qs)) => {
            output.push_str(&format!(
                "#{item}=(MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT({measure},#{unit}) PLANE_ANGLE_MEASURE_WITH_UNIT() QUALIFIED_REPRESENTATION_ITEM({}) REPRESENTATION_ITEM({name_q}));\n",
                ref_list(qs)
            ));
        }
        // `RWStepRepr_RWReprItemAndLengthMeasureWithUnitAndQRI.cxx`.
        (false, Some(qs)) => {
            output.push_str(&format!(
                "#{item}=(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT({measure},#{unit}) QUALIFIED_REPRESENTATION_ITEM({}) REPRESENTATION_ITEM({name_q}));\n",
                ref_list(qs)
            ));
        }
        // `RWStepRepr_RWReprItemAndPlaneAngleMeasureWithUnit.cxx`.
        (true, None) => {
            output.push_str(&format!(
                "#{item}=(MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT({measure},#{unit}) PLANE_ANGLE_MEASURE_WITH_UNIT() REPRESENTATION_ITEM({name_q}));\n"
            ));
        }
        // `RWStepRepr_RWReprItemAndLengthMeasureWithUnit.cxx`.
        (false, None) => {
            output.push_str(&format!(
                "#{item}=(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT({measure},#{unit}) REPRESENTATION_ITEM({name_q}));\n"
            ));
        }
    }
    item
}
