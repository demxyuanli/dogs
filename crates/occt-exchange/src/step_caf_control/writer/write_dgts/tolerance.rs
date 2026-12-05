//! `writeGeomTolerance` (`cxx:4281-4504`), `writeToleranceZone`
//! (`cxx:4221-4275`) and `WriteDatumSystem` (`cxx:3952-4178`).

use super::super::transfer::step_quote;
use super::*;

/// `writeGeomTolerance` (`cxx:4281-4504`) + `writeToleranceZone`
/// (`cxx:4221-4275`) + `WriteDatumSystem` (`cxx:3952-4150`).
#[allow(clippy::too_many_arguments)]
pub(super) fn write_geom_tolerance(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    tol_l: usize,
    data: &crate::xcaf_doc::attrs::dim_tol::GeomToleranceData,
    context: Option<usize>,
    repr: usize,
    unit: usize,
    datum_map: &HashMap<String, usize>,
    next_id: &mut usize,
    output: &mut String,
) {
    let _ = repr;
    let mut angle_cache: HashMap<Option<usize>, usize> = HashMap::new();
    let tool = DimTolTool { base: 0 };
    let shape_labels = tool.get_ref_shape_labels(doc, tol_l);
    let first = match shape_labels.first() {
        Some(&l) => l,
        None => return,
    };
    let Some((pds, ..)) = label_shape_aspect_target(doc, records, first) else {
        return;
    };

    // Measure value (`cxx:4302-4309`).
    let value = data.values.first().copied().unwrap_or(0.0);
    let lmwu = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{lmwu}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{unit});\n",
        step_num(value)
    ));

    // Toleranced shape aspect (`cxx:4311-4347`).
    let mut sas: Vec<usize> = Vec::new();
    for &shape_l in &shape_labels {
        let Some((spds, _rc, srep)) = label_shape_aspect_target(doc, records, shape_l) else {
            continue;
        };
        if let Some(sa) = write_shape_aspect(doc, records, tol_l, spds, srep, next_id, output) {
            sas.push(sa);
        }
    }
    if sas.is_empty() {
        return;
    }
    let main_sa = if sas.len() == 1 {
        sas[0]
    } else {
        // `CompositeShapeAspect` + relationships (`cxx:4321-4346`).
        let csa = *next_id;
        *next_id += 1;
        output.push_str(&format!("#{csa}=COMPOSITE_SHAPE_ASPECT('','',#{pds},.T.);\n"));
        for &sub in &sas {
            let sar = *next_id;
            *next_id += 1;
            output.push_str(&format!(
                "#{sar}=SHAPE_ASPECT_RELATIONSHIP('',.F.,$,#{csa},#{sub});\n"
            ));
        }
        csa
    };

    // Modifiers (`cxx:4350-4407`): ALL_AROUND / ALL_OVER are not modifiers.
    let modifiers: Vec<i32> = data
        .modifiers
        .iter()
        .copied()
        .filter(|&m| m != 0)
        .collect();
    let is_with_modif = !modifiers.is_empty();
    let modifier_list = modifiers
        .iter()
        .map(|&m| modifier_name(m))
        .collect::<Vec<_>>()
        .join(",");

    // Datum references (`WriteDatumSystem`, `cxx:5291-5300`).
    let datum_refs = write_datum_system(doc, tol_l, pds, datum_map, next_id, output);
    let is_with_dat_ref = !datum_refs.is_empty();

    // `Geometric_Tolerance` subtype (`cxx:4425-4491`).
    //
    // Complex instances follow the OCCT RW writers exactly:
    // `RWGeoTolAndGeoTolWthDatRef.cxx:158-200` starts with the tolerance-type
    // partial (`ANGULARITY_TOLERANCE()` ...), then `GEOMETRIC_TOLERANCE(...)`,
    // then `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((...))`;
    // `RWGeoTolAndGeoTolWthMod.cxx:250-260` uses the same shape with
    // `GEOMETRIC_TOLERANCE_WITH_MODIFIERS((...))` last.
    let base = geom_tolerance_type_name(data.tol_type);
    let base_name = base.unwrap_or("GEOMETRIC_TOLERANCE");
    let entity = *next_id;
    *next_id += 1;
    match (is_with_modif, is_with_dat_ref) {
        (false, false) if base.is_some() => {
            // Plain named subtype, inherited attributes inline
            // (`RWStepDimTol_RWFlatnessTolerance::WriteStep`).
            output.push_str(&format!("#{entity}={base_name}('','',{lmwu},#{main_sa});\n"));
        }
        (false, false) => {
            output.push_str(&format!(
                "#{entity}=GEOMETRIC_TOLERANCE('','',{lmwu},#{main_sa});\n"
            ));
        }
        (false, true) => {
            output.push_str(&format!(
                "#{entity}=({base_name}() GEOMETRIC_TOLERANCE('','',{lmwu},#{main_sa}) GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({datum_refs})));\n"
            ));
        }
        (true, false) => {
            output.push_str(&format!(
                "#{entity}=({base_name}() GEOMETRIC_TOLERANCE('','',{lmwu},#{main_sa}) GEOMETRIC_TOLERANCE_WITH_MODIFIERS(({modifier_list})));\n"
            ));
        }
        (true, true) => {
            output.push_str(&format!(
                "#{entity}=({base_name}() GEOMETRIC_TOLERANCE('','',{lmwu},#{main_sa}) GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({datum_refs})) GEOMETRIC_TOLERANCE_WITH_MODIFIERS(({modifier_list})));\n"
            ));
        }
    }

    // `writeToleranceZone` (`cxx:4221-4275`): tolerance-zone side chain.
    write_tolerance_zone(
        data,
        entity,
        pds,
        context,
        &mut angle_cache,
        records,
        next_id,
        output,
    );

    // `writePresentation` (`cxx:3151-3260`) is still UNPORTED: the
    // annotation-plane arm needs `DRAUGHTING_MODEL` + `ANNOTATION_PLANE` +
    // `DraughtingCallout`.
}

/// `writeToleranceZone` (`cxx:4221-4275`): `TOLERANCE_ZONE_FORM` +
/// `TOLERANCE_ZONE` + the runout chain.
///
/// Gate (`cxx:4233-4238`): `GetTypeOfValue() != None` **or**
/// `GetZoneModifier() == Runout`. OCCT only ever emits the runout definition
/// here (there is no `PROJECTED_ZONE_DEFINITION` arm), and
/// `RWStepDimTol_RWRunoutZoneDefinition::WriteStep` writes only
/// `zone, boundaries` -- the `orientation` field of the inherited
/// `StepDimTol_RunoutZoneDefinition` is not emitted by OCCT, so the port
/// reproduces that two-argument form verbatim instead of inventing a third.
#[allow(clippy::too_many_arguments)]
fn write_tolerance_zone(
    data: &crate::xcaf_doc::attrs::dim_tol::GeomToleranceData,
    entity: usize,
    of_shape: usize,
    context: Option<usize>,
    angle_cache: &mut HashMap<Option<usize>, usize>,
    records: &HashMap<usize, crate::step::Record>,
    next_id: &mut usize,
    output: &mut String,
) {
    use crate::step_caf_control::gdt_property::{
        get_tol_value_type_name, tol_value_type_from_code, zone_modif_code,
    };

    let has_type_of_value = data.type_of_value != 0;
    let is_runout = data.zone_modifier == zone_modif_code::RUNOUT;
    if !has_type_of_value && !is_runout {
        return;
    }

    // `TOLERANCE_ZONE_FORM(name)` (`cxx:4241-4245`).
    let form = *next_id;
    *next_id += 1;
    let type_name = get_tol_value_type_name(tol_value_type_from_code(data.type_of_value));
    output.push_str(&format!(
        "#{form}=TOLERANCE_ZONE_FORM({});\n",
        step_quote(type_name)
    ));

    // `TOLERANCE_ZONE('','',#of_shape,.F.,(#entity),#form)` (`cxx:4246-4256`,
    // `RWStepDimTol_RWToleranceZone.cxx` field order).
    let zone = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{zone}=TOLERANCE_ZONE('','',#{of_shape},.F.,(#{entity}),#{form});\n"
    ));

    // Runout zone orientation (`cxx:4258-4274`).
    let angle_unit = ensure_plane_angle_unit(records, context, angle_cache, output, next_id);
    let value = data.value_of_zone_modifier.unwrap_or(0.0);
    let pamwu = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{pamwu}=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({}),#{angle_unit});\n",
        step_num(value)
    ));
    let orientation = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{orientation}=RUNOUT_ZONE_ORIENTATION(#{pamwu});\n"
    ));
    let definition = *next_id;
    *next_id += 1;
    // Mirrors `RWStepDimTol_RWRunoutZoneDefinition.cxx::WriteStep`: the
    // orientation is not part of the written argument list, so only `zone` and
    // the empty boundary list are emitted.
    output.push_str(&format!(
        "#{definition}=RUNOUT_ZONE_DEFINITION(#{zone},());\n"
    ));
}

/// `WriteDatumSystem` (`cxx:3952-4178`): one `DATUM_REFERENCE_COMPARTMENT` per
/// datum position, `COMMON_DATUM` when several datums share a position, all
/// wrapped in a single `DATUM_SYSTEM` (`cxx:4167-4178`).
fn write_datum_system(
    doc: &XcafDocument,
    tol_l: usize,
    of_shape: usize,
    datum_map: &HashMap<String, usize>,
    next_id: &mut usize,
    output: &mut String,
) -> String {
    let labels = datum_labels_of_toler(doc, tol_l);
    let mut by_position: HashMap<i32, Vec<String>> = HashMap::new();
    for lab in labels {
        let Some(DatumAttr { data }) = datum_attr(doc, lab) else {
            continue;
        };
        if data.position == 0 {
            continue;
        }
        by_position
            .entry(data.position)
            .or_default()
            .push(data.name.clone().unwrap_or_default());
    }
    if by_position.is_empty() {
        return String::new();
    }
    let mut positions: Vec<i32> = by_position.keys().copied().collect();
    positions.sort_unstable();
    let mut compartments: Vec<usize> = Vec::new();
    for pos in positions {
        let names = by_position.remove(&pos).unwrap_or_default();
        let datum_ids: Vec<usize> = names
            .iter()
            .filter_map(|n| datum_map.get(n).copied())
            .collect();
        if datum_ids.is_empty() {
            continue;
        }
        // Single datum -> `Datum_Reference_Compartment(datum)`
        // (`cxx:4033-4110`); several -> `Common_Datum`
        // (`cxx:4110-4130`).
        let datum_or_common = if datum_ids.len() == 1 {
            format!("#{}", datum_ids[0])
        } else {
            let common = *next_id;
            *next_id += 1;
            let list = datum_ids
                .iter()
                .map(|d| format!("#{d}"))
                .collect::<Vec<_>>()
                .join(",");
            output.push_str(&format!("#{common}=COMMON_DATUM('','',({list}));\n"));
            format!("#{common}")
        };
        let compartment = *next_id;
        *next_id += 1;
        // `DATUM_REFERENCE_COMPARTMENT(name, description, of_shape,
        // product_definitional, base, modifiers)`
        // (`RWStepDimTol_RWDatumReferenceCompartment.cxx` WriteStep order).
        output.push_str(&format!(
            "#{compartment}=DATUM_REFERENCE_COMPARTMENT('','',#{of_shape},.F.,{datum_or_common},$);\n"
        ));
        compartments.push(compartment);
    }
    if compartments.is_empty() {
        return String::new();
    }
    let ds = *next_id;
    *next_id += 1;
    let list = compartments
        .iter()
        .map(|c| format!("#{c}"))
        .collect::<Vec<_>>()
        .join(",");
    // `StepDimTol_DatumSystem` carries (name, description, of_shape,
    // product_definitional, constituents) (`cxx:4167-4178`).
    output.push_str(&format!(
        "#{ds}=DATUM_SYSTEM('','',#{of_shape},.F.,({list}));\n"
    ));
    format!("#{ds}")
}
