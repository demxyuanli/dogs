//! `writeDatumAP242` (`cxx:3265-3595`): the simple-datum arm, the
//! `PLACED_DATUM_TARGET_FEATURE` arm and the datum-target parameters.

use super::super::transfer::step_quote;
use super::*;

/// `writeDatumAP242` (`cxx:3265-3595`): simple-datum arm
/// (`cxx:3369-3417`) and datum-target arm (`cxx:3419-3558`), then the
/// `DATUM` creation gated on `theIsFirstDTarget` (`cxx:3560-3574`) and the
/// `SHAPE_ASPECT_RELATIONSHIP` link (`cxx:3576-3581`).
///
/// `written` is the `DATUM` already bound to this name in `aDatumMap`
/// (`cxx:4977`), reused instead of a new `DATUM`.
#[allow(clippy::too_many_arguments)]
pub(super) fn write_datum_ap242(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    datum_l: usize,
    data: &crate::xcaf_doc::attrs::dim_tol::DatumData,
    pds_fallback: Option<usize>,
    is_first_target: bool,
    written: Option<usize>,
    unit: usize,
    context: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) -> Option<usize> {
    let tool = DimTolTool { base: 0 };
    let shape_labels = tool.get_ref_shape_labels(doc, datum_l);

    let mut sas: Vec<usize> = Vec::new();
    let mut pds: Option<usize> = None;
    for &shape_l in &shape_labels {
        let Some(shape_key) = label_shape_aspect_target(doc, records, shape_l) else {
            continue;
        };
        if pds.is_none() {
            pds = Some(shape_key.0);
        }
        // `writeShapeAspect(theWS, theDatumL, aShape, aRC, aGISU)` (`cxx:3313`).
        if let Some(sa) =
            write_shape_aspect(doc, records, datum_l, shape_key.0, shape_key.2, next_id, output)
        {
            sas.push(sa);
        }
    }
    let pds = pds.or(pds_fallback)?;

    // `isSimpleDatum = !IsDatumTarget()`; an `Area` target without a target
    // shape also degrades to a simple datum (`cxx:3352-3366`). The port does
    // not carry the datum-target topology, so `Area` always takes this path.
    let is_simple = !data.is_datum_target
        || data.datum_target_type == crate::step_caf_control::gdt_property::datum_target_code::AREA;
    let sa = if !is_simple {
        // Datum with datum targets (`cxx:3419-3558`).
        let pdtf = write_placed_datum_target(data, pds, next_id, output);
        if data.datum_target_length.is_some()
            || data.datum_target_width.is_some()
            || data.datum_target_axis.is_some()
        {
            // `HasDatumTargetParams()` (`cxx:3461-3526`).
            write_datum_target_parameters(data, pdtf, unit, context, next_id, output);
        }
        // `FeatureForDatumTargetRelationship` (`cxx:3528-3559`).
        let related = match sas.len() {
            0 => return finalize_datum(data, pds, pdtf, is_first_target, written, next_id, output),
            1 => sas[0],
            _ => {
                let csa = *next_id;
                *next_id += 1;
                output.push_str(&format!("#{csa}=COMPOSITE_SHAPE_ASPECT('','',#{pds},.T.);\n"));
                for &sub in &sas {
                    let sar = *next_id;
                    *next_id += 1;
                    output.push_str(&format!(
                        "#{sar}=SHAPE_ASPECT_RELATIONSHIP('',.F.,'',#{csa},#{sub});\n"
                    ));
                }
                csa
            }
        };
        let ffdtr = *next_id;
        *next_id += 1;
        output.push_str(&format!(
            "#{ffdtr}=FEATURE_FOR_DATUM_TARGET_RELATIONSHIP('',.F.,$,#{related},#{pdtf});\n"
        ));
        pdtf
    } else {
        // `aSASeq.Length() == 1` -> replace the Shape_Aspect with a
        // Datum_Feature (`cxx:3382-3396`). The GISU definition is repointed the
        // same way.
        match sas.len() {
            1 => {
                let id = sas[0];
                replace_with_datum_feature(id, pds, output);
                id
            }
            n if n > 1 => {
                // `CompShAspAndDatumFeatAndShAsp` (`cxx:3398-3416`).
                let df = *next_id;
                *next_id += 1;
                output.push_str(&format!(
                    "#{df}=(DATUM_FEATURE() COMPOUND_SHAPE_ASPECT('','',#{pds},.T.));\n"
                ));
                for &sub in &sas {
                    let sar = *next_id;
                    *next_id += 1;
                    output.push_str(&format!(
                        "#{sar}=SHAPE_ASPECT_RELATIONSHIP('',.F.,'',#{df},#{sub});\n"
                    ));
                }
                df
            }
            _ => {
                // No reference shape: bare Datum_Feature (`cxx:3371-3381`).
                let df = *next_id;
                *next_id += 1;
                output.push_str(&format!("#{df}=DATUM_FEATURE('','',#{pds},.T.);\n"));
                df
            }
        }
    };

    finalize_datum(data, pds, sa, is_first_target, written, next_id, output)
}

/// `DATUM` creation + `Shape_Aspect_Relationship(aSA, aDatum)`
/// (`cxx:3560-3581`). A non-first datum target reuses `written`.
fn finalize_datum(
    data: &crate::xcaf_doc::attrs::dim_tol::DatumData,
    pds: usize,
    sa: usize,
    is_first_target: bool,
    written: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) -> Option<usize> {
    let datum = if is_first_target {
        // `StepDimTol_Datum::Init(name, description, of_shape,
        // product_definitional, identification)` (`cxx:3564-3572`).
        let datum = *next_id;
        *next_id += 1;
        let ident = data
            .identification
            .clone()
            .or_else(|| data.name.clone())
            .unwrap_or_default();
        output.push_str(&format!(
            "#{datum}=DATUM('','',#{pds},.F.,{});\n",
            step_quote(&ident)
        ));
        datum
    } else {
        written?
    };
    // `Shape_Aspect_Relationship(aSA, aDatum)` (`cxx:3576-3581`).
    let sar = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{sar}=SHAPE_ASPECT_RELATIONSHIP('',.F.,$,#{sa},#{datum});\n"
    ));
    Some(datum)
}

/// `PLACED_DATUM_TARGET_FEATURE('', GetDatumTargetName(type), #pds, .T.,
/// target_id)` (`cxx:3447-3452`).
fn write_placed_datum_target(
    data: &crate::xcaf_doc::attrs::dim_tol::DatumData,
    pds: usize,
    next_id: &mut usize,
    output: &mut String,
) -> usize {
    use crate::step_caf_control::gdt_property::{
        datum_target_type_from_code, get_datum_target_name,
    };
    let ty = datum_target_type_from_code(data.datum_target_type);
    let id = *next_id;
    *next_id += 1;
    let target_id = if data.datum_target_number == 0 {
        String::new()
    } else {
        data.datum_target_number.to_string()
    };
    output.push_str(&format!(
        "#{id}=PLACED_DATUM_TARGET_FEATURE('',{},#{pds},.T.,{});\n",
        step_quote(get_datum_target_name(ty)),
        step_quote(&target_id)
    ));
    id
}

/// `HasDatumTargetParams()` arm (`cxx:3459-3526`): `PROPERTY_DEFINITION` +
/// `SHAPE_REPRESENTATION_WITH_PARAMETERS` + `SHAPE_DEFINITION_REPRESENTATION`.
///
/// Item order follows OCCT: the target value(s) first, the `orientation`
/// `AXIS2_PLACEMENT_3D` last; `Point` has no value item at all.
fn write_datum_target_parameters(
    data: &crate::xcaf_doc::attrs::dim_tol::DatumData,
    pdtf: usize,
    unit: usize,
    context: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) {
    use crate::step_caf_control::gdt_property::datum_target_type_from_code;

    let ty = datum_target_type_from_code(data.datum_target_type);
    let Some(axis) = data.datum_target_axis else {
        return;
    };

    // `aPD = PROPERTY_DEFINITION('', .F., $, (#pdtf))` (`cxx:3456-3459`).
    let pd = *next_id;
    *next_id += 1;
    output.push_str(&format!("#{pd}=PROPERTY_DEFINITION('',$,(#{pdtf}));\n"));

    let mut items: Vec<usize> = Vec::new();
    match ty {
        crate::step_caf_control::gdt_property::DatumTargetType::Point => {}
        crate::step_caf_control::gdt_property::DatumTargetType::Line => {
            // `target length` (`cxx:3481-3486`).
            items.push(create_dim_value(
                data.datum_target_length.unwrap_or(0.0),
                unit,
                "target length",
                "POSITIVE_LENGTH_MEASURE",
                false,
                None,
                next_id,
                output,
            ));
        }
        crate::step_caf_control::gdt_property::DatumTargetType::Rectangle => {
            // `target length` then the additional `target width`
            // (`cxx:3487-3497`).
            items.push(create_dim_value(
                data.datum_target_length.unwrap_or(0.0),
                unit,
                "target length",
                "POSITIVE_LENGTH_MEASURE",
                false,
                None,
                next_id,
                output,
            ));
            items.push(create_dim_value(
                data.datum_target_width.unwrap_or(0.0),
                unit,
                "target width",
                "POSITIVE_LENGTH_MEASURE",
                false,
                None,
                next_id,
                output,
            ));
        }
        crate::step_caf_control::gdt_property::DatumTargetType::Circle => {
            // `target diameter` (`cxx:3499-3503`).
            items.push(create_dim_value(
                data.datum_target_length.unwrap_or(0.0),
                unit,
                "target diameter",
                "POSITIVE_LENGTH_MEASURE",
                false,
                None,
                next_id,
                output,
            ));
        }
        crate::step_caf_control::gdt_property::DatumTargetType::Area => {}
    }

    // `anA2P3D` named "orientation" is the last item (`cxx:3467-3471`,
    // `:3514`).
    items.push(write_axis2_placement(&axis, "orientation", next_id, output));

    let list = items
        .iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let srwp = *next_id;
    *next_id += 1;
    // `StepShape_ShapeRepresentationWithParameters::Init(name, items, rc)`
    // (`cxx:3515`): `SHAPE_REPRESENTATION_WITH_PARAMETERS(name, (items),
    // context_of_items)`.
    let rc = context
        .map(|c| format!("#{c}"))
        .unwrap_or_else(|| "$".into());
    output.push_str(&format!(
        "#{srwp}=SHAPE_REPRESENTATION_WITH_PARAMETERS('',({list}),{rc});\n"
    ));
    // `SHAPE_DEFINITION_REPRESENTATION(#pd, #srwp)` (`cxx:3518-3523`).
    let sdr = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{sdr}=SHAPE_DEFINITION_REPRESENTATION(#{pd},#{srwp});\n"
    ));
}

/// `GeomToStep_MakeAxis2Placement3d` for a `gp_Ax2`: a named
/// `AXIS2_PLACEMENT_3D(name, location, axis, ref_direction)`.
pub(super) fn write_axis2_placement(
    ax: &occt_core::gp::GpAx2,
    name: &str,
    next_id: &mut usize,
    output: &mut String,
) -> usize {
    let loc = ax.location();
    let dir = ax.direction();
    let xdir = *ax.x_direction();
    let loc_id = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{loc_id}=CARTESIAN_POINT('',({},{},{}));\n",
        step_num(loc.x()),
        step_num(loc.y()),
        step_num(loc.z())
    ));
    let axis_id = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{axis_id}=DIRECTION('',({},{},{}));\n",
        step_num(dir.x()),
        step_num(dir.y()),
        step_num(dir.z())
    ));
    let ref_id = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{ref_id}=DIRECTION('',({},{},{}));\n",
        step_num(xdir.x()),
        step_num(xdir.y()),
        step_num(xdir.z())
    ));
    let id = *next_id;
    *next_id += 1;
    output.push_str(&format!(
        "#{id}=AXIS2_PLACEMENT_3D({},#{loc_id},#{axis_id},#{ref_id});\n",
        step_quote(name)
    ));
    id
}
