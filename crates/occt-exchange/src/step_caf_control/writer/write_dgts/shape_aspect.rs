//! `writeShapeAspect` (`cxx:3058-3147`) and the `CompositeShapeAspect`
//! collapse shared by the datum, tolerance and dimension arms.

use super::*;

/// `writeShapeAspect` (`cxx:3058-3147`): emits `SHAPE_ASPECT` +
/// `GEOMETRIC_ITEM_SPECIFIC_USAGE` and returns the shape aspect id.
pub(super) fn write_shape_aspect(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    dgt_l: usize,
    pds: usize,
    repr: usize,
    next_id: &mut usize,
    output: &mut String,
) -> Option<usize> {
    let name = shape_aspect_name(&doc.name(dgt_l).unwrap_or_default());
    let sa = *next_id;
    let gisu = *next_id + 1;
    *next_id += 2;
    let name_q = crate::step_caf_control::writer::transfer::step_quote(&name);
    output.push_str(&format!("#{sa}=SHAPE_ASPECT({name_q},'',#{pds},.T.);\n"));
    // Identified item: the representation item OCCT found for the shape
    // (`cxx:3121-3126`).
    let item = records
        .get(&repr)
        .and_then(|r| r.args.get(1))
        .and_then(|a| {
            crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str()))
                .into_iter()
                .next()
        });
    let items = item
        .map(|i| format!("(#{i})"))
        .unwrap_or_else(|| "()".into());
    output.push_str(&format!(
        "#{gisu}=GEOMETRIC_ITEM_SPECIFIC_USAGE({name_q},'',#{sa},#{repr},{items});\n"
    ));
    Some(sa)
}

/// Replaces an already emitted `SHAPE_ASPECT` line with
/// `DATUM_FEATURE('','',#pds,.T.)` (`cxx:3386-3391` `ReplaceEntity`).
pub(super) fn replace_with_datum_feature(id: usize, pds: usize, output: &mut String) {
    let head = format!("#{id}=SHAPE_ASPECT(");
    if let Some(start) = output.find(&head) {
        if let Some(end_rel) = output[start..].find(";\n") {
            let end = start + end_rel + 2;
            let replacement = format!("#{id}=DATUM_FEATURE('','',#{pds},.T.);\n");
            output.replace_range(start..end, &replacement);
            return;
        }
    }
    output.push_str(&format!("#{id}=DATUM_FEATURE('','',#{pds},.T.);\n"));
}

/// OCCT's `CompositeShapeAspect` collapse (`cxx:5058-5088`): a single shape
/// yields that shape aspect, several yield a composite with relationships.
pub(super) fn compose_shape_aspects(
    sas: &[usize],
    records: &HashMap<usize, crate::step::Record>,
    pds: Option<usize>,
    next_id: &mut usize,
    output: &mut String,
) -> Option<usize> {
    match sas.len() {
        0 => None,
        1 => Some(sas[0]),
        _ => {
            let pds = pds.or_else(|| first_pds(records))?;
            let csa = *next_id;
            *next_id += 1;
            output.push_str(&format!("#{csa}=COMPOSITE_SHAPE_ASPECT('','',#{pds},.T.);\n"));
            for &sub in sas {
                let sar = *next_id;
                *next_id += 1;
                output.push_str(&format!(
                    "#{sar}=SHAPE_ASPECT_RELATIONSHIP('',.F.,'',#{csa},#{sub});\n"
                ));
            }
            Some(csa)
        }
    }
}

pub(super) fn shape_l_pds(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    labels: &[usize],
) -> Option<usize> {
    labels
        .iter()
        .find_map(|&l| label_shape_aspect_target(doc, records, l).map(|t| t.0))
}
