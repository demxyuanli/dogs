//! `STEPCAFControl_Writer::writeDGTsAP242` (`STEPCAFControl_Writer.cxx:4912-5325`)
//! text emission for the AP242 PMI path.
//!
//! Ported arms: datums (`writeDatumAP242` `cxx:3265-3595`, including the
//! `PLACED_DATUM_TARGET_FEATURE` arm `cxx:3419-3558`), geometric tolerances
//! (`writeGeomTolerance` `cxx:4281-4504` plus `WriteDatumSystem`
//! `cxx:3952-4150` and `writeToleranceZone` `cxx:4221-4275`), dimensions
//! (`writeDIM` `cxx:5010-5252` plus `WriteDimValues` `cxx:3601-3858`,
//! including `Location_WithPath` / `Size_WithPath`, the limits-and-fits
//! tolerance class, and `WriteDerivedGeometry` `cxx:3861-3945`), together with
//! the shared `writeShapeAspect` helper (`cxx:3058-3147`) and the
//! `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` that closes `writeDGTsAP242`
//! (`cxx:5256-5271`).
//!
//! UNPORTED arm, kept out of this module on purpose:
//! - Annotation plane / presentation (`writePresentation` `cxx:3151-3260`):
//!   needs `DRAUGHTING_MODEL` + `ANNOTATION_PLANE` + `DraughtingCallout`, and
//!   its first gate is `thePresentation.IsNull()`. The port never materializes
//!   `XCAFDimTolObjects_*Object::GetPresentation()` (the tessellated
//!   presentation topology), so every call would return at that gate.
//!
//! Layout: `gdt_common` holds the OCCT name/enum tables and unit lookups,
//! `shape_aspect` the `writeShapeAspect` / composite helpers, `datum`,
//! `tolerance` and `dimension` one `writeDGTsAP242` arm each.

use std::collections::HashMap;

use super::transfer::label_shape_aspect_target;
use crate::xcaf_doc::{DimTolTool, XcafDocument};

mod datum;
mod dimension;
mod gdt_common;
mod shape_aspect;
mod tolerance;

use datum::*;
use dimension::*;
use gdt_common::*;
use shape_aspect::*;
use tolerance::*;

/// Entities emitted for `writeDGTsAP242`; the caller inserts this block before
/// the final `ENDSEC;` (empty when the document carries no datum / tolerance /
/// dimension label).
pub(super) fn append_dgt_ap242(doc: &XcafDocument, step: &str) -> String {
    use crate::step::{data_section, parse_records};

    let data = data_section(step).unwrap_or(step);
    let Ok(records) = parse_records(data) else {
        return String::new();
    };
    let tool = DimTolTool { base: 0 };
    let datum_labels = tool.get_datum_labels(doc);
    let tol_labels = tool.get_geom_tolerance_labels(doc);
    if datum_labels.is_empty() && tol_labels.is_empty() {
        return String::new();
    }
    // Continue numbering after the highest id already in the text.
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    // `aDatumMap: name -> DATUM entity` (`cxx:4941`).
    let mut datum_map: HashMap<String, usize> = HashMap::new();
    // `aDatumMap.Find` result including an already-bound name whose write
    // produced nothing (`cxx:4976-4977`).
    let mut datum_first: HashMap<String, Option<usize>> = HashMap::new();
    // `aNameIdMap` de-dup of name + target id (`cxx:4958-4974`).
    let mut seen_names: Vec<String> = Vec::new();

    // `GetUnit(aRC)` for the datum-target `SHAPE_REPRESENTATION_WITH_PARAMETERS`
    // (`cxx:3463`).
    let unit = ensure_mm_unit(&records, &mut output, &mut next_id);

    for &datum_l in &datum_labels {
        let Some(DatumAttr { data }) = datum_attr(doc, datum_l) else {
            continue;
        };
        let name = data.name.clone().unwrap_or_default();
        let target_id = if data.datum_target_number == 0 {
            String::new()
        } else {
            data.datum_target_number.to_string()
        };
        let key = format!("{name}{target_id}");
        if seen_names.contains(&key) {
            continue;
        }
        seen_names.push(key);
        // `isFirstDT = !aDatumMap.Find(aDatumName, aWrittenDatum)`
        // (`cxx:4976-4977`).
        let is_first = !datum_first.contains_key(&name);
        let written = datum_first.get(&name).copied().flatten();
        // `myGDTCommonPDS` fallback for datums without a shape
        // (`cxx:3325-3341`).
        let pds_fallback = first_pds(&records);
        let context = primary_target(doc, &records, datum_l).and_then(|(_, c, _)| c);
        let datum_id = write_datum_ap242(
            doc,
            &records,
            datum_l,
            &data,
            pds_fallback,
            is_first,
            written,
            unit,
            context,
            &mut next_id,
            &mut output,
        );
        if is_first {
            datum_first.insert(name.clone(), datum_id);
        }
        if let Some(id) = datum_id {
            datum_map.insert(name, id);
        }
    }

    for &tol_l in &tol_labels {
        let Some((_, context, repr)) = primary_target(doc, &records, tol_l) else {
            continue;
        };
        let Some(GeomTolAttr { data }) = geom_tol_attr(doc, tol_l) else {
            continue;
        };
        write_geom_tolerance(
            doc,
            &records,
            tol_l,
            &data,
            context,
            repr,
            unit,
            &datum_map,
            &mut next_id,
            &mut output,
        );
    }

    // Dimensions (`cxx:4985-5252`). `GetDimensionLabels` is collected after the
    // datum pass, so the datum map is already populated.
    let dim_labels = {
        let tool = DimTolTool { base: 0 };
        tool.get_dimension_labels(doc)
    };
    let mut angle_cache: HashMap<Option<usize>, usize> = HashMap::new();
    // `aConnectionPnts` / `dummyRC` / `dummyGISU` (`cxx:5000-5006`).
    let mut connection_points: Vec<usize> = Vec::new();
    let mut dummy_repr: Option<usize> = None;
    for &dim_l in &dim_labels {
        let Some(DimensionAttr { data }) = dimension_attr(doc, dim_l) else {
            continue;
        };
        write_dimension(
            doc,
            &records,
            dim_l,
            &data,
            unit,
            &mut angle_cache,
            &mut connection_points,
            &mut dummy_repr,
            &mut next_id,
            &mut output,
        );
    }

    // `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` for the derived points
    // (`cxx:5256-5271`).
    if !connection_points.is_empty() {
        let list = connection_points
            .iter()
            .map(|p| format!("#{p}"))
            .collect::<Vec<_>>()
            .join(",");
        let repr = next_id;
        next_id += 1;
        let rc = representation_context_of(&records, dummy_repr)
            .map(|c| format!("#{c}"))
            .unwrap_or_else(|| "$".into());
        output.push_str(&format!(
            "#{repr}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',({list}),{rc});\n"
        ));
        // `aCGReprRel->Init('','', dummyGISU->UsedRepresentation(), aCGRepr)`.
        if let Some(used) = dummy_repr {
            let rel = next_id;
            output.push_str(&format!(
                "#{rel}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#{used},#{repr});\n"
            ));
        }
    }
    output
}

/// Reference shape labels of a DGT label; `XCAFDoc_DimTolTool::GetRefShapeLabel`
/// returns the first one (`cxx:4964`, `:5289`).
fn primary_target(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    dgt_l: usize,
) -> Option<(usize, Option<usize>, usize)> {
    let tool = DimTolTool { base: 0 };
    let first = tool.get_ref_shape_labels(doc, dgt_l).into_iter().next()?;
    label_shape_aspect_target(doc, records, first)
}
