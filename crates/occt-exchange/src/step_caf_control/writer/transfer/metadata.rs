//! `writeMetadata` (`STEPCAFControl_Writer.cxx:1777-1793`) entity emission.
//!
//! `writeMetadataForLabel` (`cxx:1796-1917`) walks the label's
//! `TDataStd_NamedData` string map and calls `writeMetadataRepresentationItem`
//! (`cxx:1920-1990`) for each key. Labels without metadata, and labels whose
//! shape has no `SHAPE_DEFINITION_REPRESENTATION`, are skipped
//! (`cxx:1810-1832`); children are visited recursively (`cxx:1902-1912`).

use std::collections::{HashMap, HashSet};

use super::literals::{insert_step_data, step_num, step_quote};
use super::props::label_shape_target;
use crate::step::parse_records;
use crate::xcaf_doc::XcafDocument;

pub(super) fn append_metadata_items(doc: &XcafDocument, labels: &[usize], step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    let mut emitted = HashSet::new();
    for &label in labels {
        emit_metadata_for_label(doc, &records, label, &mut next_id, &mut output, &mut emitted);
    }
    insert_step_data(step, &output)
}

fn emit_metadata_for_label(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    label: usize,
    next_id: &mut usize,
    output: &mut String,
    emitted: &mut HashSet<usize>,
) {
    if !emitted.insert(label) {
        return;
    }
    let Some(data) = doc.get(label) else { return };
    let named_data = data.named_data.clone();
    let children = data.children.clone();

    if !named_data.is_empty() {
        // `aSDR->Definition().PropertyDefinition()->Definition().ProductDefinition()`
        // (`cxx:1835-1847`) plus `aSDR->UsedRepresentation()->ContextOfItems()`
        // (`cxx:1977-1978`).
        if let Some((pd, context)) = label_shape_target(doc, records, label) {
            // Strings (`cxx:1845-1868`), then integers (`cxx:1870-1887`),
            // then reals (`cxx:1889-1903`), in that order.
            for (key, value) in &named_data.strings {
                let item = *next_id;
                *next_id += 1;
                let key_q = step_quote(key);
                output.push_str(&format!(
                    "#{item}=DESCRIPTIVE_REPRESENTATION_ITEM({key_q},{});\n",
                    step_quote(value)
                ));
                emit_metadata_chain(pd, context, key, item, next_id, output);
            }
            for (key, value) in &named_data.integers {
                let item = *next_id;
                *next_id += 1;
                let key_q = step_quote(key);
                output.push_str(&format!(
                    "#{item}=INTEGER_REPRESENTATION_ITEM({key_q},{value});\n"
                ));
                emit_metadata_chain(pd, context, key, item, next_id, output);
            }
            for (key, value) in &named_data.reals {
                let item = *next_id;
                *next_id += 1;
                let key_q = step_quote(key);
                output.push_str(&format!(
                    "#{item}=REAL_REPRESENTATION_ITEM({key_q},{});\n",
                    step_num(*value)
                ));
                emit_metadata_chain(pd, context, key, item, next_id, output);
            }
        }
    }

    for child in children {
        emit_metadata_for_label(doc, records, child, next_id, output, emitted);
    }
}

/// `writeMetadataRepresentationItem` (`STEPCAFControl_Writer.cxx:1920-1990`)
/// minus the item entity itself: `PROPERTY_DEFINITION` / `GENERAL_PROPERTY` /
/// `GENERAL_PROPERTY_ASSOCIATION` / `REPRESENTATION` /
/// `PROPERTY_DEFINITION_REPRESENTATION`.
fn emit_metadata_chain(
    pd: usize,
    context: Option<usize>,
    key: &str,
    item: usize,
    next_id: &mut usize,
    output: &mut String,
) {
    let propdef = *next_id;
    let general = *next_id + 1;
    let assoc = *next_id + 2;
    let repr = *next_id + 3;
    let pdr = *next_id + 4;
    *next_id += 5;
    let ctx = context
        .map(|c| format!("#{c}"))
        .unwrap_or_else(|| "$".into());
    let key_q = step_quote(key);
    // `StepRepr_PropertyDefinition` write: (name, description, definition)
    // with `user defined attribute` as the description (`cxx:1929-1933`).
    output.push_str(&format!(
        "#{propdef}=PROPERTY_DEFINITION({key_q},'user defined attribute',#{pd});\n"
    ));
    output.push_str(&format!("#{general}=GENERAL_PROPERTY('',{key_q},'');\n"));
    output.push_str(&format!(
        "#{assoc}=GENERAL_PROPERTY_ASSOCIATION('','',#{general},#{propdef});\n"
    ));
    output.push_str(&format!("#{repr}=REPRESENTATION({key_q},(#{item}),{ctx});\n"));
    output.push_str(&format!(
        "#{pdr}=PROPERTY_DEFINITION_REPRESENTATION(#{propdef},#{repr});\n"
    ));
}
