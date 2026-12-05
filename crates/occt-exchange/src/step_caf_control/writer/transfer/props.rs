//! Classical XCAF material designations, `STEPConstruct_ValidationProps`
//! area / volume / centroid emission, and the label -> `PRODUCT_DEFINITION_SHAPE`
//! resolution both of them share with `writeShapeAspect`.

use std::collections::{HashMap, HashSet};

use super::literals::{insert_step_data, step_num, step_quote, step_ref, step_string};
use crate::step::parse_records;
use crate::xcaf_doc::{DocSection, MaterialTool, XcafDocument};

/// Attach classical XCAF material designations to the matching product
/// definitions in the flattened model writer output.
pub(super) fn append_material_properties(doc: &XcafDocument, labels: &[usize], step: &str) -> String {
    let Some(base) = doc.find_child_ro(doc.doc_label, DocSection::Materials as i32) else {
        return step.to_string();
    };
    let tool = MaterialTool { base };
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    for &label in labels {
        let Some(material_label) = tool.material_link_of(doc, label) else { continue };
        let Some(material) = tool.get_material(doc, material_label) else { continue };
        let Some(product_name) = doc.name(label) else { continue };
        let product = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.eq_ignore_ascii_case("PRODUCT")
                && rec.args.get(1).is_some_and(|n| step_string(n) == product_name))
                .then_some(id)
        });
        let Some(product) = product else { continue };
        let pdf = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
                && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)
        });
        let Some(pdf) = pdf else { continue };
        let pd = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
                && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)
        });
        let Some(pd) = pd else { continue };
        let context = records.values().find_map(|rec| {
            (rec.type_name.eq_ignore_ascii_case("SHAPE_REPRESENTATION")
                || rec.type_name.eq_ignore_ascii_case("ADVANCED_BREP_SHAPE_REPRESENTATION"))
                .then(|| rec.args.get(2).and_then(step_ref)).flatten()
        });
        let Some(context) = context else { continue };
        let mat_id = next_id;
        let density_id = (material.density > 0.0).then_some(next_id + 1);
        let rep_id = next_id + if density_id.is_some() { 2 } else { 1 };
        let prop_id = rep_id + 1;
        let pdr_id = prop_id + 1;
        next_id = pdr_id + 1;
        output.push_str(&format!("#{mat_id}=MATERIAL_DESIGNATION({},{});\n", step_quote(&material.name), step_quote(&material.description)));
        let items = if let Some(density_id) = density_id {
            output.push_str(&format!("#{density_id}=MEASURE_REPRESENTATION_ITEM('density',DENSITY_MEASURE({}));\n", step_num(material.density)));
            format!("#{mat_id},#{density_id}")
        } else { format!("#{mat_id}") };
        output.push_str(&format!("#{rep_id}=REPRESENTATION('',({items}),#{context});\n"));
        output.push_str(&format!("#{prop_id}=PROPERTY_DEFINITION('material','',#{pd});\n"));
        output.push_str(&format!("#{pdr_id}=PROPERTY_DEFINITION_REPRESENTATION(#{prop_id},#{rep_id});\n"));
    }
    if output.is_empty() { return step.to_string(); }
    if let Some(end) = step.rfind("ENDSEC;") {
        let mut result = String::with_capacity(step.len() + output.len());
        result.push_str(&step[..end]);
        result.push_str(&output);
        result.push_str(&step[end..]);
        result
    } else { step.to_string() }
}

/// `writeValProps` (`STEPCAFControl_Writer.cxx:2052-2072`) entity emission.
///
/// `WritePropsForLabel` (`cxx:1993-2048`) walks the area / volume / centroid
/// attributes of each transferred label and recurses into child labels of a
/// compound / assembly. `STEPConstruct_ValidationProps::AddArea` /
/// `AddVolume` / `AddCentroid` (`STEPConstruct_ValidationProps.cxx:434-514`)
/// each build the same five-entity link around `AddProp` (`cxx:373-414`).
///
/// AP203 subschema emission (`AddProp` `cxx:403-411`, guarded by
/// `WriteSchema == 3`) is not reachable here: the port writes
/// `AUTOMotive_DESIGN` (`step::format` default schema), so no
/// `GEOMETRIC_VALIDATION_PROPERTIES_MIM` identifier is added.
pub(super) fn append_validation_properties(
    doc: &XcafDocument,
    labels: &[usize],
    is_multi: bool,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut emitter = ValPropEmitter {
        output: String::new(),
        next_id: records.keys().copied().max().unwrap_or(0) + 1,
        vol_unit: None,
        area_unit: None,
    };
    let mut emitted = HashSet::new();
    // Root labels only: children are reached through recursion
    // (`WritePropsForLabel` `cxx:2036-2046`).
    let children: HashSet<usize> = labels
        .iter()
        .filter_map(|&lab| doc.get(lab))
        .flat_map(|data| data.children.iter().copied())
        .collect();
    for &label in labels {
        if children.contains(&label) {
            continue;
        }
        emit_val_props_for_label(doc, &records, label, is_multi, &mut emitter, &mut emitted);
    }
    insert_step_data(step, &emitter.output)
}

fn emit_val_props_for_label(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    label: usize,
    is_multi: bool,
    emitter: &mut ValPropEmitter,
    emitted: &mut HashSet<usize>,
) {
    if !emitted.insert(label) {
        return;
    }
    let Some(data) = doc.get(label) else { return };
    let is_assembly = !data.children.is_empty();
    let (area, volume, centroid, children) =
        (data.area, data.volume, data.centroid, data.children.clone());

    // `FindTarget` needs the ProductDefinitionShape the shape is bound to.
    if let Some((target, context)) = label_shape_target(doc, records, label) {
        // `if (!theIsMulti || IsAssembly(label))` (`cxx:2012`).
        if !is_multi || is_assembly {
            if let Some(vol) = volume {
                emitter.emit_volume(target, context, vol);
            }
            if let Some(area) = area {
                emitter.emit_area(target, context, area);
            }
        }
        if let Some(pnt) = centroid {
            emitter.emit_centroid(target, context, pnt);
        }
    }

    for child in children {
        emit_val_props_for_label(doc, records, child, is_multi, emitter, emitted);
    }
}

/// `STEPConstruct_ValidationProps::FindTarget` product arm
/// (`STEPConstruct_ValidationProps.cxx:139-160`): resolve the label's PRODUCT
/// chain down to the `PRODUCT_DEFINITION_SHAPE` used by its SDR, together with
/// the representation context (`ContextOfItems`).
pub(super) fn label_shape_target(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    label: usize,
) -> Option<(usize, Option<usize>)> {
    let (pds, context, _repr) = label_shape_aspect_target(doc, records, label)?;
    Some((pds, context))
}

/// Same walk as [`label_shape_target`] but also yields the SDR's
/// `UsedRepresentation`, which `writeShapeAspect`
/// (`STEPCAFControl_Writer.cxx:3128-3140`) needs for the
/// `GEOMETRIC_ITEM_SPECIFIC_USAGE` representation slot.
pub(in crate::step_caf_control::writer) fn label_shape_aspect_target(
    doc: &XcafDocument,
    records: &HashMap<usize, crate::step::Record>,
    label: usize,
) -> Option<(usize, Option<usize>, usize)> {
    let name = doc.name(label)?;
    if name.is_empty() {
        return None;
    }
    let product = records.iter().find_map(|(&id, rec)| {
        (rec.type_name.eq_ignore_ascii_case("PRODUCT")
            && rec.args.get(1).is_some_and(|n| step_string(n) == name))
        .then_some(id)
    })?;
    let pdf = records.iter().find_map(|(&id, rec)| {
        (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
            && rec.args.get(2).and_then(step_ref) == Some(product))
        .then_some(id)
    })?;
    let pd = records.iter().find_map(|(&id, rec)| {
        (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
            && rec.args.get(2).and_then(step_ref) == Some(pdf))
        .then_some(id)
    })?;
    records.iter().find_map(|(_, sdr)| {
        if !sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION") {
            return None;
        }
        let pds = sdr.args.first().and_then(step_ref)?;
        if records.get(&pds)?.args.get(2).and_then(step_ref) != Some(pd) {
            return None;
        }
        let rep = sdr.args.get(1).and_then(step_ref)?;
        let context = records.get(&rep)?.args.get(2).and_then(step_ref);
        Some((pds, context, rep))
    })
}

/// Draft ids + text for `STEPConstruct_ValidationProps` measure entities.
struct ValPropEmitter {
    output: String,
    next_id: usize,
    vol_unit: Option<usize>,
    area_unit: Option<usize>,
}

impl ValPropEmitter {
    /// `AddProp` (`STEPConstruct_ValidationProps.cxx:373-414`).
    fn add_prop(&mut self, target: usize, context: Option<usize>, item: usize, descr: &str) {
        let propdef = self.next_id;
        let rep = self.next_id + 1;
        let pdr = self.next_id + 2;
        self.next_id += 3;
        let ctx = context
            .map(|c| format!("#{c}"))
            .unwrap_or_else(|| "$".into());
        self.output.push_str(&format!(
            "#{propdef}=PROPERTY_DEFINITION('geometric validation property',{},#{target});\n",
            step_quote(descr)
        ));
        self.output.push_str(&format!(
            "#{rep}=REPRESENTATION({},(#{item}),{ctx});\n",
            step_quote(descr)
        ));
        self.output.push_str(&format!(
            "#{pdr}=PROPERTY_DEFINITION_REPRESENTATION(#{propdef},#{rep});\n"
        ));
    }

    /// `AddVolume` (`STEPConstruct_ValidationProps.cxx:434-465`).
    fn emit_volume(&mut self, target: usize, context: Option<usize>, vol: f64) {
        let unit = self.ensure_derived_unit(true);
        let mri = self.next_id;
        self.next_id += 1;
        self.output.push_str(&format!(
            "#{mri}=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({}),#{unit});\n",
            step_num(vol)
        ));
        self.add_prop(target, context, mri, "volume");
    }

    /// `AddArea` (`STEPConstruct_ValidationProps.cxx:469-501`).
    fn emit_area(&mut self, target: usize, context: Option<usize>, area: f64) {
        let unit = self.ensure_derived_unit(false);
        let mri = self.next_id;
        self.next_id += 1;
        self.output.push_str(&format!(
            "#{mri}=MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE({}),#{unit});\n",
            step_num(area)
        ));
        self.add_prop(target, context, mri, "surface area");
    }

    /// `AddCentroid` (`STEPConstruct_ValidationProps.cxx:505-514`).
    fn emit_centroid(&mut self, target: usize, context: Option<usize>, pnt: (f64, f64, f64)) {
        let cp = self.next_id;
        self.next_id += 1;
        self.output.push_str(&format!(
            "#{cp}=CARTESIAN_POINT('centre point',({},{},{}));\n",
            step_num(pnt.0),
            step_num(pnt.1),
            step_num(pnt.2)
        ));
        self.add_prop(target, context, cp, "centroid");
    }

    /// `volUnit` / `areaUnit` derived units in millimetres
    /// (`STEPConstruct_ValidationProps.cxx:442-458`, `:478-492`).
    fn ensure_derived_unit(&mut self, volume: bool) -> usize {
        let cached = if volume { self.vol_unit } else { self.area_unit };
        if let Some(unit) = cached {
            return unit;
        }
        let mm = self.next_id;
        let due = self.next_id + 1;
        let du = self.next_id + 2;
        self.next_id += 3;
        self.output
            .push_str(&format!("#{mm}=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n"));
        self.output.push_str(&format!(
            "#{due}=DERIVED_UNIT_ELEMENT(#{mm},{});\n",
            step_num(if volume { 3.0 } else { 2.0 })
        ));
        self.output
            .push_str(&format!("#{du}=DERIVED_UNIT((#{due}));\n"));
        if volume {
            self.vol_unit = Some(du);
        } else {
            self.area_unit = Some(du);
        }
        du
    }
}
