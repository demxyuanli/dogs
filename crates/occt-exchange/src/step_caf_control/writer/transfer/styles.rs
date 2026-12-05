//! Colours / layers / invisibility / visual-material passes: `SHUO`
//! occurrence overrides, assembly sub-shape styles, product shape attributes
//! and `XCAFPrs` visual materials.

use std::collections::{HashMap, HashSet};

use occt_topo::abs::ShapeType;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use super::literals::{insert_step_data, step_num, step_quote, step_ref, step_string};
use crate::step::parse_records;
use crate::xcaf_doc::{ColorTool, ColorType, DocSection, LayerTool, VisMaterialTool, XcafDocument};

pub(super) fn append_shuo_entities(doc: &XcafDocument, occurrence_ids: &HashMap<usize, usize>, step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, DocSection::Colors as i32).unwrap_or(0) };
    for (label, data) in doc.labels.iter().enumerate() {
        if data.graph.guid != Some(crate::xcaf_doc::guids::SHUO_REF_GUID) { continue; }
        let Some(upper_component) = data.parent else { continue };
        for &next_shuo in &data.graph.children {
            let Some(next_component) = doc.get(next_shuo).and_then(|l| l.parent) else { continue };
            let (Some(&upper_id), Some(&next_usage_id)) = (occurrence_ids.get(&upper_component), occurrence_ids.get(&next_component)) else { continue };
            let Some(upper) = records.get(&upper_id) else { continue };
            let inherited = upper.args.iter().take(6).cloned().collect::<Vec<_>>().join(",");
            output.push_str(&format!("#{next_id}=(NEXT_ASSEMBLY_USAGE_OCCURRENCE({inherited}) SPECIFIED_HIGHER_USAGE_OCCURRENCE(#{upper_id},#{next_usage_id}));\n"));
            next_id += 1;

            // A SHUO style is an occurrence override. STEP represents it as a
            // context-dependent overriding style on the referred product's
            // representation, with the occurrence SRRWT as its style context.
            let surf = colors.get_color(doc, label, ColorType::Surf);
            let curve = colors.get_color(doc, label, ColorType::Curv);
            if surf.is_none() && curve.is_none() && !data.invisible { continue; }
            let Some(product_name) = doc.get(next_component).and_then(|l| l.shape_ref).and_then(|r| doc.name(r)) else { continue };
            let Some(product) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
                && rec.args.first().is_some_and(|n| step_string(n) == product_name)).then_some(id)) else { continue };
            let Some(pdf) = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
                && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)) else { continue };
            let Some(pd) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
                && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)) else { continue };
            let Some(rep) = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
                && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                    .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
                .then(|| sdr.args.get(1).and_then(step_ref)).flatten()) else { continue };
            // Resolve the SRRWT through this occurrence's PDS, since the same
            // product representation may be instanced many times.
            let context = records.iter().find_map(|(&id, rec)| {
                if !rec.type_name.eq_ignore_ascii_case("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") { return None; }
                let pds = rec.args.get(1).and_then(step_ref).and_then(|p| records.get(&p))?;
                (pds.args.get(2).and_then(step_ref) == Some(next_usage_id))
                    .then(|| rec.args.first().and_then(step_ref)).flatten().map(|srr| (id, srr))
            });
            let Some((_, context)) = context else { continue };
            let Some(srr) = records.get(&context) else { continue };
            let context_refs = srr.args.iter().flat_map(|a| crate::step::dim_tol::parse_util::collect_refs_in_args(std::slice::from_ref(a)))
                .chain(srr.members.iter().flat_map(|(_, args)| crate::step::dim_tol::parse_util::collect_refs_in_args(args)));
            let item_rep = context_refs.into_iter().find(|id| records.get(id).is_some_and(|r| {
                matches!(r.type_name.as_str(), "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
                    | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" | "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
                    | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION" | "FACETED_BREP_SHAPE_REPRESENTATION")
            })).unwrap_or(rep);

            let mut style_items = Vec::new();
            if let Some(color) = surf {
                let c = next_id + 1; let fill_color = next_id + 2; let fill = next_id + 3;
                let surface_fill = next_id + 4; let side = next_id + 5; let usage = next_id + 6;
                next_id += 7;
                output.push_str(&format!("#{c}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
                output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{c});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{surface_fill}=SURFACE_STYLE_FILL_AREA(#{fill});\n#{side}=SURFACE_SIDE_STYLE('',(#{surface_fill}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n"));
                style_items.push(usage);
            }
            if let Some(color) = curve {
                let c = next_id; let font = next_id + 1; let curve_style = next_id + 2;
                next_id += 3;
                output.push_str(&format!("#{c}=COLOUR_RGB('',{},{},{});\n#{font}=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#{curve_style}=CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{c});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
                style_items.push(curve_style);
            }
            let psa = next_id; next_id += 1;
            output.push_str(&format!("#{psa}=PRESENTATION_STYLE_BY_CONTEXT(({}));\n", style_items.iter().map(|id| format!("#{id}")).collect::<Vec<_>>().join(",")));
            let base = next_id; next_id += 1;
            output.push_str(&format!("#{base}=STYLED_ITEM('',(),#{item_rep});\n"));
            let styled = next_id; next_id += 1;
            output.push_str(&format!("#{styled}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{psa}),#{item_rep},#{base},(#{context}));\n"));
            if data.invisible {
                output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{styled}));\n"));
                next_id += 1;
            }
        }
    }
    insert_step_data(step, &output)
}

pub(super) fn append_assembly_subshape_styles(
    doc: &XcafDocument,
    labels: &[usize],
    item_ids: &HashMap<ShapeMapKey, usize>,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, DocSection::Colors as i32).unwrap_or(0) };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut emitted = HashSet::new();
    let mut output = String::new();
    for &owner in labels {
        let Some(owner_data) = doc.get(owner) else { continue };
        for &child in &owner_data.children {
            let Some(data) = doc.get(child) else { continue };
            let Some(shape) = data.shape.as_ref() else { continue };
            let Some(&item) = item_ids.get(&shape_map_key(shape)) else { continue };
            if !emitted.insert(item) || !records.contains_key(&item) { continue; }
            let surf = matches!(shape.shape_type(), ShapeType::Face | ShapeType::Shell | ShapeType::Solid);
            let color = colors.get_color(doc, child, if surf { ColorType::Surf } else { ColorType::Curv });
            if color.is_none() && !data.invisible { continue; }
            let mut styles = Vec::new();
            if let Some(c) = color {
                let color_id = next_id; next_id += 1;
                output.push_str(&format!("#{color_id}=COLOUR_RGB('',{},{},{});\n", step_num(c.r as f64), step_num(c.g as f64), step_num(c.b as f64)));
                if surf {
                    let fill_color = next_id; let fill = next_id + 1; let surface_fill = next_id + 2;
                    let side = next_id + 3; let usage = next_id + 4; next_id += 5;
                    output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{color_id});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{surface_fill}=SURFACE_STYLE_FILL_AREA(#{fill});\n#{side}=SURFACE_SIDE_STYLE('',(#{surface_fill}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n"));
                    styles.push(usage);
                } else {
                    let font = next_id; let curve = next_id + 1; next_id += 2;
                    output.push_str(&format!("#{font}=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#{curve}=CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{color_id});\n"));
                    styles.push(curve);
                }
            }
            if !styles.is_empty() {
                let styled = next_id; next_id += 1;
                output.push_str(&format!("#{styled}=STYLED_ITEM('',({}),#{item});\n", styles.iter().map(|id| format!("#{id}")).collect::<Vec<_>>().join(",")));
                if data.invisible {
                    output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{styled}));\n"));
                    next_id += 1;
                }
            } else if data.invisible {
                output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{item}));\n"));
                next_id += 1;
            }
        }
    }
    insert_step_data(step, &output)
}

pub(super) fn append_assembly_shape_attrs(
    doc: &XcafDocument,
    labels: &[usize],
    item_ids: &HashMap<ShapeMapKey, usize>,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, DocSection::Colors as i32).unwrap_or(0) };
    let layers = LayerTool { base: doc.find_child_ro(doc.doc_label, DocSection::Layers as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut seen = HashSet::new();
    for &label in labels {
        if doc.get(label).and_then(|l| l.shape_ref).is_some() { continue; }
        let target = label;
        let Some(name) = doc.name(target) else { continue };
        if !seen.insert(name.to_string()) { continue; }
        let product = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
            && rec.args.first().is_some_and(|n| step_string(n) == name)).then_some(id));
        let Some(product) = product else { continue };
        let pdf = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
            && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id));
        let Some(pdf) = pdf else { continue };
        let pd = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
            && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id));
        let Some(pd) = pd else { continue };
        let rep = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
            && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
            .then(|| sdr.args.get(1).and_then(step_ref)).flatten());
        let Some(rep) = rep else { continue };
        // `WriteStyles` / `WriteLayers` resolve the label's shape to its
        // transferred items (`STEPConstruct::FindEntities(FP, shape)`,
        // `STEPCAFControl_Writer.cxx:2115-2165`, `cxx:1360-1392`): a style whose
        // item is the `ShapeRepresentation` is a *root* style, and a file with
        // root styles only loses every colour on re-import
        // (`STEPConstruct_Styles::LoadStyles`, `cxx:508-554`). A compound has no
        // item of its own, so the label colour lands on its children's items.
        let targets: Vec<usize> = match doc.get(target).and_then(|l| l.shape.clone()) {
            Some(shape) => {
                let items = crate::step::style_items_for(item_ids, &shape);
                if items.is_empty() { vec![rep] } else { items }
            }
            None => vec![rep],
        };
        if let Some(color) = colors.get_color(doc, target, ColorType::Surf) {
            for &item in &targets {
                crate::step::construct::push_surface_styled_item(
                    &mut output,
                    &mut next_id,
                    item,
                    (color.r as f64, color.g as f64, color.b as f64),
                );
            }
        }
        if let Some(color) = colors.get_color(doc, target, ColorType::Curv) {
            for &item in &targets {
                crate::step::construct::push_curve_styled_item(
                    &mut output,
                    &mut next_id,
                    item,
                    (color.r as f64, color.g as f64, color.b as f64),
                );
            }
        }
        for layer in layers.get_layers(doc, target) {
            let Some(layer_name) = layers.get_layer(doc, layer) else { continue };
            for &item in &targets {
                output.push_str(&format!("#{next_id}=PRESENTATION_LAYER_ASSIGNMENT({},'',(#{item}));\n", step_quote(&layer_name)));
                next_id += 1;
            }
        }
    }
    insert_step_data(step, &output)
}

pub(super) fn append_visual_material_styles(
    doc: &XcafDocument,
    labels: &[usize],
    item_ids: &HashMap<ShapeMapKey, usize>,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let tool = VisMaterialTool { base: doc.find_child_ro(doc.doc_label, DocSection::VisMaterials as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut seen = HashSet::new();
    for &label in labels {
        let Some(name) = doc.name(label) else { continue };
        if !seen.insert(name.to_string()) { continue; }
        let Some(material) = tool.get_shape_material(doc, label) else { continue };
        let common = material.convert_to_common_material();
        if !common.is_defined { continue; }
        let Some(product) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
            && rec.args.first().is_some_and(|n| step_string(n) == name)).then_some(id)) else { continue };
        let Some(pdf) = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
            && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)) else { continue };
        let Some(pd) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
            && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)) else { continue };
        let Some(rep) = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
            && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
            .then(|| sdr.args.get(1).and_then(step_ref)).flatten()) else { continue };
        // `MakeSTEPStyles` styles the label's transferred items, not the
        // representation (`STEPCAFControl_Writer.cxx:1360-1392`): a style on
        // the `ShapeRepresentation` is a root style, and `LoadStyles`
        // (`STEPConstruct_Styles.cxx:508-554`) drops every root style when the
        // file carries no leaf style. Compound labels recurse to their items.
        let targets: Vec<usize> = match doc.get(label).and_then(|l| l.shape.clone()) {
            Some(shape) => {
                let items = crate::step::style_items_for(item_ids, &shape);
                if items.is_empty() { vec![rep] } else { items }
            }
            None => vec![rep],
        };
        let color = common.diffuse_color.to_srgb();
        let rgb = next_id; let fill_color = next_id + 1; let fill = next_id + 2;
        let fill_area = next_id + 3; let transparency = next_id + 4;
        let rendering = next_id + 5; let side = next_id + 6; let usage = next_id + 7;
        let psa = next_id + 8; next_id += 9;
        output.push_str(&format!("#{rgb}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
        output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{rgb});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{fill_area}=SURFACE_STYLE_FILL_AREA(#{fill});\n"));
        output.push_str(&format!("#{transparency}=SURFACE_STYLE_TRANSPARENT({});\n", step_num(common.transparency as f64)));
        let specular = common.specular_color.to_srgb();
        let specular_id = next_id; next_id += 1;
        let reflectance_id = next_id; next_id += 1;
        output.push_str(&format!("#{specular_id}=COLOUR_RGB('',{},{},{});\n#{reflectance_id}=SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE_SPECULAR(1.,1.,1.,{},#{specular_id});\n", step_num(specular.r as f64), step_num(specular.g as f64), step_num(specular.b as f64), step_num((common.shininess * 128.0) as f64)));
        output.push_str(&format!("#{rendering}=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#{rgb},(#{transparency},#{reflectance_id}));\n#{side}=SURFACE_SIDE_STYLE('',(#{fill_area},#{rendering}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n#{psa}=PRESENTATION_STYLE_ASSIGNMENT((#{usage}));\n"));
        for &item in &targets {
            let styled_id = next_id;
            next_id += 1;
            output.push_str(&format!("#{styled_id}=STYLED_ITEM('',(#{psa}),#{item});\n"));
        }
    }
    insert_step_data(step, &output)
}

pub(super) fn append_visual_material_occurrences(
    doc: &XcafDocument,
    occurrences: &HashMap<usize, usize>,
    item_ids: &HashMap<ShapeMapKey, usize>,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let tool = VisMaterialTool { base: doc.find_child_ro(doc.doc_label, DocSection::VisMaterials as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    for (&component, &nauo) in occurrences {
        let mut material = tool.get_shape_material(doc, component);
        if material.is_none() {
            material = doc.labels.iter().enumerate().find_map(|(id, l)| {
                (l.graph.guid == Some(crate::xcaf_doc::guids::SHUO_REF_GUID) && l.parent == Some(component))
                    .then(|| tool.get_shape_material(doc, id)).flatten()
            });
        }
        let Some(material) = material else { continue };
        let common = material.convert_to_common_material();
        if !common.is_defined { continue; }
        let Some((context, rep)) = records.iter().find_map(|(_, cdsr)| {
            if !cdsr.type_name.eq_ignore_ascii_case("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") { return None; }
            let pds = cdsr.args.get(1).and_then(step_ref).and_then(|id| records.get(&id))?;
            if pds.args.get(2).and_then(step_ref) != Some(nauo) { return None; }
            let context = cdsr.args.first().and_then(step_ref)?;
            let srr = records.get(&context)?;
            let refs = srr.args.iter().flat_map(|a| crate::step::dim_tol::parse_util::collect_refs_in_args(std::slice::from_ref(a)))
                .chain(srr.members.iter().flat_map(|(_, args)| crate::step::dim_tol::parse_util::collect_refs_in_args(args)));
            let rep = refs.into_iter().find(|id| records.get(id).is_some_and(|r| matches!(r.type_name.as_str(),
                "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION" | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                | "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION" | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"
                | "FACETED_BREP_SHAPE_REPRESENTATION")))?;
            Some((context, rep))
        }) else { continue };
        // `MakeSTEPStyles(..., anIsComponent=true)` styles the referred
        // product's transferred items, and the over-ridden base style is the
        // product-level `STYLED_ITEM` on that same item
        // (`STEPCAFControl_Writer.cxx:1416-1422`, `STEPConstruct_Styles.cxx:
        // 325-337`). The component label's shape is a located copy of the
        // referred product's shape, so the item table is queried with the
        // referred label's own shape.
        let referred = doc.get(component).and_then(|l| l.shape_ref).unwrap_or(component);
        let targets: Vec<usize> = match doc.get(referred).and_then(|l| l.shape.clone()) {
            Some(shape) => {
                let items = crate::step::style_items_for(item_ids, &shape);
                if items.is_empty() { vec![rep] } else { items }
            }
            None => vec![rep],
        };
        let color = common.diffuse_color.to_srgb();
        let rgb = next_id; let fill_color = next_id + 1; let fill = next_id + 2;
        let fill_area = next_id + 3; let transparency = next_id + 4;
        let specular = next_id + 5; let reflectance = next_id + 6; let rendering = next_id + 7;
        let side = next_id + 8; let usage = next_id + 9; let pbc = next_id + 10;
        next_id += 11;
        output.push_str(&format!("#{rgb}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
        output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{rgb});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{fill_area}=SURFACE_STYLE_FILL_AREA(#{fill});\n#{transparency}=SURFACE_STYLE_TRANSPARENT({});\n", step_num(common.transparency as f64)));
        let spec = common.specular_color.to_srgb();
        output.push_str(&format!("#{specular}=COLOUR_RGB('',{},{},{});\n#{reflectance}=SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE_SPECULAR(1.,1.,1.,{},#{specular});\n", step_num(spec.r as f64), step_num(spec.g as f64), step_num(spec.b as f64), step_num((common.shininess * 128.0) as f64)));
        output.push_str(&format!("#{rendering}=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#{rgb},(#{transparency},#{reflectance}));\n#{side}=SURFACE_SIDE_STYLE('',(#{fill_area},#{rendering}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n#{pbc}=PRESENTATION_STYLE_BY_CONTEXT((#{usage}),#{rep});\n"));
        for &item in &targets {
            let existing_style = records.iter().find_map(|(&id, r)| (r.type_name == "STYLED_ITEM" && r.args.get(2).and_then(step_ref) == Some(item)).then_some(id));
            let base_ref = if let Some(style) = existing_style { format!("#{style}") } else {
                let base = next_id; next_id += 1;
                output.push_str(&format!("#{base}=STYLED_ITEM('',(),#{item});\n")); format!("#{base}")
            };
            let override_id = next_id; next_id += 1;
            output.push_str(&format!("#{override_id}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{pbc}),#{item},{base_ref},(#{context}));\n"));
        }
    }
    insert_step_data(step, &output)
}


