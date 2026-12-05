use super::super::prelude::*;
use super::super::*;
use super::super::write_preheal_with_map;

/// Shared assembly serialization; `splines` selects the geometry classifier.
///
/// Product / ShapeRep / SDR / PRPC / APD follow `STEPConstruct_Part` +
/// `ContextTool::AddAPD`. Each NAUO edge also emits the
/// `STEPConstruct_Assembly::MakeRelationship` placement graph
/// (PDS + IDT|CTO + complex SRRWT + CDSR) using the child
/// [`AssemblyOccurrence::trsf`]. `write_scaling_trsf` mirrors
/// `TransferSubShape` (`ActorWrite.cxx`).
pub(in crate::step) fn write_assembly_inner(
    a: &StepAssembly,
    splines: bool,
    write_scaling_trsf: bool,
) -> Result<String, String> {
    write_assembly_inner_with_occurrences(a, splines, write_scaling_trsf).map(|(text, _)| text)
}

pub(crate) fn write_assembly_inner_with_occurrences(
    a: &StepAssembly,
    splines: bool,
    write_scaling_trsf: bool,
) -> Result<(String, Vec<usize>), String> {
    write_assembly_inner_with_occurrences_and_items(a, splines, write_scaling_trsf)
        .map(|(text, occurrences, _)| (text, occurrences))
}

pub(crate) fn write_assembly_inner_with_occurrences_and_items(
    a: &StepAssembly,
    splines: bool,
    write_scaling_trsf: bool,
) -> Result<(String, Vec<usize>, HashMap<occt_topo::topo_tools::ShapeMapKey, usize>), String> {
    let mut ctx = WriteCtx::new();
    ctx.splines = splines;
    ctx.write_scaling_trsf = write_scaling_trsf;
    let mut defs: HashMap<String, usize> = HashMap::new();
    let mut reps: HashMap<String, usize> = HashMap::new();
    let mut occurrence_ids = Vec::new();

    // Assembly root: product chain + axis-only ShapeRep (parent SR end for CDSR).
    let (top_product, top_def) = ctx.emit_part_product_chain(&a.name);
    let top_rep = ctx.emit_assembly_shape_rep(&a.name);
    ctx.emit_part_sdr(top_def, top_rep);
    ctx.emit_prpc(top_product);
    defs.insert(a.name.clone(), top_def);
    reps.insert(a.name.clone(), top_rep);

    for (name, shape) in &a.products {
        let (product, def) = ctx.emit_part_product_chain(name);
        let items = ctx.emit_top(shape);
        let rep = if items.is_empty() {
            ctx.emit_assembly_shape_rep(name)
        } else {
            ctx.emit_advanced_brep_shape_rep(name, &items)
        };
        ctx.emit_part_sdr(def, rep);
        ctx.emit_prpc(product);
        defs.insert(name.clone(), def);
        reps.insert(name.clone(), rep);
    }

    for (parent, kids) in &a.children {
        let pdef = defs
            .get(parent)
            .copied()
            .ok_or_else(|| format!("write_step_assembly: unknown parent '{parent}'"))?;
        let parent_rep = reps
            .get(parent)
            .copied()
            .ok_or_else(|| format!("write_step_assembly: missing ShapeRep for '{parent}'"))?;
        for kid in kids {
            let kdef = defs
                .get(&kid.name)
                .copied()
                .ok_or_else(|| format!("write_step_assembly: unknown child '{}'", kid.name))?;
            let child_rep = reps
                .get(&kid.name)
                .copied()
                .ok_or_else(|| {
                    format!("write_step_assembly: missing ShapeRep for '{}'", kid.name)
                })?;
            // `STEPConstruct_Assembly::MakeRelationship` leaves the NAUO name
            // empty; only `STEPCAFControl_Writer::WriteNames` replaces it with
            // the component's label name (`STEPCAFControl_Writer.cxx:1731`), so
            // a caller-set `instance_name` is the only thing that may leak in.
            let (nauo, _) = ctx.emit_assembly_placement_link_ids(
                kid.instance_name.as_deref(),
                pdef,
                kdef,
                parent_rep,
                child_rep,
                kid.trsf.as_ref(),
            );
            occurrence_ids.push(nauo);
        }
    }
    ctx.emit_apd();
    let shape_item_ids = ctx.shape_item_ids.clone();
    Ok((ctx.finish(), occurrence_ids, shape_item_ids))
}

/// Serialize a model to STEP, emitting B-spline geometry for non-analytic
/// curves and surfaces (the spline-capable counterpart of [`write_step`]).
pub fn write_step_model_with_splines(model: &BRepModel) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.splines = true;
    for ms in &model.shapes {
        ctx.write_shape_named(&ms.name, &ms.shape);
    }
    Ok(ctx.finish())
}

/// Serialize a model to STEP, attaching a `COLOUR_RGB` style to each shape
/// whose `ModelShape.color` is set.
///
/// Shapes without a color are written plain. This is the model-level
/// counterpart of [`write_step_with_color`], reading the colors already
/// stored on the [`BRepModel`] (e.g. via `add_with_color`).
pub fn write_step_model_with_colors(model: &BRepModel) -> Result<String, String> {
    write_step_model_with_colors_and_items(model).map(|(text, _)| text)
}

/// [`write_step_model_with_colors`] plus the transferred-shape ->
/// `RepresentationItem` table, so a caller can attach further styles (layers,
/// visual materials) to the same entities
/// (`STEPCAFControl_Writer::WriteLayers`, `cxx:2115-2165`).
pub(crate) fn write_step_model_with_colors_and_items(
    model: &BRepModel,
) -> Result<(String, HashMap<occt_topo::topo_tools::ShapeMapKey, usize>), String> {
    let mut ctx = WriteCtx::new();
    for ms in &model.shapes {
        ctx.set_write_tolerance_from(&ms.shape);
        let (healed, heal_map) = write_preheal_with_map(&ms.shape);
        let rep = ctx.write_shape_named(&ms.name, &healed);
        // `aShapeProcessor.MergeTransferInfo(FP)` (`ActorWrite.cxx:1465`): the
        // colour passes below (and `CafWriter`'s sub-shape styles) are keyed by
        // the document's own, pre-heal sub-shapes.
        if let Some(map) = heal_map {
            ctx.merge_shape_process_map(&map);
        }
        if let (Some(rep), Some(c)) = (rep, ms.color) {
            for target in ctx.style_target_items(&healed, rep) {
                ctx.emit_surface_styled_item(target, (c.r as f64, c.g as f64, c.b as f64));
            }
        }
        if let Some(rep) = rep {
            // `WriteLayers` assigns the layer to the label shape's items
            // (`FindEntities`, `STEPCAFControl_Writer.cxx:2147-2152`), never to
            // the representation.
            let targets = ctx.style_target_items(&healed, rep);
            let mut layers = ms.layers.clone();
            if !ms.layer.is_empty() && !layers.contains(&ms.layer) {
                layers.push(ms.layer.clone());
            }
            for layer in layers {
                let layer = super::super::format::esc_str(&layer);
                for target in &targets {
                    ctx.w.emit(format!(
                        "PRESENTATION_LAYER_ASSIGNMENT('{layer}','',(#{target}))"
                    ));
                }
            }
        }
    }
    let items = ctx.shape_item_ids.clone();
    Ok((ctx.finish(), items))
}

/// Serialize a model and attach XCAF subshape colors to the representation
/// items produced for those exact faces, edges, or vertices.
pub fn write_step_model_with_subshape_colors(
    model: &BRepModel,
    styles: &[(occt_topo::shape::TopoShape, Option<(f64, f64, f64)>, bool)],
) -> Result<String, String> {
    write_step_model_with_subshape_colors_and_items(model, styles).map(|(text, _)| text)
}

/// [`write_step_model_with_subshape_colors`] plus the transferred-shape ->
/// `RepresentationItem` table (see [`write_step_model_with_colors_and_items`]).
pub(crate) fn write_step_model_with_subshape_colors_and_items(
    model: &BRepModel,
    styles: &[(occt_topo::shape::TopoShape, Option<(f64, f64, f64)>, bool)],
) -> Result<(String, HashMap<occt_topo::topo_tools::ShapeMapKey, usize>), String> {
    let mut ctx = WriteCtx::new();
    for ms in &model.shapes {
        ctx.set_write_tolerance_from(&ms.shape);
        let (healed, heal_map) = write_preheal_with_map(&ms.shape);
        let rep = ctx.write_shape_named(&ms.name, &healed);
        // `aShapeProcessor.MergeTransferInfo(FP)` (`ActorWrite.cxx:1465`): the
        // styles below are keyed by the document's own (pre-heal) sub-shapes.
        if let Some(map) = heal_map {
            ctx.merge_shape_process_map(&map);
        }
        if let (Some(rep), Some(c)) = (rep, ms.color) {
            for target in ctx.style_target_items(&healed, rep) {
                ctx.emit_surface_styled_item(target, (c.r as f64, c.g as f64, c.b as f64));
            }
        }
    }
    for (shape, color, invisible) in styles {
        let Some(&item) = ctx.shape_item_ids.get(&occt_topo::topo_tools::shape_map_key(shape)) else { continue };
        if color.is_none() && !invisible { continue; }
        // `MakeColorPSA` surface chain for a face / shell / solid, curve chain
        // otherwise (`cxx:601-711`), each wrapped in its
        // `PRESENTATION_STYLE_ASSIGNMENT` (`cxx:290-321`).
        let mut styled = item;
        if let Some(rgb) = *color {
            styled = match shape.shape_type() {
                occt_topo::abs::ShapeType::Face
                | occt_topo::abs::ShapeType::Shell
                | occt_topo::abs::ShapeType::Solid => ctx.emit_surface_styled_item(item, rgb),
                _ => ctx.emit_curve_styled_item(item, rgb),
            };
        }
        if *invisible {
            ctx.w.emit(format!("INVISIBILITY('',(#{styled}))"));
        }
    }
    let items = ctx.shape_item_ids.clone();
    Ok((ctx.finish(), items))
}

/// Serialize a model with per-shape [`StepWriteOptions`].
///
/// Each shape in the model is written with the shared options; spline output
/// applies to every shape, and the color/units/name defaults apply as in
/// [`write_step_with_options`]. Shape names come from the model, so `opts.name`
/// is only used as a fallback for unnamed shapes.
pub fn write_step_model_with_options(model: &BRepModel, opts: &StepWriteOptions) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.splines = opts.splines;
    for ms in &model.shapes {
        let name = if ms.name.is_empty() { opts.name.clone() } else { ms.name.clone() };
        let rep = ctx.write_shape_named(&name, &ms.shape);
        if let (Some(rep), Some((r, g, b))) = (rep, opts.color) {
            for target in ctx.style_target_items(&ms.shape, rep) {
                ctx.emit_surface_styled_item(target, (r, g, b));
            }
        }
    }
    let _ = &opts.units; // units already on WriteCtx geom context
    Ok(ctx.finish())
}

/// Read a STEP physical file from disk, also returning collected warnings for
/// skipped or unsupported entities.
pub fn read_step_file_with_warnings(path: &str) -> Result<(BRepModel, Vec<String>), String> {
    let content = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    read_step_with_warnings(&content)
}

/// Serialize a list of named shapes into one STEP file.
///
/// Each `(name, shape)` pair becomes its own representation + product pair,
/// exactly as [`write_step`] does for a [`BRepModel`], without requiring the
/// caller to build a model object first. The reader returns each shape under
/// its `name`.
pub fn write_step_shapes(shapes: &[(String, TopoShape)]) -> String {
    let mut ctx = WriteCtx::new();
    for (name, shape) in shapes {
        ctx.write_shape_named(name, shape);
    }
    ctx.finish()
}

/// Spline-capable counterpart of [`write_step_shapes`]: non-analytic curves
/// and surfaces are emitted as B-splines.
pub fn write_step_shapes_with_splines(shapes: &[(String, TopoShape)]) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.splines = true;
    for (name, shape) in shapes {
        ctx.write_shape_named(name, shape);
    }
    Ok(ctx.finish())
}

/// Serialize a compound as its named children in one STEP file.
///
/// A [`TopoShape`] of type `Compound` is flattened: each child shape is written
/// as a named representation (`Child1`, `Child2`, ...), which the reader
/// reconstructs as separate model shapes. Non-compound shapes are written as a
/// single `"Shape"` representation.
pub fn write_step_compound(compound: &TopoShape) -> Result<String, String> {
    if !compound.is_compound() {
        return write_step_with_splines(compound);
    }
    let kids: Vec<TopoShape> = compound
        .tshape
        .read()
        .unwrap()
        .children
        .clone();
    if kids.is_empty() {
        return Err("write_step_compound: empty compound".into());
    }
    let named: Vec<(String, TopoShape)> = kids
        .into_iter()
        .enumerate()
        .map(|(i, k)| (format!("Child{}", i + 1), k))
        .collect();
    Ok(write_step_shapes_with_splines(&named)?)
}

