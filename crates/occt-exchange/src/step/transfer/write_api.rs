use super::super::prelude::*;
use super::super::*;
use super::super::write_preheal;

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
    let mut ctx = WriteCtx::new();
    for ms in &model.shapes {
        ctx.set_write_tolerance_from(&ms.shape);
        let healed = write_preheal(&ms.shape);
        let rep = ctx.write_shape_named(&ms.name, &healed);
        if let (Some(rep), Some(c)) = (rep, ms.color) {
            let color = ctx.w.emit(format!(
                "COLOUR_RGB('',{},{},{})",
                step_real(c.r as f64),
                step_real(c.g as f64),
                step_real(c.b as f64)
            ));
            let fill = ctx.w.emit(format!("SURFACE_STYLE_FILL_AREA('',#{color})"));
            let usage = ctx.w.emit(format!("SURFACE_STYLE_USAGE('',#{fill})"));
            ctx.w.emit(format!("STYLED_ITEM('',(#{usage}),#{rep})"));
        }
        if let Some(rep) = rep {
            let mut layers = ms.layers.clone();
            if !ms.layer.is_empty() && !layers.contains(&ms.layer) {
                layers.push(ms.layer.clone());
            }
            for layer in layers {
                let layer = super::super::format::esc_str(&layer);
                ctx.w.emit(format!(
                    "PRESENTATION_LAYER_ASSIGNMENT('{layer}','',(#{rep}))"
                ));
            }
        }
    }
    Ok(ctx.finish())
}

/// Serialize a model and attach XCAF subshape colors to the representation
/// items produced for those exact faces, edges, or vertices.
pub fn write_step_model_with_subshape_colors(
    model: &BRepModel,
    styles: &[(occt_topo::shape::TopoShape, Option<(f64, f64, f64)>, bool)],
) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    for ms in &model.shapes {
        ctx.set_write_tolerance_from(&ms.shape);
        let healed = write_preheal(&ms.shape);
        let rep = ctx.write_shape_named(&ms.name, &healed);
        if let (Some(rep), Some(c)) = (rep, ms.color) {
            let color = ctx.w.emit(format!("COLOUR_RGB('',{},{},{})", step_real(c.r as f64), step_real(c.g as f64), step_real(c.b as f64)));
            let fill = ctx.w.emit(format!("SURFACE_STYLE_FILL_AREA('',#{color})"));
            let usage = ctx.w.emit(format!("SURFACE_STYLE_USAGE('',#{fill})"));
            ctx.w.emit(format!("STYLED_ITEM('',(#{usage}),#{rep})"));
        }
    }
    for (shape, color, invisible) in styles {
        let Some(&item) = ctx.shape_item_ids.get(&occt_topo::topo_tools::shape_map_key(shape)) else { continue };
        if color.is_none() && !invisible { continue; }
        let mut styled_id = item;
        if let Some((r, g, b)) = color {
            let color_id = ctx.w.emit(format!("COLOUR_RGB('',{},{},{})", step_real(*r), step_real(*g), step_real(*b)));
            styled_id = match shape.shape_type() {
                occt_topo::abs::ShapeType::Face | occt_topo::abs::ShapeType::Shell | occt_topo::abs::ShapeType::Solid => {
                    let fill_color = ctx.w.emit(format!("FILL_AREA_STYLE_COLOUR('',#{color_id})"));
                    let fill = ctx.w.emit(format!("FILL_AREA_STYLE('',(#{fill_color}))"));
                    let surface_fill = ctx.w.emit(format!("SURFACE_STYLE_FILL_AREA('',#{fill})"));
                    let side = ctx.w.emit(format!("SURFACE_SIDE_STYLE('',(#{surface_fill}))"));
                    let usage = ctx.w.emit(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
                    ctx.w.emit(format!("STYLED_ITEM('',(#{usage}),#{item})"))
                }
                _ => {
                    let font = ctx.w.emit("DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')".into());
                    let curve = ctx.w.emit(format!("CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{color_id})"));
                    ctx.w.emit(format!("STYLED_ITEM('',(#{curve}),#{item})"))
                }
            };
        }
        if *invisible {
            ctx.w.emit(format!("INVISIBILITY('',(#{styled_id}))"));
        }
    }
    Ok(ctx.finish())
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
            let color = ctx.w.emit(format!(
                "COLOUR_RGB('',{},{},{})",
                step_real(r),
                step_real(g),
                step_real(b)
            ));
            let fill = ctx.w.emit(format!("SURFACE_STYLE_FILL_AREA('',#{color})"));
            let usage = ctx.w.emit(format!("SURFACE_STYLE_USAGE('',#{fill})"));
            ctx.w.emit(format!("STYLED_ITEM('',(#{usage}),#{rep})"));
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

