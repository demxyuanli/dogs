use super::super::prelude::*;

use super::context::WriteCtx;

/// `STEPControl_Writer::InitializeMissingParameters` (`STEPControl_Writer.cxx`,
/// OCCT 8.0.1 #1334): default ShapeProcess ops when the writer has no session
/// flags — `SplitCommonVertex` then `DirectFaces` (same pair ActorWrite seeds).
///
/// Probe: `DOGS_WRITE_OPS=none` skips preheal; `scv` / `directfaces` /
/// `scv,directfaces` selects a subset (comma-separated, case-insensitive).
pub(crate) fn write_preheal(shape: &TopoShape) -> TopoShape {
    write_preheal_with_map(shape).0
}

/// The pre-heal result plus the `ShapeProcess_ShapeContext::Map()` it left
/// behind, chained back to `shape` itself.
///
/// `ActorWrite::Transfer` heals with one `XSAlgo_ShapeProcessor` and then
/// calls `aShapeProcessor.MergeTransferInfo(FP)` (`cxx:1465`), which rebinds the
/// finder-process mapper of every *original* sub-shape to the binder of its
/// healed replacement (`XSAlgo_ShapeProcessor.cxx:218-299`). That binding is
/// what lets `STEPConstruct::FindEntity(FP, Shape)` (`STEPConstruct.cxx:12-25`)
/// resolve a document sub-shape to the entity written for the healed one, and
/// so what `STEPCAFControl_Writer` styles depend on.
///
/// Each operation still runs in its own context (the port's long-standing
/// per-op pipeline, kept so the emitted geometry stays byte-identical); its
/// `myMap` is chained here so a key maps to the final replacement.
pub(crate) fn write_preheal_with_map(
    shape: &TopoShape,
) -> (TopoShape, Option<occt_topo::shape_process::ShapeProcessMap>) {
    let ops = write_preheal_ops();
    if ops.is_empty() {
        return (shape.clone(), None);
    }
    let trace = std::env::var_os("DOGS_WRITE_TRACE").is_some();
    let defaults = occt_topo::shhealing::ShapeFixParameters::default();
    let mut proc = crate::xs_algo::ShapeProcessor::from_shape_fix(&defaults);
    let mut cur = shape.clone();
    let mut chain = occt_topo::shape_process::ShapeProcessMap::new();
    let mut any = false;
    if trace {
        eprintln!("DOGS_WRITE_TRACE preheal-in {}", census(&cur));
    }
    for op in &ops {
        cur = proc.process_shape(&cur, std::slice::from_ref(op));
        if let Some(ctx) = proc.get_context() {
            any = true;
            chain_preheal_map(&mut chain, ctx.map());
        }
        if trace {
            eprintln!("DOGS_WRITE_TRACE after {op} {}", census(&cur));
        }
    }
    (cur, any.then_some(chain))
}

/// Chains one operation's `myMap` onto the accumulated original -> result map.
///
/// A key already mapped by an earlier operation is re-bound to this
/// operation's replacement of its intermediate (`ShapeProcess_ShapeContext::
/// RecModif` follows `map.Find` before consulting the reshaper,
/// `ShapeProcess_ShapeContext.cxx:283-288`).
fn chain_preheal_map(
    acc: &mut occt_topo::shape_process::ShapeProcessMap,
    step: &occt_topo::shape_process::ShapeProcessMap,
) {
    let mut moved: Vec<(TopoShape, TopoShape)> = Vec::new();
    for (orig, mid) in acc.pairs() {
        if let Some(res) = step.find(mid) {
            moved.push((orig.clone(), res));
        }
    }
    for (orig, res) in moved {
        acc.bind(&orig, &res);
    }
    for (orig, res) in step.pairs() {
        acc.bind(orig, res);
    }
}

/// `COUNTS`-style census of `shape` for the `DOGS_WRITE_TRACE` diagnostic.
fn census(shape: &TopoShape) -> String {
    let counts = occt_topo::topo_tools::shape_counts(shape);
    let occ = occt_topo::topo_tools::shape_occurrences(shape);
    let c = |t: occt_topo::abs::ShapeType| counts.get(&t).copied().unwrap_or(0);
    let o = |t: occt_topo::abs::ShapeType| occ.get(&t).copied().unwrap_or(0);
    use occt_topo::abs::ShapeType::{Compound, Edge, Face, Shell, Solid, Vertex, Wire};
    format!(
        "V={}/{} E={}/{} W={}/{} F={}/{} SH={}/{} SO={}/{} C={}/{}",
        c(Vertex),
        o(Vertex),
        c(Edge),
        o(Edge),
        c(Wire),
        o(Wire),
        c(Face),
        o(Face),
        c(Shell),
        o(Shell),
        c(Solid),
        o(Solid),
        c(Compound),
        o(Compound)
    )
}

fn write_preheal_ops() -> Vec<String> {
    let Ok(raw) = std::env::var("DOGS_WRITE_OPS") else {
        return vec![
            "SplitCommonVertex".to_string(),
            "DirectFaces".to_string(),
        ];
    };
    let lower = raw.to_ascii_lowercase();
    if lower.trim().is_empty() || lower == "none" || lower == "off" {
        return Vec::new();
    }
    let mut ops = Vec::new();
    for tok in lower.split(|c: char| c == ',' || c.is_whitespace()) {
        match tok.trim() {
            "" => {}
            "scv" | "splitcommonvertex" => ops.push("SplitCommonVertex".to_string()),
            "directfaces" | "df" => ops.push("DirectFaces".to_string()),
            other => eprintln!("DOGS_WRITE_OPS: unknown token {other}"),
        }
    }
    ops
}

/// Serialize the whole model to a STEP physical file.
pub fn write_step(model: &BRepModel) -> String {
    let mut ctx = WriteCtx::new();
    // `STEPControl_Writer::Transfer` calls `InitializeMissingParameters` first.
    for ms in &model.shapes {
        // `ActorWrite::TransferShape` (`cxx:1110`) derives `Tol` from the shape
        // as transferred, i.e. before the per-item `ShapeProcessor` pass.
        ctx.set_write_tolerance_from(&ms.shape);
        let healed = write_preheal(&ms.shape);
        ctx.write_shape_named(&ms.name, &healed);
    }
    ctx.finish()
}

/// Serialize the model to a STEP file on disk.
pub fn write_step_file(path: &str, model: &BRepModel) -> std::io::Result<()> {
    std::fs::write(path, write_step(model))
}

/// Serialize a single shape (wrapped in a one-shape model).
pub fn write_shape_step(shape: &TopoShape) -> String {
    let mut model = BRepModel::new();
    model.add("Shape", shape.clone());
    write_step(&model)
}

/// Serialize a single shape, emitting B-spline geometry for non-analytic
/// curves and surfaces (full `STEPControl_Writer` spline coverage).
///
/// Analytic geometry — planes/cylinders/cones/spheres/tori and
/// lines/circles/ellipses/parabolas — is written exactly. Anything else is
/// approximated by an interpolating B-spline and written as
/// `B_SPLINE_CURVE_WITH_KNOTS` / `B_SPLINE_SURFACE_WITH_KNOTS`, which the
/// reader reconstructs as a valid B-spline face/edge.
pub fn write_step_with_splines(shape: &TopoShape) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.splines = true;
    ctx.write_shape_named("Shape", shape)
        .ok_or_else(|| "write_step_with_splines: nothing to write".to_string())?;
    Ok(ctx.finish())
}

/// Serialize a single shape, overriding the `PRODUCT` name attribute.
pub fn write_step_with_name(shape: &TopoShape, name: &str) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.write_shape_named(name, shape)
        .ok_or_else(|| "write_step_with_name: nothing to write".to_string())?;
    Ok(ctx.finish())
}

/// Serialize a single shape with a STEP presentation style.
///
/// Emits what `STEPConstruct_Styles` writes for a coloured shape: the
/// `COLOUR_RGB` / fill-area chain plus its `PRESENTATION_STYLE_ASSIGNMENT`,
/// referenced from a `STYLED_ITEM` record (`MakeColorPSA` `cxx:601-660`,
/// `AddStyle` `cxx:290-321`).
pub fn write_step_with_color(shape: &TopoShape, color: (f64, f64, f64)) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    let rep = ctx
        .write_shape_named("Shape", shape)
        .ok_or_else(|| "write_step_with_color: nothing to write".to_string())?;
    for target in ctx.style_target_items(shape, rep) {
        ctx.emit_surface_styled_item(target, color);
    }
    Ok(ctx.finish())
}
