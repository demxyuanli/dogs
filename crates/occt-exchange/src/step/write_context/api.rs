use super::super::prelude::*;
use super::super::*;

use super::context::WriteCtx;

/// `STEPControl_Writer::InitializeMissingParameters` (`STEPControl_Writer.cxx`,
/// OCCT 8.0.1 #1334): default ShapeProcess ops when the writer has no session
/// flags — `SplitCommonVertex` then `DirectFaces` (same pair ActorWrite seeds).
///
/// Probe: `DOGS_WRITE_OPS=none` skips preheal; `scv` / `directfaces` /
/// `scv,directfaces` selects a subset (comma-separated, case-insensitive).
pub(crate) fn write_preheal(shape: &TopoShape) -> TopoShape {
    let ops = write_preheal_ops();
    if ops.is_empty() {
        return shape.clone();
    }
    let trace = std::env::var_os("DOGS_WRITE_TRACE").is_some();
    let defaults = occt_topo::shhealing::ShapeFixParameters::default();
    let mut proc = crate::xs_algo::ShapeProcessor::from_shape_fix(&defaults);
    let mut cur = shape.clone();
    if trace {
        eprintln!("DOGS_WRITE_TRACE preheal-in {}", census(&cur));
    }
    for op in &ops {
        cur = proc.process_shape(&cur, std::slice::from_ref(op));
        if trace {
            eprintln!("DOGS_WRITE_TRACE after {op} {}", census(&cur));
        }
    }
    cur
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

/// Serialize a single shape with a minimal STEP style block.
///
/// A `COLOUR_RGB` and the `SURFACE_STYLE_FILL_AREA` / `SURFACE_STYLE_USAGE`
/// style chain are attached to the shape's representation through a
/// `STYLED_ITEM` record. The style is decorative: STEP readers that do not
/// interpret presentation styles simply skip these records.
pub fn write_step_with_color(shape: &TopoShape, color: (f64, f64, f64)) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    let rep = ctx
        .write_shape_named("Shape", shape)
        .ok_or_else(|| "write_step_with_color: nothing to write".to_string())?;
    let color = ctx.w.emit(format!(
        "COLOUR_RGB('',{},{},{})",
        step_real(color.0),
        step_real(color.1),
        step_real(color.2)
    ));
    let fill = ctx.w.emit(format!("SURFACE_STYLE_FILL_AREA('',#{color})"));
    let usage = ctx.w.emit(format!("SURFACE_STYLE_USAGE('',#{fill})"));
    ctx.w.emit(format!("STYLED_ITEM('',(#{usage}),#{rep})"));
    Ok(ctx.finish())
}
