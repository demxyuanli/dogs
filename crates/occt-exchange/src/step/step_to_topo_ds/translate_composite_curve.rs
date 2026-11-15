//! `StepToTopoDS_TranslateCompositeCurve`
//! (`StepToTopoDS_TranslateCompositeCurve.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::{Precision, CONFUSION};
use occt_geom::Surface;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Edge, TopoShape, Wire};
use occt_topo::shhealing::{fix_connected_all, fix_reorder_wire_3d};
use occt_topo::topo_tools::edges_of_wire;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{CompositeCurve, StepGeomHandle};
use crate::step::step_to_geom::{make_curve, CurveInput};

/// Result of `TranslateCompositeCurve::Init`.
#[derive(Debug, Clone)]
pub struct TranslateCompositeCurveResult {
    pub wire: Wire,
    pub infinite_segment: bool,
}

/// `StepToTopoDS_TranslateCompositeCurve::Init` without TransientProcess /
/// surface-pcurve mode (`cxx:86-319`, SurfMode=false arm).
///
/// Builds a wire from each segment's 3d parent via typed `MakeCurve`, applies
/// `SameSense` reverse, then `FixReorder` + `FixConnected`. Nested
/// `COMPOSITE_CURVE` parents recurse. SurfaceCurve peels to `curve_3d`.
///
/// Pcurve-only / SurfMode associated-geometry arms (`cxx:165-280`) stay
/// UNPORTED when no Geom surface is supplied.
pub fn translate_composite_curve(
    cc: &CompositeCurve,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    warnings: &mut Vec<String>,
) -> Option<TranslateCompositeCurveResult> {
    translate_composite_curve_on_surface(cc, typed, factors, None, None, warnings)
}

/// Full Init with optional STEP surface + Geom surface for pcurve mode
/// (`cxx:86-319`). When both surfaces are `Some`, SurfMode is true; pcurve
/// attach remains UNPORTED (requires `MakePCurve`).
pub fn translate_composite_curve_on_surface(
    cc: &CompositeCurve,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    step_surface: Option<&StepGeomHandle>,
    geom_surface: Option<&Arc<dyn Surface>>,
    warnings: &mut Vec<String>,
) -> Option<TranslateCompositeCurveResult> {
    let _surf_mode = step_surface.is_some() && geom_surface.is_some();
    let mut edges: Vec<Edge> = Vec::new();
    let mut infinite_segment = false;
    let mut is_closed = false;
    let self_id = cc.entity_id;

    for seg in &cc.segments {
        is_closed = seg.continuous_transition;
        let parent = &*seg.parent_curve;

        // Nested composite_curve (`cxx:132-159`).
        if let Some(nested) = parent.as_composite_curve() {
            if nested.entity_id == self_id {
                warnings.push("Cyclic reference; segment dropped".into());
                continue;
            }
            if let Some(sub) = translate_composite_curve_on_surface(
                nested,
                typed,
                factors,
                step_surface,
                geom_surface,
                warnings,
            ) {
                infinite_segment |= sub.infinite_segment;
                let sub_edges = edges_of_wire(&sub.wire);
                if seg.same_sense {
                    edges.extend(sub_edges);
                } else {
                    // Reverse each edge and insert at front of this block
                    // (`cxx:151-156`: reverse + Add at nb).
                    let mut reversed: Vec<Edge> = sub_edges
                        .into_iter()
                        .map(|mut e| {
                            e.0.reverse();
                            e
                        })
                        .collect();
                    reversed.reverse();
                    let insert_at = edges.len();
                    for (i, e) in reversed.into_iter().enumerate() {
                        edges.insert(insert_at + i, e);
                    }
                }
            }
            continue;
        }

        // SurfaceCurve → curve_3d (`cxx:168-171`). Pcurve selection UNPORTED.
        let curve_handle = if let Some(sc) = parent.as_surface_curve() {
            &*sc.curve_3d
        } else {
            parent
        };

        let Some(input) = CurveInput::from_handle(curve_handle) else {
            warnings.push("Curve can not be translated".into());
            continue;
        };
        let Some(c3d) = make_curve(&input, factors) else {
            warnings.push("Curve can not be translated".into());
            continue;
        };
        let first = c3d.first_parameter();
        let last = c3d.last_parameter();
        if Precision::is_infinite(first) || Precision::is_infinite(last) {
            infinite_segment = true;
            warnings.push("Segment with infinite parameters".into());
        }
        let mut edge = TopoBuilder::new().make_edge(c3d, first, last);
        if !seg.same_sense {
            edge.0.reverse();
        }
        edges.push(edge);
    }

    if edges.is_empty() {
        warnings.push("Translation gives no result".into());
        return None;
    }

    let b = TopoBuilder::new();
    let mut wire = b.make_wire(&edges);
    let _ = fix_reorder_wire_3d(&wire);
    let _ = fix_connected_all(&mut wire, CONFUSION, CONFUSION);
    let _ = is_closed;
    Some(TranslateCompositeCurveResult {
        wire,
        infinite_segment,
    })
}

/// GeometricSet CompositeCurve arm (`Builder.cxx:744-771`): wire when finite,
/// compound of edges when any segment is infinite.
pub fn translate_composite_curve_for_geometric_set(
    eid: usize,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    warnings: &mut Vec<String>,
) -> Option<TopoShape> {
    let h = typed.get(&eid)?;
    let cc = h.as_composite_curve()?;
    let result = translate_composite_curve(cc, typed, factors, warnings)?;
    if result.infinite_segment {
        // `cxx:761-766`: infinite → compound of wire edges.
        let edges = edges_of_wire(&result.wire);
        let shapes: Vec<TopoShape> = edges.into_iter().map(|e| e.0).collect();
        if shapes.is_empty() {
            return None;
        }
        return Some(TopoBuilder::new().make_compound_of(&shapes).0);
    }
    Some(result.wire.0)
}
