//! `StepToTopoDS_TranslateCompositeCurve`
//! (`StepToTopoDS_TranslateCompositeCurve.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::{Precision, CONFUSION};
use occt_geom::curve_on_surface::CurveOnSurface;
use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Edge, TopoShape, Wire};
use occt_topo::meshing::wire_order::WireOrderStatus;
use occt_topo::shhealing::{fix_connected_all_in_context, fix_reorder_wire_3d_closed};
use occt_topo::topo_tools::edges_of_wire;
use occt_topo::tgeometry::GeometryRegistry;

use crate::if_select::interface::Static;
use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{CompositeCurve, Pcurve, StepGeomHandle};
use crate::step::step_to_geom::{make_curve, CurveInput};
use crate::step::transfer::Record;

use super::make_pcurve::make_pcurve;

/// Result of `TranslateCompositeCurve::Init`.
#[derive(Debug, Clone)]
pub struct TranslateCompositeCurveResult {
    pub wire: Wire,
    pub infinite_segment: bool,
}

/// `StepToTopoDS_TranslateCompositeCurve::Init` without TransientProcess /
/// surface-pcurve mode (`cxx:86-319`, SurfMode=false arm).
pub fn translate_composite_curve(
    cc: &CompositeCurve,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    warnings: &mut Vec<String>,
) -> Option<TranslateCompositeCurveResult> {
    translate_composite_curve_on_surface(cc, typed, factors, None, None, None, None, warnings)
}

/// Full Init with optional STEP surface + Geom surface for pcurve mode
/// (`cxx:86-319`).
///
/// When both surfaces are `Some`, SurfMode is true unless
/// `read_surface_curve_mode == -3` (`cxx:104-111`). Pcurve selection +
/// `MakePCurve` (`cxx:165-280`) run when `records` is supplied.
pub fn translate_composite_curve_on_surface(
    cc: &CompositeCurve,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    step_surface: Option<&StepGeomHandle>,
    geom_surface: Option<&Arc<dyn Surface>>,
    records: Option<&HashMap<usize, Record>>,
    read_surface_curve_mode: Option<i32>,
    warnings: &mut Vec<String>,
) -> Option<TranslateCompositeCurveResult> {
    let mut surf_mode = step_surface.is_some() && geom_surface.is_some();
    // `cxx:104-111`: ReadSurfaceCurveMode == -3 forces 3d-only (SurfMode off).
    if surf_mode {
        let mode = read_surface_curve_mode
            .unwrap_or_else(|| Static::ival("read.surfacecurve.mode"));
        if mode == -3 {
            surf_mode = false;
        }
    }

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
                records,
                read_surface_curve_mode,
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

        // Detect pcurve and 3d curve (`cxx:165-198`).
        let (curve_3d, pcurve): (Option<&StepGeomHandle>, Option<&Pcurve>) =
            select_segment_curves(parent, surf_mode, step_surface, seg.same_sense, typed);

        // Prepare edge (`cxx:200-280`).
        let mut edge: Option<Edge> = None;

        // Translate 3d curve (`cxx:204-234`).
        if let Some(crv) = curve_3d {
            if let Some(input) = CurveInput::from_handle(crv) {
                if let Some(c3d) = make_curve(&input, factors) {
                    let first = c3d.first_parameter();
                    let last = c3d.last_parameter();
                    if Precision::is_infinite(first) || Precision::is_infinite(last) {
                        infinite_segment = true;
                        warnings.push("Segment with infinite parameters".into());
                    }
                    edge = Some(TopoBuilder::new().make_edge(c3d, first, last));
                }
            }
        }

        // Translate pcurve (`cxx:237-280`).
        if let (Some(pc), Some(surf), Some(recs)) = (pcurve, geom_surface, records) {
            if let Some(c2d) = make_pcurve(pc, surf, factors, recs) {
                match edge.as_mut() {
                    None => {
                        // Pcurve-only edge (`cxx:246-257`).
                        let first = c2d.first_parameter();
                        let last = c2d.last_parameter();
                        if Precision::is_infinite(first) || Precision::is_infinite(last) {
                            infinite_segment = true;
                            warnings.push("Segment with infinite parameters".into());
                        }
                        edge = Some(make_edge_from_pcurve(c2d, surf, first, last));
                    }
                    Some(e) => {
                        // Attach pcurve to existing 3d edge (`cxx:262-267`).
                        attach_pcurve_to_edge(e, c2d, surf);
                    }
                }
            }
        }

        let Some(mut edge) = edge else {
            warnings.push("Curve can not be translated".into());
            continue;
        };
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
    // `cxx:300-310`: `ClosedWireMode() = isClosed` then `FixReorder()`.
    // `isClosed` is the last segment's `ContinuousTransition` (`cxx:124`).
    // WireOrder::Perform's `closed` flag only seeds the end-gap; the reorder
    // itself is unchanged. StatusReorder(DONE) -> disordered warning.
    let (_reorder_ok, reorder_st) = fix_reorder_wire_3d_closed(&wire, is_closed);
    if reorder_st != WireOrderStatus::Same {
        warnings.push("Segments were disordered; fixed".into());
    }
    // `cxx:311-315`: `FixConnected(preci)` with Root `Precision()` (Actor /
    // Builder precision, not `Precision::Confusion()`).
    let preci = {
        let v = Static::rval("read.precision.val");
        if v > 0.0 {
            v
        } else {
            CONFUSION
        }
    };
    let connected = fix_connected_all_in_context(&mut wire, None, preci, preci, is_closed);
    // `StatusConnected(ShapeExtend_FAIL)` (`cxx:312-315`).
    if connected.fail {
        warnings.push("Segments are not connected".into());
    }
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

/// `cxx:165-198`: peel SurfaceCurve / direct Pcurve and select associated
/// geometry when SurfMode is on.
fn select_segment_curves<'a>(
    parent: &'a StepGeomHandle,
    surf_mode: bool,
    step_surface: Option<&StepGeomHandle>,
    same_sense: bool,
    typed: &'a HashMap<usize, Arc<StepGeomHandle>>,
) -> (Option<&'a StepGeomHandle>, Option<&'a Pcurve>) {
    // Direct Pcurve parent (`cxx:165-166`, `:191-198`).
    if let Some(pc) = parent.as_pcurve() {
        let keep = surf_mode
            && step_surface.is_some_and(|s| std::ptr::eq(pc.basis_surface.as_ref(), s));
        return (None, if keep { Some(pc.as_ref()) } else { None });
    }

    // SurfaceCurve (`cxx:168-189`).
    if let Some(sc) = parent.as_surface_curve() {
        let curve_3d = Some(sc.curve_3d.as_ref());
        let mut pcurve: Option<&Pcurve> = None;
        if surf_mode {
            if let Some(s) = step_surface {
                for &assoc_id in &sc.associated_geometry {
                    let Some(h) = typed.get(&assoc_id) else {
                        continue;
                    };
                    let Some(pc) = h.as_pcurve() else {
                        continue;
                    };
                    if !std::ptr::eq(pc.basis_surface.as_ref(), s) {
                        continue;
                    }
                    pcurve = Some(pc.as_ref());
                    // SameSense → first match; else keep walking for last match
                    // (`cxx:183-186`).
                    if same_sense {
                        break;
                    }
                }
            }
        }
        return (curve_3d, pcurve);
    }

    (Some(parent), None)
}

/// `BRepBuilderAPI_MakeEdge(c2d, Surf, first, last)` (`cxx:248`).
fn make_edge_from_pcurve(
    c2d: Arc<dyn Curve2d>,
    surf: &Arc<dyn Surface>,
    first: f64,
    last: f64,
) -> Edge {
    let cos: Arc<dyn occt_geom::curve::Curve> =
        Arc::new(CurveOnSurface::new(c2d.clone(), surf.clone()));
    let edge = TopoBuilder::new().make_edge(cos, first, last);
    let reg = GeometryRegistry::global();
    reg.update_edge_pcurve_on_surface(&edge.0, surf, Some(c2d), 0.0);
    reg.set_pcurve_range_on_surface(&edge.0, surf, first, last);
    edge
}

/// `B.UpdateEdge` + `B.Range` + `SameRange/SameParameter=false` (`cxx:262-267`).
fn attach_pcurve_to_edge(edge: &Edge, c2d: Arc<dyn Curve2d>, surf: &Arc<dyn Surface>) {
    let first = c2d.first_parameter();
    let last = c2d.last_parameter();
    let reg = GeometryRegistry::global();
    reg.update_edge_pcurve_on_surface(&edge.0, surf, Some(c2d), 0.0);
    reg.set_pcurve_range_on_surface(&edge.0, surf, first, last);
    reg.set_same_range(&edge.0, false);
    reg.set_same_parameter(&edge.0, false);
}
