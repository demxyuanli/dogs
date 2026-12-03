//! Split of the former single-file `pcurve_ranges` module. Each file carries
//! one OCCT responsibility:
//!
//! * `range_tag.rs`    - `OCC_PCRANGE_TAG` debug probe.
//! * `conic.rs`        - `Adaptor3d_CurveOnSurface::EvalKPart` conical cases.
//! * `projection.rs`   - `ShapeAnalysis_Curve::Project*` replicas.
//! * `param2d.rs`      - `ShapeFix_EdgeProjAux::UpdateParam2d` and the 2d
//!                       periodicity / closed queries.
//! * `init2d.rs`       - `ShapeFix_EdgeProjAux::Init2d` and the temporary edge.
//! * `pcurve_check.rs` - `XSAlgo_ShapeProcessor::CheckPCurve`.

use super::prelude::*;
use super::*;

mod conic;
mod init2d;
mod param2d;
mod pcurve_check;
mod projection;
mod range_tag;

use conic::*;
use init2d::*;
use param2d::*;
use projection::*;

pub(crate) use pcurve_check::edge_pcurve_check;
pub(crate) use range_tag::tag_rep_range_shift;
pub(super) use conic::reversed_parameter;
pub use pcurve_check::dump_pcchk_time;


use occt_core::elib::{clib, slib};
use occt_core::gp::{GpCirc, GpPnt};
use occt_core::precision::{ANGULAR, CONFUSION, PCONFUSION, Precision};
use occt_geom::Surface;
use occt_geom::curve::Curve;
use occt_geom2d::curve::Curve2d;


use crate::boptools_2d::{curve_on_surface_oriented, replace_pcurve};
use crate::brep_surface::SurfaceKind;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::pcurve_full::classify_surface_kind;
use crate::topo_tools::{edge_vertices, edges_of_wire, is_same};

/// When the 3D range is a proper subset of the pcurve geometry domain, set
/// the COS representation back to that domain so `FixEdgeCurves` sees
/// `First != fp2d` and `TempSameRange` remaps (`ShapeFix_Wire.cxx:967-971`).
pub fn restore_pcurve_geom_range(wire: &Wire, face: &Face) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    for e in edges_of_wire(wire) {
        let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) else {
            continue;
        };
        if pc.is_periodic() {
            continue;
        }
        let (cf, cl) = (pc.first_parameter(), pc.last_parameter());
        if !cf.is_finite() || !cl.is_finite() {
            continue;
        }
        let (first, last) = BRepTool::edge_parameters(&e);
        if !first.is_finite() || !last.is_finite() {
            continue;
        }
        if first + PCONFUSION < cf || last > cl + PCONFUSION {
            continue;
        }
        if (first - cf).abs() <= PCONFUSION && (last - cl).abs() <= PCONFUSION {
            continue;
        }
        if last - first <= PCONFUSION {
            continue;
        }
        reg.set_pcurve_range(&e.0, face_key, cf, cl);
    }
}

/// `TranslateEdgeLoop.cxx:844-868`: `ShapeFix_EdgeProjAux::Compute` then
/// `B.Range(edge, face, First, Last)` or `RemovePCurve`.
pub fn project_wire_pcurve_ranges(wire: &Wire, face: &Face, preci: f64) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    // `TranslateEdgeLoop.cxx:844`: EdgeProjAux runs only when
    // `!aTool.ComputePCurve()`. That flag becomes true if any loop edge
    // lacked a STEP pcurve (`cxx:570/590/670/681`).
    //
    // The order relative to `CheckPCurves` matters: `cxx:844-868` writes the
    // projected window into the pcurve range *before* `cxx:875`'s
    // `XSAlgo_ShapeProcessor::CheckPCurve` runs. See
    // `step/read_topology/translate_face.rs::resolve_face`.
    if edges_of_wire(wire)
        .iter()
        .any(|e| curve_on_surface_oriented(e, face, false).is_none())
    {
        return;
    }
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    for e in edges_of_wire(wire) {
        match edge_proj_aux_compute(&e, face, preci) {
            Some((first, last, need_rev)) if (first - last).abs() >= PCONFUSION => {
                // `TranslateEdgeLoop.cxx:853-859`: whenever `IsFirstDone` and
                // `IsLastDone` and the window is non-degenerate, the loop
                // writes `B.Range(edge, Face, FirstParam, LastParam)` — the
                // pcurve range only (`BRep_Builder.hxx:311-315`); the 3d range
                // of the edge is untouched. The window is written verbatim
                // even when it sits a whole period away from the 3d range
                // (Torus V-seam: Init2d `(-pi,pi)` vs 3d `(pi,3pi)`): OCCT does
                // the same, and the resulting counts match `data/occ-torus.obj`
                // exactly (1369/2592), plus linkrods 3474/5025 vs occ 3494/5078
                // (was 4313/6386 before this write) and Shape-2 3091/4764 vs occ
                // 3098/4778 (was 2815/4034).
                //
                // `ShapeFix_EdgeProjAux.cxx:455-457` and `UpdateParam2d`'s
                // `ReversedParameter` arm (`cxx:679-683`) reverse the shared
                // pcurve handle in place (`theCurve2d->Reverse()`), so every
                // later consumer sees the reversed curve: `CheckPCurve`'s
                // `TempSameRange` then shifts it by a whole period against the
                // 3d range and reports the deviation that triggers
                // `FixAddPCurve` (`XSAlgo_ShapeProcessor.cxx:449`). Without the
                // reverse the same chain sees a same-sense line, the deviation
                // stays at 1e-7 and the reproject arm never fires (top.step
                // Face 321: OCCT ends with V = 1.5707963267948823 from
                // `FixAddPCurve`, the unreversed line keeps V = pi/2 and moves
                // the face V-min across the pi/2 octant).
                if need_rev && !crate::debug_flags::pcrev_skip() {
                    if crate::debug_flags::pcrev() {
                        if let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) {
                            eprintln!(
                                "PCREV edge={:p} id={} lin={} circ={} bsp={} cf={cf:.9} cl={cl:.9} -> ({first:.9},{last:.9})",
                                std::sync::Arc::as_ptr(&e.0.tshape),
                                e.0.tshape.read().unwrap().id,
                                pc.is_geom2d_line(),
                                pc.is_geom2d_circle(),
                                pc.is_bspline2d(),
                                cf = pc.first_parameter(),
                                cl = pc.last_parameter(),
                            );
                        }
                    }
                    if let Some((pc, _, _)) = curve_on_surface_oriented(&e, face, false) {
                        crate::boptools_2d::replace_pcurve(
                            &e,
                            face,
                            std::sync::Arc::from(pc.reversed()),
                        );
                    }
                }
                reg.set_pcurve_range(&e.0, face_key, first, last);
            }
            Some(_) => {}
            None => {
                let has_pc = curve_on_surface_oriented(&e, face, false).is_some();
                if has_pc {
                    reg.remove_pcurves_on_surface(&e.0, &face.0);
                }
            }
        }
    }
}

/// `TranslateEdgeLoop.cxx:175` `XSAlgo_ShapeProcessor::CheckPCurve` per edge.
pub fn check_pcurves_xsalgo(wire: &Wire, face: &Face, preci: f64) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
        return;
    }
    let edges = edges_of_wire(wire);
    let seams = super::wire_fix::seam_flags(&edges);
    for (i, e) in edges.iter().enumerate() {
        let _ = edge_pcurve_check(e, face, preci, seams[i]);
    }
}

/// `ShapeFix_EdgeProjAux::Compute` (`cxx:76-103`) via `Init2d`.
pub fn edge_proj_aux_params(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64)> {
    let (u1, u2, _) = edge_proj_aux_compute(edge, face, preci)?;
    Some((u1, u2))
}

/// Returns `(first, last, need_reverse)`. Reverse is not applied here; the
/// caller applies `replace_pcurve` only when accepting the Init2d window.
fn edge_proj_aux_compute(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    edge_proj_aux_compute_inner(edge, face, preci)
}

fn edge_proj_aux_compute_inner(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    let (u1, u2, need_rev) = init2d(edge, face, preci)?;
    if u1 >= u2 {
        Some((u2, u1, need_rev))
    } else {
        Some((u1, u2, need_rev))
    }
}
