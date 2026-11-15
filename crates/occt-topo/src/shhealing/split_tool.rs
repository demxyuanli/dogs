//! `ShapeFix_SplitTool` (`ShapeFix_SplitTool.cxx`): edge cut and split.
//!
//! Ported:
//! - `CutEdge` (`ShapeFix_SplitTool.cxx:206-303`)
//! - `SplitEdge` single-param (`:46-145`) and two-param (`:149-202`)
//! - multi-vertex `SplitEdge` (`:306-579`)
//!
//! Distinct from `ShapeFix_IntersectionTool::SplitEdge`
//! (`intersection_tool/edge_split.rs`): that tool hard-codes
//! `SameParameter(false)` and owns its own wire/box bookkeeping; this module
//! matches `ShapeFix_SplitTool` (`FixSameParameter`, `tol2d` argument).

use super::prelude::*;

use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::shape_fix_compose_shell::ReShape;
use crate::shhealing::shape_analysis_curve::validate_range;
use crate::shhealing::transfer_params::TransferParametersProj;
use crate::shhealing::wire_fix::{
    copy_pcurves, copy_replace_vertices_with, first_vertex, fix_same_parameter, last_vertex,
    wire_insert_edge_before,
};
use crate::topo_tools::vertex_position;

/// `10. * Precision::PConfusion()`, the guard OCCT applies to both the
/// requested cut length and the edge's own span (`ShapeFix_SplitTool.cxx:216`,
/// `:220`, `:269`, `:273`).
fn ten_pconfusion() -> f64 {
    10.0 * PCONFUSION
}

/// `Geom2d_TrimmedCurve(Geom2d_Line)` test of `ShapeFix_SplitTool.cxx:232-235`.
fn is_trimmed_line(crv: &dyn Curve2d) -> bool {
    crv.trimmed_basis().map(|b| b.is_line()).unwrap_or(false)
}

/// `BRep_Builder::UpdateVertex(V, Tol)` (`BRep_Builder.cxx:1442-1452`).
fn update_vertex_tolerance(v: &Vertex, tol: f64) {
    v.set_tolerance(BRepTool::vertex_tolerance(v).max(tol));
}

/// `ShapeFix_SplitTool::CutEdge(edge, pend, cut, face, iscutline)`
/// (`ShapeFix_SplitTool.cxx:206-303`).
///
/// `pend` is the kept end of the current range and `cut` the parameter to cut
/// at; both are *pcurve* parameters of `face` when the pcurve is a trimmed
/// line, `[pend, cut]` is the sub-range otherwise. The edge is modified in
/// place (`BRep_Builder::Range` writes the `BRep_TEdge` of `edge`), and
/// `is_cut_line` reports the trimmed-line branch (`cxx:248`, `:258`).
pub fn cut_edge(edge: &Edge, pend: f64, cut: f64, face: &Face, is_cut_line: &mut bool) -> bool {
    // `cxx:214-217`.
    if (cut - pend).abs() < ten_pconfusion() {
        return false;
    }
    let range = (cut - pend).abs();
    let reg = GeometryRegistry::global();
    // `cxx:218`: `BRep_Tool::Range(edge, a, b)`, the edge's own 3D range.
    let (a, b) = reg.edge_parameters(&edge.0);
    *is_cut_line = false;
    // `cxx:220-223`.
    if range < ten_pconfusion() {
        return false;
    }

    // `cxx:226-265`: with `!SameParameter` the pcurve drives the cut and only
    // a trimmed *line* pcurve is handled; any other pcurve falls through to
    // `return true` at `cxx:265` with the range already written at `cxx:240`.
    if !reg.same_parameter(&edge.0) {
        if let Some((crv, fp, lp)) = curve_on_surface_oriented(edge, face, false) {
            if is_trimmed_line(crv.as_ref()) {
                // `cxx:240`: `B.Range(edge, min(pend,cut), max(pend,cut))` with
                // `Only3d = false`, i.e. *every* representation - the 3D curve
                // and the pcurve - gets the 2D cut interval.
                reg.set_ranges_all(&edge.0, pend.min(cut), pend.max(cut));
                if (pend - lp).abs() < PCONFUSION {
                    // `cxx:241-249`: cut from the beginning.
                    let cut3d = (cut - fp) * (b - a) / (lp - fp);
                    if cut3d <= PCONFUSION {
                        return false;
                    }
                    reg.set_edge_range(&edge.0, a + cut3d, b);
                    *is_cut_line = true;
                } else if (pend - fp).abs() < PCONFUSION {
                    // `cxx:250-259`: cut from the end.
                    let cut3d = (lp - cut) * (b - a) / (lp - fp);
                    if cut3d <= PCONFUSION {
                        return false;
                    }
                    reg.set_edge_range(&edge.0, a, b - cut3d);
                    *is_cut_line = true;
                }
            }
        }
        return true;
    }

    // `cxx:267-277`: the det-study guard and the re-read of the 3D range.
    if ((a - b).abs() - range).abs() < PCONFUSION {
        return false;
    }
    if range < ten_pconfusion() {
        return false;
    }
    let curve = reg.edge_curve(&edge.0);
    let a = pend.min(cut);
    let b = pend.max(cut);
    let (mut na, mut nb) = (a, b);
    // `cxx:283-298`. `ValidateRange` may `Reverse()` the handle (`cxx:704-705`,
    // `cxx:721-722`); CutEdge's `min`/`max` keeps `na <= nb`, so that arm is
    // not reached here. A `clone_dyn` still supplies the `&mut dyn Curve` the
    // TRUE signature needs.
    let fixed = curve.as_ref().is_some_and(|c| {
        if reg.is_degenerated_edge(&edge.0) {
            return false;
        }
        let mut owned = c.clone_dyn();
        validate_range(owned.as_mut(), &mut na, &mut nb, PCONFUSION) && (na != a || nb != b)
    });
    if fixed {
        reg.set_edge_range(&edge.0, na, nb);
        let face_key = GeometryRegistry::shape_key(&face.0);
        // `cxx:288-291`: `ShapeAnalysis_Edge::HasPCurve(edge, face)`.
        if !reg.edge_pcurves(&edge.0, face_key).is_empty() {
            reg.set_same_range(&edge.0, false);
        }
        // `cxx:294`: `ShapeFix_Edge::FixSameParameter(edge)`. OCCT walks every
        // face of `edge` (`ShapeFix_Edge.cxx:324-336`); the port holds only the
        // calling face here, so the fix runs on that one.
        fix_same_parameter(edge, face);
    } else {
        // `cxx:298`: `B.Range(edge, a, b, false)`, all representations.
        reg.set_ranges_all(&edge.0, a, b);
    }
    true
}

/// `ShapeFix_SplitTool::SplitEdge(edge, param, vert, face, newE1, newE2, tol3d, tol2d)`
/// (`ShapeFix_SplitTool.cxx:46-145`).
#[allow(clippy::too_many_arguments)]
pub fn split_edge(
    edge: &Edge,
    param: f64,
    vert: &Vertex,
    face: &Face,
    tol3d: f64,
    tol2d: f64,
) -> Option<(Edge, Edge)> {
    // `cxx:55-62`.
    let (c2d, a, b) = curve_on_surface_oriented(edge, face, true)?;
    if (a - param).abs() < tol2d || (b - param).abs() < tol2d {
        return None;
    }

    // `cxx:63-96`: distance between edge and new vertex.
    let p1 = if BRepTool::same_parameter(edge) {
        let c3d = BRepTool::edge_curve_world(edge)?;
        c3d.d0(param)
    } else {
        let surf = BRepTool::face_surface_world(face)?;
        let p2d = c2d.d0(param);
        surf.d0(p2d.x(), p2d.y())
    };
    let p2 = vertex_position(vert);
    if p1.distance(&p2) > tol3d {
        // `cxx:91-96`: keep going after widening the tolerance.
        update_vertex_tolerance(vert, p1.distance(&p2));
    }

    // `cxx:98-112`.
    let mut transfer = TransferParametersProj::new();
    transfer.set_max_tolerance(tol3d);
    transfer.init(edge, Some(face));
    let (first, last) = if a < b { (a, b) } else { (b, a) };

    // `cxx:114-142`.
    let orient = edge.0.orientation();
    let mut we = edge.clone();
    we.0.set_orientation(Orientation::Forward);

    let vert_rev = Vertex(vert.0.oriented(Orientation::Reversed));
    let fv = first_vertex(&we)?;
    let mut new_e1 = copy_replace_vertices_with(&we, Some(&fv), Some(&vert_rev));
    copy_pcurves(&new_e1, &we);
    transfer.transfer_range(&mut new_e1, first, param, true);
    let reg = GeometryRegistry::global();
    reg.set_same_range(&new_e1.0, false);
    fix_same_parameter(&new_e1, face);

    let vert_fwd = Vertex(vert.0.oriented(Orientation::Forward));
    let lv = last_vertex(&we)?;
    let mut new_e2 = copy_replace_vertices_with(&we, Some(&vert_fwd), Some(&lv));
    copy_pcurves(&new_e2, &we);
    transfer.transfer_range(&mut new_e2, param, last, true);
    reg.set_same_range(&new_e2.0, false);
    fix_same_parameter(&new_e2, face);

    new_e1.0.set_orientation(orient);
    new_e2.0.set_orientation(orient);
    if orient == Orientation::Reversed {
        std::mem::swap(&mut new_e1, &mut new_e2);
    }
    Some((new_e1, new_e2))
}

/// `ShapeFix_SplitTool::SplitEdge(edge, param1, param2, vert, ...)`
/// (`ShapeFix_SplitTool.cxx:149-202`): split at mid-param then `CutEdge` the
/// discarded segment from each half.
#[allow(clippy::too_many_arguments)]
pub fn split_edge_two_params(
    edge: &Edge,
    param1: f64,
    param2: f64,
    vert: &Vertex,
    face: &Face,
    tol3d: f64,
    tol2d: f64,
) -> Option<(Edge, Edge)> {
    let param = (param1 + param2) / 2.0;
    let (new_e1, new_e2) = split_edge(edge, param, vert, face, tol3d, tol2d)?;
    let mut is_cut_line = false;
    if let Some((_crv1, fp1, lp1)) = curve_on_surface_oriented(&new_e1, face, false) {
        if let Some((_crv2, fp2, lp2)) = curve_on_surface_oriented(&new_e2, face, false) {
            if lp1 == param {
                if (lp1 - fp1) * (lp1 - param1) > 0.0 {
                    cut_edge(&new_e1, fp1, param1, face, &mut is_cut_line);
                    cut_edge(&new_e2, lp2, param2, face, &mut is_cut_line);
                } else {
                    cut_edge(&new_e1, fp1, param2, face, &mut is_cut_line);
                    cut_edge(&new_e2, lp2, param1, face, &mut is_cut_line);
                }
            } else if (fp1 - lp1) * (fp1 - param1) > 0.0 {
                cut_edge(&new_e1, lp1, param1, face, &mut is_cut_line);
                cut_edge(&new_e2, fp2, param2, face, &mut is_cut_line);
            } else {
                cut_edge(&new_e1, lp1, param2, face, &mut is_cut_line);
                cut_edge(&new_e2, fp2, param1, face, &mut is_cut_line);
            }
        }
    }
    Some((new_e1, new_e2))
}

/// Replace `old` by `keep` (or `keep.Reversed()`) matching orientation
/// (`ShapeFix_SplitTool.cxx:363-420` vertex Replace arms).
fn replace_vertex_keep_orientation(ctx: &mut dyn ReShape, old: &Vertex, keep: &Vertex) -> Vertex {
    if old.0.orientation() == keep.0.orientation() {
        ctx.replace(&old.0, &keep.0);
        keep.clone()
    } else {
        let rev = Vertex(keep.0.oriented(Orientation::Reversed));
        ctx.replace(&old.0, &rev.0);
        rev
    }
}

/// Multi-vertex `ShapeFix_SplitTool::SplitEdge` (`:306-579`).
///
/// Returns `(SeqE, aNum)` on success. `aNum` is the 1-based index in `SeqE`
/// of the piece that carries the `[fp, lp]` span (`cxx:423`, `:475`, `:527`,
/// `:558`).
#[allow(clippy::too_many_arguments)]
#[allow(unused_assignments)]
pub fn split_edge_multi(
    edge: &Edge,
    fp: f64,
    v1: &Vertex,
    lp: f64,
    v2: &Vertex,
    face: &Face,
    ctx: &mut dyn ReShape,
    tol3d: f64,
    tol2d: f64,
) -> Option<(Vec<Edge>, i32)> {
    // `cxx:318-321`.
    if (lp - fp).abs() < tol2d {
        return None;
    }
    let mut a_num = 0i32;
    let mut seq_e: Vec<Edge> = Vec::new();

    let (_c2d, a, b) = curve_on_surface_oriented(edge, face, true)?;
    let vf = first_vertex(edge)?;
    let vl = last_vertex(edge)?;
    let tol_vf = BRepTool::vertex_tolerance(&vf);
    let tol_vl = BRepTool::vertex_tolerance(&vl);
    let mut tol_v1 = BRepTool::vertex_tolerance(v1);
    let mut tol_v2 = BRepTool::vertex_tolerance(v2);
    let pvf = vertex_position(&vf);
    let pvl = vertex_position(&vl);
    let pv1 = vertex_position(v1);
    let pv2 = vertex_position(v2);

    let (par1, par2, is_reverse) = if (b - a) * (lp - fp) > 0.0 {
        (fp, lp, false)
    } else {
        (lp, fp, true)
    };

    // `cxx:354-424`: both ends already at the requested parameters.
    if (a - par1).abs() <= tol2d && (b - par2).abs() <= tol2d {
        let mut vf = vf.clone();
        let mut vl = vl.clone();
        if is_reverse {
            let newtol = tol_vf + pvf.distance(&pv2);
            if tol_v2 < newtol {
                update_vertex_tolerance(v2, newtol);
                tol_v2 = newtol;
            }
            vf = replace_vertex_keep_orientation(ctx, &vf, v2);
            let newtol = tol_vl + pvl.distance(&pv1);
            if tol_v1 < newtol {
                update_vertex_tolerance(v1, newtol);
                tol_v1 = newtol;
            }
            vl = replace_vertex_keep_orientation(ctx, &vl, v1);
            let _ = (vf, vl);
        } else {
            let newtol = tol_vf + pvf.distance(&pv1);
            if tol_v1 < newtol {
                update_vertex_tolerance(v1, newtol);
                tol_v1 = newtol;
            }
            vf = replace_vertex_keep_orientation(ctx, &vf, v1);
            let newtol = tol_vl + pvl.distance(&pv2);
            if tol_v2 < newtol {
                update_vertex_tolerance(v2, newtol);
                tol_v2 = newtol;
            }
            vl = replace_vertex_keep_orientation(ctx, &vl, v2);
            let _ = (vf, vl);
        }
        seq_e.push(edge.clone());
        a_num = 1;
    }

    // `cxx:426-476`: first end matches, last needs a split.
    if (a - par1).abs() <= tol2d && (b - par2).abs() > tol2d {
        let mut vf = vf.clone();
        let (new_e1, new_e2) = if is_reverse {
            let pair = split_edge(edge, par2, v1, face, tol3d, tol2d)?;
            let newtol = tol_vf + pvf.distance(&pv2);
            if tol_v2 < newtol {
                update_vertex_tolerance(v2, newtol);
            }
            vf = replace_vertex_keep_orientation(ctx, &vf, v2);
            let _ = vf;
            pair
        } else {
            let pair = split_edge(edge, par2, v2, face, tol3d, tol2d)?;
            let newtol = tol_vf + pvf.distance(&pv1);
            if tol_v1 < newtol {
                update_vertex_tolerance(v1, newtol);
            }
            vf = replace_vertex_keep_orientation(ctx, &vf, v1);
            let _ = vf;
            pair
        };
        seq_e.push(new_e1);
        seq_e.push(new_e2);
        a_num = 1;
    }

    // `cxx:478-528`: last end matches, first needs a split.
    if (a - par1).abs() > tol2d && (b - par2).abs() <= tol2d {
        let mut vl = vl.clone();
        let (new_e1, new_e2) = if is_reverse {
            let pair = split_edge(edge, par1, v2, face, tol3d, tol2d)?;
            let newtol = tol_vl + pvl.distance(&pv1);
            if tol_v1 < newtol {
                update_vertex_tolerance(v1, newtol);
            }
            vl = replace_vertex_keep_orientation(ctx, &vl, v1);
            let _ = vl;
            pair
        } else {
            let pair = split_edge(edge, par1, v1, face, tol3d, tol2d)?;
            let newtol = tol_vl + pvl.distance(&pv2);
            if tol_v2 < newtol {
                update_vertex_tolerance(v2, newtol);
            }
            vl = replace_vertex_keep_orientation(ctx, &vl, v2);
            let _ = vl;
            pair
        };
        seq_e.push(new_e1);
        seq_e.push(new_e2);
        a_num = 2;
    }

    // `cxx:530-559`: both ends interior — two successive splits.
    if (a - par1).abs() > tol2d && (b - par2).abs() > tol2d {
        let (new_e1, new_e2, new_e3, new_e4) = if is_reverse {
            let (e1, e2) = split_edge(edge, par1, v2, face, tol3d, tol2d)?;
            let (e3, e4) = split_edge(&e2, par2, v1, face, tol3d, tol2d)?;
            (e1, e2, e3, e4)
        } else {
            let (e1, e2) = split_edge(edge, par1, v1, face, tol3d, tol2d)?;
            let (e3, e4) = split_edge(&e2, par2, v2, face, tol3d, tol2d)?;
            (e1, e2, e3, e4)
        };
        let _ = new_e2;
        seq_e.push(new_e1);
        seq_e.push(new_e3);
        seq_e.push(new_e4);
        a_num = 2;
    }

    if a_num == 0 {
        return None;
    }

    // `cxx:566-576`: Context Replace with a wire of SeqE.
    let mut wd = Wire::new();
    for e in &seq_e {
        wire_insert_edge_before(&mut wd, 0, e);
    }
    wd.0.set_orientation(Orientation::Forward);
    ctx.replace(&edge.0, &wd.0);
    Some((seq_e, a_num))
}
