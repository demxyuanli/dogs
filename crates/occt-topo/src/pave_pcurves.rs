//! `BOPAlgo_PaveFiller::MakePCurves`, `UpdateVertices`, `Prepare`
//! (`BOPAlgo_PaveFiller_7.cxx:589/808/850`).
//!
//! Common-block IN/ON edges get a p-curve on each FaceInfo face. ON edges
//! that already carry a p-curve are skipped; otherwise a sibling common-block
//! member that already has a p-curve supplies the 2D geometry. Section edges
//! of F/F interferences are then updated (vertices compared 3D vs 2D).
//! `Prepare` builds missing p-curves of edges on planar faces unless
//! non-destructive mode is on.
//! T-97: items below are faithful ports of the named OCCT source, but their
//! OCCT-side consumers are not all ported yet, so parts are not called from this
//! crate. The `dead_code` allowance is deliberate: **pending wiring**, not dead
//! code. Do not delete them to silence warnings (see
//! specs/_a3n00_gap_analysis.md §9.309/§9.310); wire the consumer instead.
#![allow(dead_code)]

use std::collections::HashSet;
use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;

use crate::abs::{Orientation, ShapeType};
use crate::algo_tools::D_TOLERANCE;
use crate::algo_tools::AlgoTools;
use crate::boptools_2d::{
    attach_existing_pcurve, build_pcurve_for_edge_on_face, has_curve_on_surface,
};
use crate::boptools_attach_pcurve::attach_existing_pcurve_edges;
use crate::brep_surface::face_is_plane_type;
use crate::brep_tool::BRepTool;
use crate::iterator::ShapeIterator;
use crate::pave_blocks::PaveFillerLike;
use crate::pave_filler::PaveFiller;
use crate::pave_intersect::collect_pairs_with;
use crate::pcurve_full;
use crate::shape::{Edge, Face, TopoShape, Vertex};

use crate::topo_tools::edge_vertices;

/// `UpdateVertices` (`BOPAlgo_PaveFiller_7.cxx:808`).
pub fn update_vertices_pcurve(e: &Edge, f: &Face) {
    let mut ef = e.clone();
    ef.0.set_orientation(Orientation::Forward);
    let (v1, v2) = edge_vertices(&ef);
    let verts = [v1, v2];
    let Some(s) = BRepTool::face_surface(f) else {
        return;
    };
    let Some(c3d) = BRepTool::edge_curve(&ef) else {
        return;
    };
    let Some(c2d) = crate::boptools_2d::curve_on_surface(&ef, f) else {
        return;
    };
    let (t0, t1) = BRepTool::edge_parameters(&ef);
    let params = [t0, t1];
    for j in 0..2 {
        let Some(ref v) = verts[j] else {
            continue;
        };
        let tol_v2 = {
            let t = BRepTool::vertex_tolerance(v);
            t * t
        };
        let p3d = c3d.d0(params[j]);
        let p2d = c2d.d0(params[j]);
        let p3dx = s.d0(p2d.x(), p2d.y());
        let d2 = p3d.square_distance(&p3dx);
        if d2 > tol_v2 {
            let d = d2.sqrt();
            v.set_tolerance(d + D_TOLERANCE);
        }
    }
}

/// `BOPAlgo_MPC::Perform` periodic branch (`BOPAlgo_PaveFiller_7.cxx:263-282`):
/// the edge already carries a p-curve, but on a U- or V-periodic surface the
/// stored 2D curve is re-shifted by whole periods so that its point at the
/// middle of the edge's own range on that face (`BRep_Tool::CurveOnSurface
/// (aE, aF, f, l)` — the pave block sub-range, not the parent curve's) lands
/// inside the face UV box (`BOPTools_AlgoTools2D::AdjustPCurveOnSurf`). The
/// shifted curve is written back (`BRep_Builder::UpdateEdge`); a no-op shift
/// leaves the stored representation untouched (`myNewC2d.Nullify()`).
fn adjust_existing_pcurve(edge: &Edge, face: &Face) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    if !surf.is_u_periodic() && !surf.is_v_periodic() {
        return;
    }
    let Some((pc, first, last)) = crate::boptools_2d::curve_on_surface_range(edge, face) else {
        return;
    };
    let face_tol = BRepTool::face_tolerance(face);
    let Ok(adj) =
        crate::algo_tools::AlgoTools2D::adjust_pcurve_on_surf(&pc, face, first, last, face_tol)
    else {
        return;
    };
    let mid = 0.5 * (first + last);
    if pc.d0(mid) == adj.d0(mid) {
        return;
    }
    let key = crate::tgeometry::GeometryRegistry::shape_key(&face.0);
    crate::tgeometry::GeometryRegistry::global().set_edge_pcurve(&edge.0, key, adj);
}

fn build_or_warn(f: &mut PaveFiller, edge: &Edge, face: &Face, n_e: usize, n_f: usize) {
    match build_pcurve_for_edge_on_face(edge, face) {
        Ok(_) => update_vertices_pcurve(edge, face),
        Err(e) => f.add_warning(format!(
            "make_pcurves: building p-curve failed for edge {n_e} on face {n_f}: {e}"
        )),
    }
}

/// `BOPAlgo_PaveFiller::MakePCurves`.
pub fn make_p_curves(f: &mut PaveFiller) -> Result<(), String> {
    if f.avoid_build_pcurve() {
        return Ok(());
    }
    let (on_s1, on_s2) = f.section_pcurve_on();
    if !on_s1 && !on_s2 {
        return Ok(());
    }
    let fi_pool = f.ds().face_info_pool().to_vec();
    for fi in &fi_pool {
        let n_f1 = fi.index();
        let Some(fs) = f.ds().shape(n_f1).cloned() else {
            continue;
        };
        let mut f1f = Face(fs);
        f1f.0.set_orientation(Orientation::Forward);
        for &(n_e, _, _) in fi.paves_in() {
            let Some(es) = f.ds().shape(n_e).cloned() else {
                continue;
            };
            build_or_warn(f, &Edge(es), &f1f, n_e, n_f1);
        }
        for &(n_e, t1, t2) in fi.paves_on() {
            let Some(es) = f.ds().shape(n_e).cloned() else {
                continue;
            };
            let e = Edge(es);
            if has_curve_on_surface(&e, &f1f) {
                continue;
            }
            // `BOPAlgo_PaveFiller_7.cxx:617-683` On arm + `BOPAlgo_MPC::Perform`
            // (`cxx:229-247`): sibling common-block member with a Cos supplies
            // `MakeSplitEdge` + `AttachExistingPCurve`; failure falls back to
            // `BuildPCurveForEdgeOnFace`.
            let mut attached = false;
            if let Some(pb) = f.ds().pave_blocks(n_e).iter().find(|p| {
                let (a, b) = p.range();
                (a - t1).abs() <= PCONFUSION && (b - t2).abs() <= PCONFUSION
            }) {
                if let Some(cb) = f.ds().common_block(pb) {
                    if cb.pave_blocks().len() >= 2 {
                        for pbx in cb.pave_blocks() {
                            if pb_same(pbx, pb) {
                                continue;
                            }
                            let n_ex = pbx.original_edge();
                            let Some(exs) = f.ds().shape(n_ex).cloned() else {
                                continue;
                            };
                            let a_ez = Edge(exs.oriented(Orientation::Forward));
                            if !has_curve_on_surface(&a_ez, &f1f) {
                                continue;
                            }
                            let (n_v1x, n_v2x) = pbx.indices();
                            let (a_t1x, a_t2x) = pbx.range();
                            let Some(v1s) = f.ds().shape(n_v1x).cloned() else {
                                continue;
                            };
                            let Some(v2s) = f.ds().shape(n_v2x).cloned() else {
                                continue;
                            };
                            let v1x = v1s.oriented(Orientation::Forward);
                            let v2x = v2s.oriented(Orientation::Reversed);
                            let Ok(a_spz) = AlgoTools::make_split_edge(
                                &a_ez,
                                Some(&v1x),
                                a_t1x,
                                Some(&v2x),
                                a_t2x,
                            ) else {
                                continue;
                            };
                            // Serial stand-in for `CopyEdge` + Attach +
                            // `UpdateEdge` (`cxx:236-247`, `:774-778`): Attach
                            // writes Cos onto `e` via `Transfert`.
                            if attach_existing_pcurve_edges(&a_spz, &e, &f1f, f.context()) == 0 {
                                attached = true;
                                break;
                            }
                        }
                    }
                }
            }
            if !attached {
                build_or_warn(f, &e, &f1f, n_e, n_f1);
            } else {
                update_vertices_pcurve(&e, &f1f);
            }
        }
    }

    let b_pc = [on_s1, on_s2];
    if b_pc[0] || b_pc[1] {
        let mut an_ef_pairs: HashSet<(usize, usize)> = HashSet::new();
        let ffs = f.ds().interf_ff().to_vec();
        for ff in ffs {
            if ff.curves().is_empty() {
                continue;
            }
            let (n_f0, n_f1) = ff.indices();
            let n_f = [n_f0, n_f1];
            let mut ff_val = [None, None];
            for m in 0..2 {
                if let Some(s) = f.ds().shape(n_f[m]).cloned() {
                    let mut face = Face(s);
                    face.0.set_orientation(Orientation::Forward);
                    ff_val[m] = Some(face);
                }
            }
            for nc in ff.curves() {
                for pb in nc.pave_blocks() {
                    let n_e = pb.edge();
                    let Some(es) = f.ds().shape(n_e).cloned() else {
                        continue;
                    };
                    let e = Edge(es);
                    for m in 0..2 {
                        if b_pc[m] && an_ef_pairs.insert((n_e, n_f[m])) {
                            if let Some(ref face) = ff_val[m] {
                                if has_curve_on_surface(&e, face) {
                                    adjust_existing_pcurve(&e, face);
                                    update_vertices_pcurve(&e, face);
                                } else {
                                    build_or_warn(f, &e, face, n_e, n_f[m]);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn pb_same(a: &crate::bopds::BopdsPaveBlock, b: &crate::bopds::BopdsPaveBlock) -> bool {
    crate::pave_ff_exist::pb_key(a) == crate::pave_ff_exist::pb_key(b)
}

/// `IsBasedOnPlane` (`BOPAlgo_PaveFiller_7.cxx:936`) — the face surface, or its
/// basis when trimmed, is a `Geom_Plane`. Equivalent to
/// [`face_is_plane_type`]: the C++ down-cast to `Geom_Plane` is exactly the
/// `GeomAbs_Plane` adaptor type.
pub fn is_based_on_plane(f: &Face) -> bool {
    face_is_plane_type(f)
}

/// `BOPAlgo_PaveFiller::Prepare`.
pub fn prepare_pcurves_on_planes(f: &mut PaveFiller) -> Result<(), String> {
    if f.non_destructive() {
        return Ok(());
    }
    let mut mf: Vec<TopoShape> = Vec::new();
    let mut seen: HashSet<usize> = HashSet::new();
    let types = [ShapeType::Vertex, ShapeType::Edge, ShapeType::Face];
    for t in types {
        for (_, n_f) in collect_pairs_with(f.ds(), t, ShapeType::Face, f.self_intersection_mode(), f.level_of_check()) {
            if !seen.insert(n_f) {
                continue;
            }
            let Some(fs) = f.ds().shape(n_f).cloned() else {
                continue;
            };
            let f_val = Face(fs.clone());
            if is_based_on_plane(&f_val) {
                mf.push(fs);
            }
        }
    }
    if mf.is_empty() {
        return Ok(());
    }
    for f_val in mf {
        let face = Face(f_val.clone());
        for sub in ShapeIterator::of_shape(&f_val) {
            if sub.shape_type() != ShapeType::Edge {
                continue;
            }
            let e_val = Edge(sub);
            if has_curve_on_surface(&e_val, &face) {
                continue;
            }
            match pcurve_full::make_pcurve_full(&e_val, &face) {
                Ok(pc) => {
                    let _ = attach_existing_pcurve(&e_val, &face, pc);
                }
                Err(e) => f.add_warning(format!("prepare: pcurve on plane failed: {e}")),
            }
        }
    }
    Ok(())
}

/// `BOPTools_AlgoTools2D::BuildPCurveForEdgeOnFace` wrapper used by MakePCurves.
pub fn ensure_pcurve(edge: &Edge, face: &Face) -> Result<Arc<dyn Curve2d>, String> {
    build_pcurve_for_edge_on_face(edge, face)
}

/// Keep `Vertex` reachable for UpdateVertices callers that pass DS shapes.
pub fn vertex_pair_of(edge: &Edge) -> (Option<Vertex>, Option<Vertex>) {
    edge_vertices(edge)
}
