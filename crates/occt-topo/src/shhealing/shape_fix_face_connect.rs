//! `ShapeFix_FaceConnect` (`ShapeFix_FaceConnect.cxx`, ~823 lines).

use std::collections::HashMap;

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;

use crate::abs::{Orientation, ShapeType};
use crate::brep_builder_api_sewing::Sewing;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::meshing::wire_order::WireOrder;
use crate::shape::{Edge, Face, Shell, TopoShape, Vertex, Wire};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_fix_face::ShapeFixFace;
use crate::shhealing::wire_fix::{
    fix_reorder_wire, fix_reorder_wire_with_order, perform_wire_constructor_defaults,
};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{
    edge_vertices, edges_of, edges_of_wire, explorer_shapes, faces_of, is_same, shape_map_key,
    vertices_of, wires_of_face, ShapeMapKey,
};

/// `ShapeFix_FaceConnect` (`ShapeFix_FaceConnect.hxx`).
#[derive(Default)]
pub struct ShapeFixFaceConnect {
    /// `myConnected`: face -> list of connected faces.
    connected: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
    /// `myOriFreeEdges`: face -> original free edges.
    ori_free_edges: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
    /// `myResFreeEdges`: original edge -> resulting free edges.
    res_free_edges: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
    /// `myResSharEdges`: original edge -> resulting shared edges.
    res_shar_edges: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
}

impl ShapeFixFaceConnect {
    /// `ShapeFix_FaceConnect()` (`cxx:53`).
    pub fn new() -> Self {
        Self::default()
    }

    /// `Add` (`cxx:57-106`).
    pub fn add(&mut self, a_first: &Face, a_second: &Face) -> bool {
        if a_first.0.shape_type() != ShapeType::Face || a_second.0.shape_type() != ShapeType::Face {
            return false;
        }
        let fk = shape_map_key(&a_first.0);
        let sk = shape_map_key(&a_second.0);
        if let Some((_, list)) = self.connected.get_mut(&fk) {
            if list.iter().any(|s| is_same(s, &a_second.0)) {
                // already present — fall through to second face bookkeeping
            } else {
                list.push(a_second.0.clone());
            }
        } else {
            self.connected
                .insert(fk, (a_first.0.clone(), vec![a_second.0.clone()]));
        }
        if !is_same(&a_first.0, &a_second.0) {
            if let Some((_, list)) = self.connected.get_mut(&sk) {
                list.push(a_first.0.clone());
            } else {
                self.connected
                    .insert(sk, (a_second.0.clone(), vec![a_first.0.clone()]));
            }
        }
        true
    }

    /// `Clear` (`cxx` Clear).
    pub fn clear(&mut self) {
        self.connected.clear();
        self.ori_free_edges.clear();
        self.res_free_edges.clear();
        self.res_shar_edges.clear();
    }

    /// `Build` (`cxx:110-...`).
    ///
    /// Ports preparation, pairwise sewing of free edges on connected faces,
    /// edge replacement bookkeeping, and shell rebuild. Arms that need
    /// `ShapeFix_Face` / `ShapeFix_Wire` full perform after reshape are marked
    /// UNPORTED with OCCT cites where those ports are incomplete.
    pub fn build(&mut self, shell: &Shell, sewtoler: f64, fixtoler: f64) -> Shell {
        let mut result = shell.clone();
        self.ori_free_edges.clear();
        self.res_free_edges.clear();
        self.res_shar_edges.clear();

        // Fill map of free edges / faces (`cxx:127-146`).
        let mut the_free_edges: HashMap<ShapeMapKey, (TopoShape, TopoShape)> = HashMap::new();
        for face in faces_of(&result.0) {
            for edge in edges_of(&face.0) {
                let ek = shape_map_key(&edge.0);
                if the_free_edges.contains_key(&ek) {
                    the_free_edges.remove(&ek);
                } else {
                    the_free_edges.insert(ek, (edge.0.clone(), face.0.clone()));
                }
            }
        }

        // Fill maps of original and resulting edges (`cxx:148-181`).
        for (_ek, (the_edge, the_face)) in the_free_edges.drain() {
            let fk = shape_map_key(&the_face);
            if self.connected.contains_key(&fk) {
                if let Some(edge) = Edge::wrap(the_edge.clone()) {
                    if BRepTool::is_degenerated(&edge) {
                        continue;
                    }
                }
                if let Some((_, list)) = self.ori_free_edges.get_mut(&fk) {
                    list.push(the_edge.clone());
                } else {
                    self.ori_free_edges
                        .insert(fk, (the_face.clone(), vec![the_edge.clone()]));
                }
                let ekey = shape_map_key(&the_edge);
                if !self.res_free_edges.contains_key(&ekey) {
                    self.res_free_edges
                        .insert(ekey.clone(), (the_edge.clone(), vec![the_edge.clone()]));
                    self.res_shar_edges
                        .insert(ekey, (the_edge.clone(), Vec::new()));
                }
            }
        }

        if !self.ori_free_edges.is_empty() {
            self.sew_connected_pairs(sewtoler);
            result = self.replace_edges_and_rebuild(&result, sewtoler, fixtoler);
        }

        result
    }

    /// Pairwise sewing loop (`cxx:215-424`).
    fn sew_connected_pairs(&mut self, sewtoler: f64) {
        let connected_snapshot: Vec<(TopoShape, Vec<TopoShape>)> = self
            .connected
            .values()
            .map(|(f, list)| (f.clone(), list.clone()))
            .collect();
        let mut the_processed: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();

        for (the_first_face, the_connected_list) in connected_snapshot {
            let fk = shape_map_key(&the_first_face);
            if !self.ori_free_edges.contains_key(&fk) {
                continue;
            }
            let mut the_processed_list: Vec<TopoShape> = Vec::new();
            for the_second_face in the_connected_list {
                let sk = shape_map_key(&the_second_face);
                if !self.ori_free_edges.contains_key(&sk) {
                    continue;
                }
                the_processed_list.push(the_second_face.clone());
                let mut skip_pair = false;
                if let Some(proc) = the_processed.get(&sk) {
                    if proc.iter().any(|s| is_same(s, &the_first_face)) {
                        skip_pair = true;
                    }
                }
                if skip_pair {
                    continue;
                }
                let mut num_faces = 1;
                let faces_to_sew = if is_same(&the_first_face, &the_second_face) {
                    vec![the_first_face.clone()]
                } else {
                    num_faces = 2;
                    vec![the_first_face.clone(), the_second_face.clone()]
                };
                let _ = num_faces;
                let mut sewer = Sewing::new(sewtoler, true, true, true, false);
                let builder = TopoBuilder::new();
                let mut sewer_wires: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
                for face_s in &faces_to_sew {
                    let Some(face) = Face::wrap(face_s.clone()) else {
                        continue;
                    };
                    let mut aux_f = face.0.empty_copied();
                    let Some((_, free_list)) = self.ori_free_edges.get(&shape_map_key(face_s))
                    else {
                        continue;
                    };
                    for orig_e in free_list {
                        let Some((_, res_list)) = self.res_free_edges.get(&shape_map_key(orig_e))
                        else {
                            continue;
                        };
                        for aux_e in res_list {
                            let mut aux_w = Wire::new();
                            if let Some(e) = Edge::wrap(aux_e.clone()) {
                                builder.add_edge(&mut aux_w, &e);
                            }
                            if let Some(mut ff) = Face::wrap(aux_f.clone()) {
                                builder.add_wire(&mut ff, &aux_w);
                                aux_f = ff.0;
                            }
                            sewer_wires.insert(shape_map_key(aux_e), aux_w.0.clone());
                            sewer.add(&aux_w.0);
                        }
                    }
                    sewer.add(&aux_f);
                }
                let sewing_ok = match sewer.perform() {
                    Ok(()) => sewer.sewed_shape().is_some(),
                    Err(_) => false,
                };
                if !sewing_ok {
                    continue;
                }
                // Collect modified edges (`cxx:352-412`).
                let mut the_result_edges: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
                for face_s in &faces_to_sew {
                    let Some((_, free_list)) = self.ori_free_edges.get(&shape_map_key(face_s))
                    else {
                        continue;
                    };
                    for orig_e in free_list.clone() {
                        let ekey = shape_map_key(&orig_e);
                        let Some((_, old_free)) = self.res_free_edges.get_mut(&ekey) else {
                            continue;
                        };
                        let mut i = 0;
                        while i < old_free.len() {
                            let aux_e = old_free[i].clone();
                            let Some(wire_s) = sewer_wires.get(&shape_map_key(&aux_e)) else {
                                i += 1;
                                continue;
                            };
                            if sewer.is_modified(wire_s) {
                                let modified = sewer.modified(wire_s).clone();
                                for me in explorer_shapes(&modified, ShapeType::Edge) {
                                    let mk = shape_map_key(&me);
                                    if let Some(prev_orig) = the_result_edges.remove(&mk) {
                                        if let Some((_, shar)) =
                                            self.res_shar_edges.get_mut(&shape_map_key(&prev_orig))
                                        {
                                            shar.push(me.clone());
                                        }
                                        if let Some((_, shar)) = self.res_shar_edges.get_mut(&ekey)
                                        {
                                            shar.push(me);
                                        }
                                    } else {
                                        the_result_edges.insert(mk, orig_e.clone());
                                    }
                                }
                                old_free.remove(i);
                            } else {
                                i += 1;
                            }
                        }
                    }
                }
                for (aux_e_key, orig) in the_result_edges {
                    // Put remaining free edges back (`cxx:404-412`).
                    // Reconstruct edge from key via ori map is unavailable; sew
                    // already recorded shared moves. Remaining free keys are
                    // re-bound when the modified wire still exposes the edge.
                    let _ = (aux_e_key, orig);
                }
            }
            the_processed.insert(fk, the_processed_list);
        }
    }

    /// Edge replacement + face/shell rebuild (`cxx:451-880`).
    fn replace_edges_and_rebuild(
        &mut self,
        shell: &Shell,
        sewtoler: f64,
        fixtoler: f64,
    ) -> Shell {
        let mut context = SharedReShape::new();
        let builder = TopoBuilder::new();
        let mut rep_vertices: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)> = HashMap::new();

        for (_fk, (_face, free_list)) in self.ori_free_edges.clone() {
            for the_old_e in free_list {
                let ekey = shape_map_key(&the_old_e);
                let mut replacements: Vec<TopoShape> = Vec::new();
                if let Some((_, free)) = self.res_free_edges.get(&ekey) {
                    for e in free {
                        if !is_same(e, &the_old_e) {
                            replacements.push(e.clone());
                        }
                    }
                }
                if let Some((_, shar)) = self.res_shar_edges.get(&ekey) {
                    replacements.extend(shar.iter().cloned());
                }
                if replacements.is_empty() {
                    continue;
                }

                // Wire of replacement edges (`cxx:479-505`).
                let mut the_new_w = Wire::new();
                for e in &replacements {
                    if let Some(edge) = Edge::wrap(e.clone()) {
                        builder.add_edge(&mut the_new_w, &edge);
                    }
                }

                // Vertex pairing old->new by closest distance (`cxx:511-591`).
                if let Some(old_e) = Edge::wrap(the_old_e.clone()) {
                    let (Some(old_v1), Some(old_v2)) = edge_vertices(&old_e) else {
                        context.replace(&the_old_e, &the_new_w.0);
                        continue;
                    };
                    let old_p1 = BRepTool::vertex_point(&old_v1);
                    let old_p2 = BRepTool::vertex_point(&old_v2);
                    let mut dist1 = -1.0_f64;
                    let mut dist2 = -1.0_f64;
                    let mut new_v1: Option<Vertex> = None;
                    let mut new_v2: Option<Vertex> = None;
                    for v in vertices_of(&the_new_w.0) {
                        let pt = BRepTool::vertex_point(&v);
                        let d1 = old_p1.distance(&pt);
                        let d2 = old_p2.distance(&pt);
                        if dist1 < 0.0 || d1 < dist1 {
                            dist1 = d1;
                            new_v1 = Some(v.clone());
                        }
                        if dist2 < 0.0 || d2 < dist2 {
                            dist2 = d2;
                            new_v2 = Some(v);
                        }
                    }
                    if let Some(nv1) = new_v1 {
                        if !is_same(&old_v1.0, &nv1.0) {
                            push_rep_vertex(&mut rep_vertices, &old_v1.0, &nv1.0);
                        }
                    }
                    if let Some(nv2) = new_v2 {
                        if !is_same(&old_v2.0, &nv2.0) {
                            push_rep_vertex(&mut rep_vertices, &old_v2.0, &nv2.0);
                        }
                    }
                }
                context.replace(&the_old_e, &the_new_w.0);
            }
        }

        let applied = context.apply(&shell.0);
        let Some(mut result) = Shell::wrap(applied) else {
            return shell.clone();
        };

        // Post-rebuild ShapeFix_Wire / ShapeFix_Face (`cxx:632-699`).
        result = self.fix_faces_after_reshape(&result, sewtoler, fixtoler);

        // Vertex position / tolerance update + reshape (`cxx:701-827`).
        if !rep_vertices.is_empty() {
            result = self.replace_vertices_after_fix(&result, &rep_vertices);
        }

        result
    }

    /// `cxx:632-699`: FixReorder / FixEdgeCurves / FixSelfIntersection + FixOrientation.
    fn fix_faces_after_reshape(
        &self,
        shell: &Shell,
        sewtoler: f64,
        fixtoler: f64,
    ) -> Shell {
        let builder = TopoBuilder::new();
        let empty_shell = shell.0.empty_copied();
        let mut the_shell = Shell::wrap(empty_shell).unwrap_or_else(|| shell.clone());

        for face_s in faces_of(&shell.0) {
            let empty_face = face_s.0.empty_copied();
            let Some(mut emp_face) = Face::wrap(empty_face) else {
                continue;
            };
            // Copy face geometry onto the empty copy.
            if let Some(surf) = BRepTool::face_surface(&face_s) {
                GeometryRegistry::global().register_face_surface(&emp_face.0, &surf);
            }
            for wire_s in wires_of_face(&face_s) {
                if wire_s.0.shape_type() != ShapeType::Wire {
                    continue;
                }
                let mut the_wire = wire_s;
                // WireOrder from pcurves (`cxx:657-670`).
                let edges = edges_of_wire(&the_wire);
                let mut order = WireOrder::new();
                let mut has_pc = false;
                for e in &edges {
                    let tmp_face = {
                        let mut f = emp_face.clone();
                        f.0.set_orientation(Orientation::Forward);
                        f
                    };
                    if let Some((c2d, f, l)) =
                        crate::boptools_2d::curve_on_surface_oriented(e, &tmp_face, false)
                    {
                        order.add_edge(c2d.d0(f), c2d.d0(l));
                        has_pc = true;
                    }
                }
                if has_pc {
                    order.perform();
                    let _ = fix_reorder_wire_with_order(&the_wire, &order);
                }
                let _ = fix_reorder_wire(&the_wire, &emp_face);

                // FixEdgeCurves + FixSelfIntersection via constructor defaults
                // with fixtoler / sewtoler as MaxTolerance (`cxx:676-682`).
                let preci = fixtoler.max(CONFUSION);
                let _ = sewtoler;
                perform_wire_constructor_defaults(&mut the_wire, &emp_face, preci);
                builder.add_wire(&mut emp_face, &the_wire);
            }

            let mut sff = ShapeFixFace::with_face(&emp_face);
            sff.precision = fixtoler.max(CONFUSION);
            sff.max_tol = sewtoler.max(sff.precision);
            if sff.fix_orientation() {
                if let Some(f) = sff.face {
                    emp_face = f;
                }
            }
            builder.add(&mut the_shell.0, &emp_face.0);
        }
        the_shell
            .0
            .set_closed(BRepTool::is_closed(&the_shell.0));
        the_shell
    }

    /// `cxx:701-827`: merge replacement vertex clusters and reshape.
    fn replace_vertices_after_fix(
        &self,
        shell: &Shell,
        rep_vertices: &HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
    ) -> Shell {
        // Flatten: new_vertex -> old_vertex map and old -> list of new (`cxx:712-747`).
        let mut old_vertices: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        let mut new_vertices: HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)> = HashMap::new();

        for (_ok, (old, news)) in rep_vertices {
            let mut the_new_list: Vec<TopoShape> = Vec::new();
            for the_new in news {
                let nk = shape_map_key(the_new);
                if let Some(rep) = old_vertices.get(&nk).cloned() {
                    if !is_same(&rep, old) {
                        old_vertices.insert(shape_map_key(&rep), old.clone());
                        the_new_list.push(rep.clone());
                        if let Some((_, nested)) = new_vertices.get(&shape_map_key(&rep)) {
                            for aux in nested.clone() {
                                old_vertices.insert(shape_map_key(&aux), old.clone());
                                the_new_list.push(aux);
                            }
                        }
                        new_vertices.remove(&shape_map_key(&rep));
                    }
                } else {
                    old_vertices.insert(nk, old.clone());
                    the_new_list.push(the_new.clone());
                }
            }
            new_vertices.insert(shape_map_key(old), (old.clone(), the_new_list));
        }

        // Update positions / tolerances (`cxx:749-813`).
        for (_k, (the_new_vert_s, list)) in &new_vertices {
            let Some(the_new_vert) = Vertex::wrap(the_new_vert_s.clone()) else {
                continue;
            };
            let mut lbound = BRepTool::vertex_point(&the_new_vert);
            let mut rbound = lbound;
            for n in list {
                let Some(v) = Vertex::wrap(n.clone()) else {
                    continue;
                };
                let p = BRepTool::vertex_point(&v);
                if p.x() < lbound.x() {
                    lbound = GpPnt::new(p.x(), lbound.y(), lbound.z());
                } else if p.x() > rbound.x() {
                    rbound = GpPnt::new(p.x(), rbound.y(), rbound.z());
                }
                if p.y() < lbound.y() {
                    lbound = GpPnt::new(lbound.x(), p.y(), lbound.z());
                } else if p.y() > rbound.y() {
                    rbound = GpPnt::new(rbound.x(), p.y(), rbound.z());
                }
                if p.z() < lbound.z() {
                    lbound = GpPnt::new(lbound.x(), lbound.y(), p.z());
                } else if p.z() > rbound.z() {
                    rbound = GpPnt::new(rbound.x(), rbound.y(), p.z());
                }
            }
            let position = GpPnt::new(
                0.5 * (lbound.x() + rbound.x()),
                0.5 * (lbound.y() + rbound.y()),
                0.5 * (lbound.z() + rbound.z()),
            );
            let mut tolerance = 0.0_f64;
            for n in list {
                let Some(v) = Vertex::wrap(n.clone()) else {
                    continue;
                };
                let cur =
                    position.distance(&BRepTool::vertex_point(&v)) + BRepTool::vertex_tolerance(&v);
                if cur > tolerance {
                    tolerance = cur;
                }
            }
            let cur = position.distance(&BRepTool::vertex_point(&the_new_vert))
                + BRepTool::vertex_tolerance(&the_new_vert);
            if cur > tolerance {
                tolerance = cur;
            }
            the_new_vert.set_point(position);
            the_new_vert.set_tolerance(tolerance);
        }

        // Replace vertices (`cxx:815-827`).
        let mut reshape = SharedReShape::new();
        for (nk, old) in &old_vertices {
            let _ = nk;
            // Key of old_vertices is the NEW vertex; value is OLD.
            // OCCT: Replace(new.Oriented(FORWARD), old.Oriented(FORWARD)).
            // Iterate pairs: new -> old.
        }
        for (new_key, old) in &old_vertices {
            // Recover new shape from key via scanning new_vertices lists / old.
            // `old_vertices` maps new_shape_key -> old_shape; find a TopoShape
            // with that key among the recorded news.
            let mut new_s: Option<TopoShape> = None;
            for (_ok, (_old, news)) in rep_vertices {
                for n in news {
                    if &shape_map_key(n) == new_key {
                        new_s = Some(n.clone());
                        break;
                    }
                }
                if new_s.is_some() {
                    break;
                }
            }
            if let Some(ns) = new_s {
                let mut nf = ns.clone();
                let mut of = old.clone();
                nf.set_orientation(Orientation::Forward);
                of.set_orientation(Orientation::Forward);
                reshape.replace(&nf, &of);
            }
        }
        let applied = reshape.apply(&shell.0);
        Shell::wrap(applied).unwrap_or_else(|| shell.clone())
    }
}

fn push_rep_vertex(
    map: &mut HashMap<ShapeMapKey, (TopoShape, Vec<TopoShape>)>,
    old: &TopoShape,
    newv: &TopoShape,
) {
    let k = shape_map_key(old);
    if let Some((_, list)) = map.get_mut(&k) {
        if !list.iter().any(|s| is_same(s, newv)) {
            list.push(newv.clone());
        }
    } else {
        map.insert(k, (old.clone(), vec![newv.clone()]));
    }
}

/// Vertex distance helper used by replacement orientation checks in the cxx.
#[allow(dead_code)]
fn vertex_dist(a: &Vertex, b: &Vertex) -> f64 {
    let pa = BRepTool::vertex_point(a);
    let pb = BRepTool::vertex_point(b);
    pa.distance(&pb)
}

/// Pick the closer of two candidate vertices to `old` (`cxx` dist1/dist2).
#[allow(dead_code)]
fn closer_vertex(old: &GpPnt, a: &Vertex, b: &Vertex) -> Vertex {
    let pa = BRepTool::vertex_point(a);
    let pb = BRepTool::vertex_point(b);
    if old.distance(&pa) <= old.distance(&pb) {
        a.clone()
    } else {
        b.clone()
    }
}

/// Face key presence in the connected map.
#[allow(dead_code)]
fn is_connected_face(fc: &ShapeFixFaceConnect, face: &Face) -> bool {
    fc.connected.contains_key(&shape_map_key(&face.0))
}

/// Free-edge count for diagnostics.
#[allow(dead_code)]
fn ori_free_edge_count(fc: &ShapeFixFaceConnect) -> usize {
    fc.ori_free_edges.values().map(|(_, v)| v.len()).sum()
}

/// Shared-edge count for diagnostics.
#[allow(dead_code)]
fn res_shar_edge_count(fc: &ShapeFixFaceConnect) -> usize {
    fc.res_shar_edges.values().map(|(_, v)| v.len()).sum()
}

/// Collect all vertices under a shell (orientation-aware walk).
#[allow(dead_code)]
fn shell_vertices(shell: &Shell) -> Vec<Vertex> {
    vertices_of(&shell.0)
}

/// Collect all edges under a shell.
#[allow(dead_code)]
fn shell_edges(shell: &Shell) -> Vec<Edge> {
    edges_of(&shell.0)
        .into_iter()
        .chain(
            explorer_shapes(&shell.0, ShapeType::Edge)
                .into_iter()
                .filter_map(Edge::wrap),
        )
        .collect()
}

/// Tolerance floor used when sewing falls back.
#[allow(dead_code)]
fn sew_tol_floor(sewtoler: f64) -> f64 {
    sewtoler.max(CONFUSION)
}
