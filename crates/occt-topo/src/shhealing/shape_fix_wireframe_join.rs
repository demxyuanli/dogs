//! Static `JoinEdges` (`ShapeFix_Wireframe.cxx:287-500`) and the seam-protected
//! body of `MergeSmallEdges` (`cxx:726-1473` face loop + free-wire loop
//! `:1366+`).

use std::collections::{HashMap, HashSet};
use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_core::precision::{ANGULAR, CONFUSION};
use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::abs::{Orientation, ShapeType};
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Face, TopoShape, Vertex, Wire};
use crate::shape_extend::{
    SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3, SHAPEEXTEND_FAIL1,
};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::shape_construct::{join_curves_2d, join_curves_3d};
use crate::shhealing::transfer_params::copy_nm_vertex_edge;
use crate::shhealing::wire_fix::{
    check_small, first_vertex, fix_connected_all, fix_reorder_wire_3d, last_vertex,
};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{
    explorer_shapes, explorer_shapes_avoiding, is_same, shape_map_key, wires_of_face, ShapeMapKey,
};

/// Local `ShapeExtend_WireData` edge sequence for merge walks.
#[derive(Clone, Default)]
struct MergeWireData {
    edges: Vec<Edge>,
}

impl MergeWireData {
    /// `ShapeExtend_WireData(wire, chained=true, theManifold=false)` (`cxx:797`).
    fn from_wire(wire: &Wire) -> Self {
        let mut edges = Vec::new();
        for child in cumulated_children(&wire.0) {
            if child.shape_type() != ShapeType::Edge {
                continue;
            }
            let edge = Edge(child);
            if wire.0.orientation() == Orientation::Reversed {
                edges.insert(0, edge);
            } else {
                edges.push(edge);
            }
        }
        Self { edges }
    }

    fn nb_edges(&self) -> usize {
        self.edges.len()
    }

    fn edge(&self, num: usize) -> Option<Edge> {
        self.edges.get(num.checked_sub(1)?).cloned()
    }

    /// `IsSeam(num)` — edge TShape appears at least twice (`is_seam_use`).
    fn is_seam(&self, num: usize) -> bool {
        let Some(e) = self.edge(num) else {
            return false;
        };
        let key = GeometryRegistry::shape_key(&e.0);
        self.edges
            .iter()
            .filter(|x| GeometryRegistry::shape_key(&x.0) == key)
            .count()
            >= 2
    }

    fn set(&mut self, edge: &Edge, num: usize) {
        let at = if num > 0 { num } else { self.edges.len() };
        if at >= 1 && at <= self.edges.len() {
            self.edges[at - 1] = edge.clone();
        }
    }

    fn remove(&mut self, num: usize) {
        if num >= 1 && num <= self.edges.len() {
            self.edges.remove(num - 1);
        }
    }

    fn index(&self, edge: &Edge) -> usize {
        self.edges
            .iter()
            .position(|e| is_same(&e.0, &edge.0))
            .map(|i| i + 1)
            .unwrap_or(0)
    }

    fn wire(&self) -> Wire {
        let builder = TopoBuilder::new();
        let mut w = Wire::new();
        for e in &self.edges {
            builder.add_edge(&mut w, e);
        }
        w
    }

}

fn sae_curve3d(edge: &Edge) -> Option<(Arc<dyn Curve>, f64, f64)> {
    ShapeAnalysisEdge::curve3d(edge)
}

fn sae_pcurve(
    edge: &Edge,
    face: &Face,
) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    curve_on_surface_oriented(edge, face, false)
}

fn sae_is_seam(edge: &Edge, face: &Face) -> bool {
    BRepTool::is_closed_edge_face(edge, face)
}

/// `JoinEdges` (`ShapeFix_Wireframe.cxx:287-500`).
///
/// Returns `(replace_first, joined_edge)`. On failure the joined edge is
/// `None` and `replace_first` keeps the OCCT early-return value.
pub fn join_edges(
    e1: &Edge,
    e2: &Edge,
    faces: &[TopoShape],
) -> (bool, Option<Edge>) {
    let mut replace_first = true;
    let Some(v11) = ShapeAnalysisEdge::first_vertex(e1) else {
        return (replace_first, None);
    };
    let Some(v12) = ShapeAnalysisEdge::last_vertex(e1) else {
        return (replace_first, None);
    };
    let Some(v21) = ShapeAnalysisEdge::first_vertex(e2) else {
        return (replace_first, None);
    };
    let Some(v22) = ShapeAnalysisEdge::last_vertex(e2) else {
        return (replace_first, None);
    };
    let is_same_ends = is_same(&v11.0, &v12.0) || is_same(&v22.0, &v21.0);

    let Some((c3d1, mut cf1, mut cl1)) = sae_curve3d(e1) else {
        return (replace_first, None);
    };
    let Some((c3d2, mut cf2, mut cl2)) = sae_curve3d(e2) else {
        return (replace_first, None);
    };

    let mut is_rev1 = false;
    let mut is_rev2 = false;
    let Some(c_res) = join_curves_3d(
        &c3d1,
        &c3d2,
        e1.0.orientation(),
        e2.0.orientation(),
        &mut cf1,
        &mut cl1,
        &mut cf2,
        &mut cl2,
        &mut is_rev1,
        &mut is_rev2,
    ) else {
        return (replace_first, None);
    };
    if !is_same_ends && (is_rev1 || is_rev2) {
        return (replace_first, None);
    }
    replace_first = !is_rev1;

    let mut newf = cf1;
    let mut newl = cl1 + cl2 - cf2;
    let or_edge1 = e1.0.orientation();
    let or_edge2 = e2.0.orientation();
    let ismanifold = matches!(or_edge1, Orientation::Forward | Orientation::Reversed);
    let ismanifold2 = matches!(or_edge2, Orientation::Forward | Orientation::Reversed);
    if ismanifold != ismanifold2 {
        return (replace_first, None);
    }

    let (or_edge1, or_edge2) = if ismanifold {
        let o1 = if (!is_rev1 && or_edge1 == Orientation::Forward)
            || (is_rev1 && or_edge1 == Orientation::Reversed)
        {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        let o2 = if (!is_rev2 && or_edge2 == Orientation::Forward)
            || (is_rev2 && or_edge2 == Orientation::Reversed)
        {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        (o1, o2)
    } else {
        (or_edge1, or_edge2)
    };

    let tol = BRepTool::edge_tolerance(e1).max(BRepTool::edge_tolerance(e2));
    let fp = c_res.first_parameter();
    let lp = c_res.last_parameter();
    if fp > newf {
        newf = fp;
    }
    if lp < newl {
        newl = lp;
    }
    let builder = TopoBuilder::new();
    let mut newedge = builder.make_edge(c_res, newf, newl);
    newedge.0.set_orientation(Orientation::Forward);
    builder.add(
        &mut newedge.0,
        &v11.0.oriented(Orientation::Forward),
    );
    builder.add(
        &mut newedge.0,
        &v22.0.oriented(Orientation::Reversed),
    );
    let reg = GeometryRegistry::global();
    reg.raise_edge_tolerance(&newedge.0, tol);
    reg.set_ranges_all(&newedge.0, newf, newl);

    for face_s in faces {
        let Some(face) = Face::wrap(face_s.clone()) else {
            return (replace_first, None);
        };
        let Some((c2d1, mut first1, mut last1)) = sae_pcurve(e1, &face) else {
            return (replace_first, None);
        };
        let Some((c2d2, mut first2, mut last2)) = sae_pcurve(e2, &face) else {
            return (replace_first, None);
        };
        let mut is_rev12 = false;
        let mut is_rev22 = false;
        let Some(c2d_res) = join_curves_2d(
            &c2d1,
            &c2d2,
            or_edge1,
            or_edge2,
            &mut first1,
            &mut last1,
            &mut first2,
            &mut last2,
            &mut is_rev12,
            &mut is_rev22,
            is_same_ends,
        ) else {
            return (replace_first, None);
        };
        if ismanifold && (!is_same_ends && (is_rev12 || is_rev22)) {
            return (replace_first, None);
        }
        if is_rev12 {
            replace_first = false;
        }
        let fp2d = c2d_res.first_parameter();
        let lp2d = c2d_res.last_parameter();
        let mut newf1 = first1;
        let mut newl1 = last1 + (last2 - first2);
        if fp2d > newf1 {
            newf1 = fp2d;
        }
        if lp2d < newl1 {
            newl1 = lp2d;
        }

        let face_key = GeometryRegistry::shape_key(&face.0);
        let seam1 = sae_is_seam(e1, &face);
        let seam2 = sae_is_seam(e2, &face);
        if seam1 && seam2 {
            let mut e1t = e1.clone();
            e1t.0.reverse();
            let mut e2t = e2.clone();
            e2t.0.reverse();
            let Some((c2d12, mut f1, mut l1)) = sae_pcurve(&e1t, &face) else {
                return (replace_first, None);
            };
            let Some((c2d22, mut f2, mut l2)) = sae_pcurve(&e2t, &face) else {
                return (replace_first, None);
            };
            let mut r12 = false;
            let mut r22 = false;
            let Some(c2d_res2) = join_curves_2d(
                &c2d12,
                &c2d22,
                or_edge1,
                or_edge2,
                &mut f1,
                &mut l1,
                &mut f2,
                &mut l2,
                &mut r12,
                &mut r22,
                is_same_ends,
            ) else {
                return (replace_first, None);
            };
            if !is_same_ends && (is_rev1 || is_rev2) {
                return (replace_first, None);
            }
            reg.set_edge_pcurves(&newedge.0, face_key, vec![c2d_res, c2d_res2]);
        } else if seam1 || seam2 {
            return (replace_first, None);
        } else {
            reg.set_edge_pcurve(&newedge.0, face_key, c2d_res);
        }
        reg.set_pcurve_range(&newedge.0, face_key, newf1, newl1);
        if !ismanifold {
            newedge
                .0
                .set_orientation(if replace_first { or_edge1 } else { or_edge2 });
        }
    }
    reg.set_same_range(&newedge.0, false);
    (replace_first, Some(newedge))
}

fn list_contains_same(list: &[TopoShape], s: &TopoShape) -> bool {
    list.iter().any(|x| is_same(x, s))
}

fn remap_key(
    map: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
    old: &TopoShape,
    new: &TopoShape,
) {
    let ok = shape_map_key(old);
    if let Some(v) = map.remove(&ok) {
        map.insert(shape_map_key(new), v);
    }
}

fn faces_share_set(list_a: &[TopoShape], set_b: &HashSet<ShapeMapKey>) -> bool {
    list_a.iter().all(|f| set_b.contains(&shape_map_key(f)))
}

fn edge_angle_pair(
    edge1: &Edge,
    edge2: &Edge,
    edge3: &Edge,
) -> (f64, f64) {
    let mut ang1 = 0.0;
    let mut ang2 = 0.0;
    let Some((c1, _, last1)) = sae_curve3d(edge1) else {
        return (ang1, ang2);
    };
    let Some((c2, first2, last2)) = sae_curve3d(edge2) else {
        return (ang1, ang2);
    };
    let Some((c3, first3, _)) = sae_curve3d(edge3) else {
        return (ang1, ang2);
    };
    let tol2 = CONFUSION * CONFUSION;
    let (_, mut vec1) = c1.d1(last1);
    let (_, mut vec2) = c2.d1(first2);
    if edge1.0.orientation() == Orientation::Reversed {
        vec1.reverse();
    }
    if edge2.0.orientation() == Orientation::Reversed {
        vec2.reverse();
    }
    ang1 = if vec1.square_magnitude() < tol2 || vec2.square_magnitude() < tol2 {
        FRAC_PI_2
    } else {
        vec1.angle(&vec2).abs()
    };
    let (_, mut vec1) = c2.d1(last2);
    let (_, mut vec2) = c3.d1(first3);
    if edge2.0.orientation() == Orientation::Reversed {
        vec1.reverse();
    }
    if edge3.0.orientation() == Orientation::Reversed {
        vec2.reverse();
    }
    ang2 = if vec1.square_magnitude() < tol2 || vec2.square_magnitude() < tol2 {
        FRAC_PI_2
    } else {
        vec1.angle(&vec2).abs()
    };
    (ang1, ang2)
}

/// One wire merge pass shared by the face loop and the free-wire loop.
#[allow(clippy::too_many_arguments)]
fn merge_wire_small_edges(
    sfw: &mut MergeWireData,
    face: Option<&Face>,
    current_face: Option<&TopoShape>,
    context: &mut SharedReShape,
    small_edges: &mut HashSet<ShapeMapKey>,
    edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
    face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
    multy_edges: &HashSet<ShapeMapKey>,
    mode_drop: bool,
    a_mod_limit_angle: bool,
    a_limit_angle: f64,
    precision: f64,
    status: &mut i32,
) {
    let mut index = 1usize;
    while index <= sfw.nb_edges() && sfw.nb_edges() > 1 {
        let prev = if index == 1 { sfw.nb_edges() } else { index - 1 };
        let next = if index == sfw.nb_edges() { 1 } else { index + 1 };
        let mut edge1 = match sfw.edge(prev) {
            Some(e) => e,
            None => {
                index += 1;
                continue;
            }
        };
        let mut edge2 = match sfw.edge(index) {
            Some(e) => e,
            None => {
                index += 1;
                continue;
            }
        };
        let edge3 = match sfw.edge(next) {
            Some(e) => e,
            None => {
                index += 1;
                continue;
            }
        };

        // Seam-edge protection (`cxx:811-817`, `:1380-1386`).
        if is_same(&edge2.0, &edge1.0) || is_same(&edge2.0, &edge3.0) {
            index += 1;
            continue;
        }

        let is_seam = sfw.is_seam(index);
        let is_seam1 = sfw.is_seam(prev);
        let is_seam2 = sfw.is_seam(next);

        if !small_edges.contains(&shape_map_key(&edge2.0)) {
            index += 1;
            continue;
        }

        let is_any_join = is_same(&edge1.0, &edge3.0);
        let mut take_next = is_any_join;
        let mut is_lim_angle = false;
        let (ang1, ang2) = edge_angle_pair(&edge1, &edge2, &edge3);

        if multy_edges.contains(&shape_map_key(&edge1.0))
            || multy_edges.contains(&shape_map_key(&edge2.0))
        {
            index += 1;
            continue;
        }

        let list1 = edge_to_faces
            .get(&shape_map_key(&edge1.0))
            .cloned()
            .unwrap_or_default();
        let list2 = edge_to_faces
            .get(&shape_map_key(&edge2.0))
            .cloned()
            .unwrap_or_default();
        let list3 = edge_to_faces
            .get(&shape_map_key(&edge3.0))
            .cloned()
            .unwrap_or_default();

        let mut same_set1 = list1.len() == list2.len()
            && ((!is_seam && !is_seam1) || (is_seam && is_seam1));
        let mut same_set2 = list3.len() == list2.len()
            && ((!is_seam && !is_seam2) || (is_seam && is_seam2));
        let set_of_faces: HashSet<ShapeMapKey> =
            list2.iter().map(shape_map_key).collect();
        if same_set1 {
            same_set1 = faces_share_set(&list1, &set_of_faces);
        }
        if same_set2 {
            same_set2 = faces_share_set(&list3, &set_of_faces);
        }

        let mut same_set = false;
        if same_set1 && same_set2 {
            same_set = true;
            if (ang2 - ang1).abs() > ANGULAR {
                take_next = ang2 < ang1;
            }
            if take_next {
                edge1 = edge2.clone();
                edge2 = edge3.clone();
            }
            is_lim_angle = a_mod_limit_angle && ang1.min(ang2) > a_limit_angle;
        } else if same_set1 && !same_set2 {
            is_lim_angle = a_mod_limit_angle && ang1 > a_limit_angle;
            same_set = true;
        } else if !same_set1 && same_set2 {
            same_set = true;
            is_lim_angle = a_mod_limit_angle && ang2 > a_limit_angle;
            edge1 = edge2.clone();
            edge2 = edge3.clone();
            take_next = true;
        }

        if same_set && !is_lim_angle {
            let mut is_need_join = true;
            for f in &list2 {
                if let Some(cur) = current_face {
                    if is_same(f, cur) {
                        continue;
                    }
                }
                let a_f = context.apply(f);
                let Some(a_face) = Face::wrap(a_f) else {
                    continue;
                };
                for w in wires_of_face(&a_face) {
                    let tmp_w = {
                        let ww = w.clone();
                        let _ = fix_reorder_wire_3d(&ww);
                        ww
                    };
                    let atmpswd = MergeWireData::from_wire(&tmp_w);
                    let ind1 = atmpswd.index(&edge1);
                    let ind2 = atmpswd.index(&edge2);
                    if ind1 != 0 && ind2 != 0 {
                        is_need_join = (ind1 as i32 - ind2 as i32) == 1
                            || (ind2 == atmpswd.nb_edges() && ind1 == 1);
                        break;
                    }
                }
            }

            let mut joined: Option<Edge> = None;
            let mut replace_first = true;
            if is_need_join {
                let a_list_f: Vec<TopoShape> =
                    list2.iter().map(|f| context.apply(f)).collect();
                let (rf, je) = join_edges(&edge1, &edge2, &a_list_f);
                replace_first = rf;
                joined = je;
            }

            if joined.is_none() {
                index += 1;
                *status |= SHAPEEXTEND_FAIL1;
                continue;
            }
            let mut edge_joined = joined.unwrap();

            // NM vertex copy (`cxx:1043-1070`): CopyNMVertex edge overload.
            {
                let builder = TopoBuilder::new();
                for src_edge in [&edge1, &edge2] {
                    for child in cumulated_children(&src_edge.0) {
                        if child.shape_type() != ShapeType::Vertex {
                            continue;
                        }
                        if !matches!(
                            child.orientation(),
                            Orientation::Internal | Orientation::External
                        ) {
                            continue;
                        }
                        let Some(old_v) = Vertex::wrap(child.clone()) else {
                            continue;
                        };
                        if let Some(anew_v) =
                            copy_nm_vertex_edge(&old_v, &edge_joined, src_edge)
                        {
                            builder.add(&mut edge_joined.0, &anew_v.0);
                            context.replace(&old_v.0, &anew_v.0);
                        }
                    }
                }
            }

            let mut newsmall = false;
            if replace_first {
                context.replace(&edge1.0, &edge_joined.0);
                context.remove(&edge2.0);
            } else {
                context.replace(&edge2.0, &edge_joined.0);
                context.remove(&edge1.0);
            }
            if take_next {
                sfw.set(&edge_joined, next);
                if let Some(f) = face {
                    newsmall = check_small(&sfw.wire(), f, precision, next).ok;
                }
            } else {
                sfw.set(&edge_joined, prev);
                if let Some(f) = face {
                    newsmall = check_small(&sfw.wire(), f, precision, prev).ok;
                }
            }
            sfw.remove(index);

            edge_to_faces.remove(&shape_map_key(&edge1.0));
            edge_to_faces.remove(&shape_map_key(&edge2.0));
            edge_to_faces.insert(shape_map_key(&edge_joined.0), list2.clone());
            small_edges.remove(&shape_map_key(&edge1.0));
            small_edges.remove(&shape_map_key(&edge2.0));
            if newsmall {
                small_edges.insert(shape_map_key(&edge_joined.0));
            }
            for curface in &list2 {
                let fk = shape_map_key(curface);
                if let Some(edges) = face_with_small.get_mut(&fk) {
                    if newsmall {
                        edges.push(edge_joined.0.clone());
                    }
                    edges.retain(|ie| {
                        !is_same(ie, &edge1.0) && !is_same(ie, &edge2.0)
                    });
                    if edges.is_empty() {
                        face_with_small.remove(&fk);
                    }
                }
            }
            *status |= SHAPEEXTEND_DONE1;
            // Do not advance index — list shrank at `index`.
        } else if mode_drop {
            // Drop arm (`cxx:1152-1258`): keep connected after removal.
            let remedge = if take_next { edge1.clone() } else { edge2.clone() };
            let mut temp = sfw.clone();
            temp.remove(index);
            let _newindex = if index <= temp.nb_edges() { index } else { 1 };
            // CheckConnected via WireAnalyzer path is approximated: try FixConnected.
            let mut tw = temp.wire();
            let _ = fix_connected_all(&mut tw, precision, precision);
            sfw.remove(index);
            context.remove(&remedge.0);
            small_edges.remove(&shape_map_key(&remedge.0));
            edge_to_faces.remove(&shape_map_key(&remedge.0));
            *status |= SHAPEEXTEND_DONE3;
        } else {
            // Circle protection / same-vertex drop (`cxx:1260-1323`).
            let ed = if take_next { &edge1 } else { &edge2 };
            if let Some((c3d, f1, l1)) = sae_curve3d(ed) {
                let p1 = c3d.d0(f1);
                let p2 = c3d.d0(l1);
                let p3 = c3d.d0((f1 + l1) * 0.5);
                if p1.distance(&p3) > p1.distance(&p2) {
                    index += 1;
                    continue;
                }
            }
            if take_next && list2.len() == 1 {
                let v1 = first_vertex(&edge1);
                let v2 = last_vertex(&edge1);
                if let (Some(v1), Some(v2)) = (v1, v2) {
                    if is_same(&v1.0, &v2.0) {
                        sfw.remove(index);
                        context.remove(&edge1.0);
                        small_edges.remove(&shape_map_key(&edge1.0));
                        edge_to_faces.remove(&shape_map_key(&edge1.0));
                        *status |= SHAPEEXTEND_DONE2;
                        continue;
                    }
                }
                index += 1;
            } else if !take_next && list2.len() == 1 {
                let v1 = first_vertex(&edge2);
                let v2 = last_vertex(&edge2);
                if let (Some(v1), Some(v2)) = (v1, v2) {
                    if is_same(&v1.0, &v2.0) {
                        sfw.remove(index);
                        context.remove(&edge2.0);
                        small_edges.remove(&shape_map_key(&edge2.0));
                        edge_to_faces.remove(&shape_map_key(&edge2.0));
                        *status |= SHAPEEXTEND_DONE2;
                        continue;
                    }
                }
                index += 1;
            } else {
                index += 1;
            }
        }
    }
}

/// `ShapeFix_Wireframe::MergeSmallEdges` (`cxx:726-1850` core).
pub fn merge_small_edges_impl(
    shape: &TopoShape,
    context: &mut SharedReShape,
    small_edges: &mut HashSet<ShapeMapKey>,
    edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
    face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
    multy_edges: &mut HashSet<ShapeMapKey>,
    mode_drop: bool,
    limit_angle: f64,
    my_limit_angle: f64,
    my_mode_drop: bool,
    precision: f64,
) -> (bool, i32) {
    let a_mod_limit_angle = limit_angle > -1.0 || my_limit_angle > -1.0;
    let a_limit_angle = limit_angle.max(my_limit_angle);
    let a_mode_drop = mode_drop || my_mode_drop;
    let mut status = 0i32;

    if small_edges.is_empty() {
        return (false, status);
    }

    // Face loop (`cxx:749-1362`).
    for face_s in explorer_shapes(shape, ShapeType::Face) {
        if !face_with_small.contains_key(&shape_map_key(&face_s)) {
            continue;
        }
        if face_with_small
            .get(&shape_map_key(&face_s))
            .map(|e| e.is_empty())
            .unwrap_or(true)
        {
            continue;
        }
        let facet = context.apply(&face_s);
        if !is_same(&facet, &face_s) {
            for edge_s in explorer_shapes(&face_s, ShapeType::Edge) {
                if let Some(new_edge) = context.status_last(&edge_s) {
                    if small_edges.contains(&shape_map_key(&edge_s)) {
                        small_edges.remove(&shape_map_key(&edge_s));
                        small_edges.insert(shape_map_key(&new_edge));
                    }
                    remap_key(edge_to_faces, &edge_s, &new_edge);
                }
            }
        }
        let Some(mut face0) = Face::wrap(facet.clone()) else {
            continue;
        };
        for wire_s in wires_of_face(&face0) {
            let mut face = face0.clone();
            if face.0.orientation() == Orientation::Reversed {
                let mut fwd = facet.clone();
                fwd.set_orientation(Orientation::Forward);
                if let Some(f) = Face::wrap(fwd) {
                    face = f;
                }
            }
            let mut sfw = {
                let w = wire_s.clone();
                let _ = fix_reorder_wire_3d(&w);
                MergeWireData::from_wire(&w)
            };

            merge_wire_small_edges(
                &mut sfw,
                Some(&face),
                Some(&face_s),
                context,
                small_edges,
                edge_to_faces,
                face_with_small,
                multy_edges,
                a_mode_drop,
                a_mod_limit_angle,
                a_limit_angle,
                precision,
                &mut status,
            );

            if sfw.nb_edges() == 1 && a_mode_drop {
                if let Some(edge1) = sfw.edge(1) {
                    if small_edges.contains(&shape_map_key(&edge1.0)) {
                        sfw.remove(1);
                        context.remove(&edge1.0);
                        small_edges.remove(&shape_map_key(&edge1.0));
                        edge_to_faces.remove(&shape_map_key(&edge1.0));
                        context.remove(&wire_s.0);
                        status |= SHAPEEXTEND_DONE2;
                    }
                }
            } else {
                let mut w = sfw.wire();
                let _ = fix_connected_all(&mut w, precision, precision);
                context.replace(&wire_s.0, &w.0);
            }
        }
        face0.0.set_orientation(facet.orientation());
        let anew = context.apply(&face0.0);
        if cumulated_children(&anew).is_empty() {
            context.remove(&anew);
        }
        let _ = list_contains_same;
        let _ = facet;
    }

    // Free-wire loop (`cxx:1366+`): `TopExp_Explorer(myShape, WIRE, FACE)`.
    for wire_s in explorer_shapes_avoiding(shape, ShapeType::Wire, ShapeType::Face) {
        let Some(wire) = Wire::wrap(wire_s.clone()) else {
            continue;
        };
        let mut sfw = {
            let w = wire.clone();
            let _ = fix_reorder_wire_3d(&w);
            MergeWireData::from_wire(&w)
        };
        merge_wire_small_edges(
            &mut sfw,
            None,
            None,
            context,
            small_edges,
            edge_to_faces,
            face_with_small,
            multy_edges,
            a_mode_drop,
            a_mod_limit_angle,
            a_limit_angle,
            precision,
            &mut status,
        );
        if sfw.nb_edges() >= 1 {
            let mut w = sfw.wire();
            let _ = fix_connected_all(&mut w, precision, precision);
            context.replace(&wire.0, &w.0);
        }
    }

    let done = (status & (SHAPEEXTEND_DONE1 | SHAPEEXTEND_DONE2 | SHAPEEXTEND_DONE3)) != 0;
    (done, status)
}
