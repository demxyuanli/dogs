//! Shell topology checks — manifold-ness, closedness, Euler characteristic.
//!
//! Source: `BRepCheck_Shell` / `BRepCheck_Analyser` (TKTopAlgo). Edge identity
//! is tracked the way `TopTools_ShapeMapHasher` tracks it — `TShape` address
//! *plus* `TopLoc_Location`, i.e. `TopoDS_Shape::IsSame` — because a sweep
//! shares one edge `TShape` between its bottom and its translated top
//! occurrence (the top edges of a prism are the bottom edges under a
//! `TopLoc_Translation`). Keying on the `TShape` alone would count four face
//! references for those edges instead of two.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Shell, TopoShape, Wire};

fn direct_children(s: &TopoShape) -> Vec<TopoShape> {
    cumulated_children(s)
}

/// Depth-first collect every edge in the tree rooted at `s`.
fn collect_edges(s: &TopoShape, out: &mut Vec<TopoShape>) {
    for child in direct_children(s) {
        match child.shape_type() {
            ShapeType::Edge => out.push(child),
            ShapeType::Wire => collect_edges(&child, out),
            _ => {}
        }
    }
}

/// Depth-first collect every face in the tree rooted at `s`.
fn collect_faces(s: &TopoShape, out: &mut Vec<TopoShape>) {
    for child in direct_children(s) {
        match child.shape_type() {
            ShapeType::Face => out.push(child),
            ShapeType::Shell | ShapeType::Solid | ShapeType::Compound | ShapeType::CompSolid => {
                collect_faces(&child, out)
            }
            _ => {}
        }
    }
}

/// Depth-first collect every vertex in the tree rooted at `s`.
fn collect_vertices(s: &TopoShape, out: &mut Vec<TopoShape>) {
    for child in direct_children(s) {
        if child.shape_type() == ShapeType::Vertex {
            out.push(child);
        } else {
            collect_vertices(&child, out);
        }
    }
}

fn dedupe_count(shapes: &[TopoShape]) -> usize {
    let mut seen = HashSet::new();
    for s in shapes {
        seen.insert(Arc::as_ptr(&s.tshape) as usize);
    }
    seen.len()
}

/// `TopTools_ShapeMapHasher` key (`TopTools_ShapeMapHasher.hxx:44-52`): the
/// `TShape` address plus the `TopLoc_Location` value form
/// (`TopLocLocation::key`), which is `TopoDS_Shape::IsSame`. Two occurrences of
/// one edge `TShape` under different locations stay distinct, as in OCCT.
pub type EdgeKey = crate::topo_tools::ShapeMapKey;

/// The [`EdgeKey`] of one shape occurrence.
pub fn bop_edge_key(s: &TopoShape) -> EdgeKey {
    crate::topo_tools::shape_map_key(s)
}

/// One entry of the edge → faces map `BRepCheck_Shell::Closed` walks: a
/// representative occurrence of the edge (same `TShape` and location) and the
/// number of `(face, edge occurrence)` pairs that reference it.
#[derive(Debug, Clone)]
pub struct EdgeFaces {
    pub edge: Edge,
    pub count: usize,
}

/// `TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, map)`
/// (`TopExp.cxx:80-120`): every ancestor face of every edge occurrence found
/// under `shape`, keyed by [`EdgeKey`]. Occurrences are counted, not
/// deduplicated, so a seam edge used twice by one face gives that face twice
/// (`cxx:98-104`).
pub fn edge_face_usage(shape: &TopoShape) -> HashMap<EdgeKey, EdgeFaces> {
    let mut faces = Vec::new();
    collect_faces(shape, &mut faces);
    let mut usage: HashMap<EdgeKey, EdgeFaces> = HashMap::new();
    for f in faces {
        let mut edges = Vec::new();
        collect_edges(&f, &mut edges);
        for e in edges {
            let entry = usage
                .entry(bop_edge_key(&e))
                .or_insert_with(|| EdgeFaces { edge: Edge(e.clone()), count: 0 });
            entry.count += 1;
        }
    }
    usage
}

/// `BRepCheck_Shell::NbConnectedSet` (`BRepCheck_Shell.cxx:897-1006`): the
/// number of connected face sets the shell falls apart into once every edge
/// used by three or more faces is left out of the propagation. `Closed` calls it
/// for exactly those edges (`cxx:409-423`) and only rejects the shell when the
/// answer is greater than one, so a seam edge shared twice by each of two faces
/// (four face references) is legal.
pub fn nb_connected_set(shape: &TopoShape) -> usize {
    use crate::topo_tools::{explorer_shapes, AncestorMap, ShapeMapKey};
    use std::collections::VecDeque;

    // `cxx:903-905`: TopExp::MapShapesAndAncestors(shape, EDGE, FACE, parents).
    let parents = AncestorMap::map_shapes_and_ancestors(shape, ShapeType::Edge, ShapeType::Face);

    // `cxx:907-912`: every face of the shell, keyed by `IsSame`.
    let mut face_shapes: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
    for f in explorer_shapes(shape, ShapeType::Face) {
        face_shapes
            .entry(crate::topo_tools::shape_map_key(&f))
            .or_insert(f);
    }
    // `theFaces`, the set the walk consumes from.
    let mut the_faces: HashSet<ShapeMapKey> = face_shapes.keys().cloned().collect();

    // `cxx:913-926`: the edges with more than two face references, and the
    // ones whose own orientation is neither FORWARD nor REVERSED.
    let mut multi_edges: Vec<(ShapeMapKey, TopoShape)> = Vec::new();
    let mut multi_edge_keys: HashSet<ShapeMapKey> = HashSet::new();
    let mut unoriented_edges: HashSet<ShapeMapKey> = HashSet::new();
    for i in 0..parents.length() {
        let ed = parents.find_key(i);
        let key = crate::topo_tools::shape_map_key(ed);
        if parents.ancestors(i).len() > 2 {
            multi_edges.push((key.clone(), ed.clone()));
            multi_edge_keys.insert(key.clone());
        }
        if !(ed.orientation.is_forward() || ed.orientation.is_reversed()) {
            unoriented_edges.insert(key);
        }
    }

    // `cxx:928-1004`: start from each multi-connected edge and propagate over
    // the simple (at most two references) edges.
    let mut sets = 0usize;
    for (key, ed) in multi_edges {
        if unoriented_edges.contains(&key) {
            continue;
        }
        let mut new_set = false;
        let seeds: Vec<TopoShape> = parents
            .find_from_key(&ed)
            .map(|a| a.to_vec())
            .unwrap_or_default();
        for seed in seeds {
            let seed_key = crate::topo_tools::shape_map_key(&seed);
            if !the_faces.contains(&seed_key) {
                continue;
            }
            new_set = true;
            the_faces.remove(&seed_key);
            let mut queue: VecDeque<ShapeMapKey> = VecDeque::new();
            queue.push_back(seed_key);
            while let Some(cur) = queue.pop_front() {
                let Some(face) = face_shapes.get(&cur) else {
                    continue;
                };
                for e in explorer_shapes(face, ShapeType::Edge) {
                    if multi_edge_keys.contains(&crate::topo_tools::shape_map_key(&e)) {
                        continue;
                    }
                    let Some(ancestors) = parents.find_from_key(&e) else {
                        continue;
                    };
                    for anc in ancestors {
                        let anc_key = crate::topo_tools::shape_map_key(anc);
                        if the_faces.remove(&anc_key) {
                            queue.push_back(anc_key);
                        }
                    }
                }
            }
            if the_faces.is_empty() {
                break;
            }
        }
        if new_set {
            sets += 1;
        }
        if the_faces.is_empty() {
            break;
        }
    }
    sets
}

/// `BRepCheck_Shell::Closed` (`BRepCheck_Shell.cxx:404-438`) as a status:
/// every edge must be referenced by two faces; a single reference is accepted
/// only for a degenerated edge, and a reference count of 0 or 3+ is resolved by
/// [`nb_connected_set`], which must report a single connected set.
pub fn shell_closure_status(shell: &Shell) -> ShellClosureStatus {
    let usage = edge_face_usage(&shell.0);
    for u in usage.values() {
        match u.count {
            2 => {}
            1 => {
                if !BRepTool::is_degenerated(&u.edge) {
                    return ShellClosureStatus::NotClosed;
                }
            }
            _ => {
                if nb_connected_set(&shell.0) > 1 {
                    return ShellClosureStatus::InvalidMultiConnexity;
                }
            }
        }
    }
    ShellClosureStatus::Closed
}

/// Outcome of `BRepCheck_Shell::Closed` (`BRepCheck_Shell.cxx:404-438`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellClosureStatus {
    Closed,
    NotClosed,
    InvalidMultiConnexity,
}

/// `BRepCheck_Shell::Closed` (`BRepCheck_Shell.cxx:404-438`): every edge of the
/// shell must be referenced by exactly two face occurrences, except an edge with
/// a single reference, which closes the shell when it is *degenerated* — the
/// pole edge of a sphere or the apex edge of a cone (`cxx:425-437`). An edge
/// with zero or three-or-more references enters the multi-connexity branch
/// (`cxx:409-423`), which [`nb_connected_set`] resolves.
pub fn validate_shell_closed(shell: &Shell) -> Result<(), String> {
    let usage = edge_face_usage(&shell.0);
    let mut offending: Vec<(String, usize)> = usage
        .iter()
        .filter(|(_, u)| match u.count {
            1 => !BRepTool::is_degenerated(&u.edge),
            2 => false,
            _ => false,
        })
        .map(|(k, u)| (format!("{:#x}@{:?}", k.0, k.1), u.count))
        .collect();
    offending.sort();
    if let Some((k, c)) = offending.first() {
        return Err(format!("edge {k} used by {c} face(s)"));
    }
    match shell_closure_status(shell) {
        ShellClosureStatus::Closed => Ok(()),
        ShellClosureStatus::NotClosed => Err("not closed".to_string()),
        ShellClosureStatus::InvalidMultiConnexity => Err(format!(
            "edge used by 3+ faces splits the shell into {} connected set(s)",
            nb_connected_set(&shell.0)
        )),
    }
}


/// A shell is closed when every boundary edge is shared by exactly 2 faces, a
/// single-use edge being accepted only when it is degenerated
/// (`BRepCheck_Shell::Closed`, `BRepCheck_Shell.cxx:404-438`).
pub fn shell_is_closed(shell: &Shell) -> bool {
    validate_shell_closed(shell).is_ok()
}

/// Strict manifold rule: every boundary edge is referenced by exactly 2 faces.
///
/// This is *stricter* than `BRepCheck_Shell::Closed` (which accepts a
/// degenerated single-use edge, `BRepCheck_Shell.cxx:425-437`), so it is used
/// only as a port-local invariant/diagnostic; shape validity goes through
/// [`shell_is_closed`].
pub fn shell_manifold_check(shell: &Shell) -> Result<(), String> {
    let usage = edge_face_usage(&shell.0);
    let mut offending: Vec<(usize, usize)> = usage
        .iter()
        .filter(|(_, u)| u.count != 2)
        .map(|((k, _), u)| (*k, u.count))
        .collect();
    offending.sort_by_key(|&(k, _)| k);
    if offending.is_empty() {
        Ok(())
    } else {
        let msg = offending
            .iter()
            .map(|(k, c)| format!("edge {k:#x} used by {c} face(s)"))
            .collect::<Vec<_>>()
            .join("; ");
        Err(msg)
    }
}

/// Euler characteristic V − E + F over the shell's real (deduplicated)
/// topology.
///
/// A face with `w` boundary wires is a disk with `w−1` holes and contributes
/// `1 − (w−1)` to the face count (a plain disk counts 1, an annulus counts 0,
/// a disk with two holes counts −1), so the sum is topologically correct even
/// when a split face keeps its hole loops (e.g. the box-top ring around a boss
/// cylinder).
pub fn shell_euler_characteristic(shell: &Shell) -> i32 {
    let mut faces = Vec::new();
    collect_faces(&shell.0, &mut faces);
    let mut edges = Vec::new();
    let mut f_count = 0i32;
    for f in &faces {
        collect_edges(f, &mut edges);
        let wires = wires_of_face_count(f);
        f_count += 2 - wires as i32; // disk-with-holes contribution
    }
    let mut verts = Vec::new();
    for e in &edges {
        collect_vertices(e, &mut verts);
    }
    dedupe_count(&verts) as i32 - dedupe_count(&edges) as i32 + f_count
}

/// Number of boundary wires of a face (1 for a plain face; a face built from
/// an outer loop plus hole loops carries one wire per loop).
fn wires_of_face_count(face: &TopoShape) -> usize {
    let mut n = 0usize;
    for child in direct_children(face) {
        if child.shape_type() == ShapeType::Wire {
            n += 1;
        } else if child.shape_type() == ShapeType::Edge {
            // A face whose children are edges directly (no wire) counts one
            // boundary.
            return 1;
        }
    }
    n.max(1)
}

/// Topological invariants of a shell — the boolean-result gate
/// (BOPAlgo / trellis R4 "invariant oracle"). A valid closed solid is
/// manifold (every edge shared by exactly 2 faces) with Euler characteristic
/// V − E + F = 2.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ShellInvariants {
    /// Every boundary edge is referenced by exactly 2 faces.
    pub closed: bool,
    /// V − E + F over the deduplicated topology.
    pub euler_characteristic: i32,
}

impl ShellInvariants {
    /// True for a closed, genus-0 solid shell (manifold + Euler=2).
    pub fn is_valid_solid(&self) -> bool {
        self.closed && self.euler_characteristic == 2
    }
}

/// Compute the topological invariants of a shell.
pub fn shell_invariants(shell: &Shell) -> ShellInvariants {
    ShellInvariants {
        closed: shell_is_closed(shell),
        euler_characteristic: shell_euler_characteristic(shell),
    }
}

/// Whether the wire's first edge start point equals its last edge end point.
/// Falls back to edge-count parity when the edges carry no evaluable curve.
pub fn shell_wire_is_closed(wire: &Wire) -> bool {
    let edges: Vec<TopoShape> = direct_children(&wire.0)
        .into_iter()
        .filter(|s| s.shape_type() == ShapeType::Edge)
        .collect();
    if edges.is_empty() {
        return false;
    }
    let first = Edge(edges[0].clone());
    let last = Edge(edges[edges.len() - 1].clone());
    if let (Some((start, _)), Some((_, end))) = (BRepTool::edge_vertices(&first), BRepTool::edge_vertices(&last)) {
        return start.distance(&end) <= 1e-9;
    }
    // ponytail: weak parity fallback when edge geometry is unavailable.
    edges.len() % 2 == 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builder::TopoBuilder;
    use crate::shape::{Face, Solid, Vertex};
    use crate::tgeometry::GeometryRegistry;
    use occt_core::gp::{GpAx3, GpDir, GpLin, GpPln, GpPnt, GpVec};
    use occt_geom::{GeomLine, GeomPlane};
    use std::sync::Arc;

    fn clear_tree(s: &TopoShape) {
        GeometryRegistry::global().clear_shape(s);
        let children = s.tshape.read().unwrap().children.clone();
        for c in children {
            clear_tree(&c);
        }
    }

    /// Unit-axis box corners between `lo` and `hi`.
    fn corners(lo: &GpPnt, hi: &GpPnt) -> [GpPnt; 8] {
        let (x0, y0, z0) = (lo.x(), lo.y(), lo.z());
        let (x1, y1, z1) = (hi.x(), hi.y(), hi.z());
        [
            GpPnt::new(x0, y0, z0), // 0
            GpPnt::new(x1, y0, z0), // 1
            GpPnt::new(x1, y1, z0), // 2
            GpPnt::new(x0, y1, z0), // 3
            GpPnt::new(x0, y0, z1), // 4
            GpPnt::new(x1, y0, z1), // 5
            GpPnt::new(x1, y1, z1), // 6
            GpPnt::new(x0, y1, z1), // 7
        ]
    }

    const EDGE_PAIRS: [(usize, usize); 12] = [
        (0, 1), (1, 2), (2, 3), (3, 0), // bottom
        (4, 5), (5, 6), (6, 7), (7, 4), // top
        (0, 4), (1, 5), (2, 6), (3, 7), // vertical
    ];

    /// Face edge-index lists (into EDGE_PAIRS) for each of the 6 box faces:
    /// [-X, +X, -Y, +Y, -Z, +Z].
    const FACE_EDGES: [[usize; 4]; 6] = [
        [8, 7, 11, 3], // -X
        [9, 5, 10, 1], // +X
        [0, 9, 4, 8],  // -Y
        [2, 10, 6, 11], // +Y
        [3, 2, 1, 0],  // -Z
        [4, 5, 6, 7],  // +Z
    ];

    fn plane_face(_b: &TopoBuilder, origin: GpPnt, normal: GpDir) -> GpPln {
        let x_dir = if normal.x().abs() > 0.9 {
            GpDir::new(0.0, 1.0, 0.0).unwrap()
        } else if normal.y().abs() > 0.9 {
            GpDir::new(0.0, 0.0, 1.0).unwrap()
        } else {
            GpDir::new(1.0, 0.0, 0.0).unwrap()
        };
        let ax3 = GpAx3::new(origin, normal, &x_dir).unwrap();
        GpPln::new(ax3)
    }

    /// Build a box solid (edges share vertices and are reused across faces).
    /// `faces` selects which of the 6 faces to include (0..=5).
    fn build_box(b: &TopoBuilder, lo: &GpPnt, hi: &GpPnt, face_mask: &[bool; 6]) -> Solid {
        let corners = corners(lo, hi);
        let verts: Vec<Vertex> = corners.iter().map(|c| b.make_vertex(*c, 0.0)).collect();
        let edges: Vec<Edge> = EDGE_PAIRS
            .iter()
            .map(|&(i, j)| {
                let dir = GpDir::from_vec(&GpVec::from_pnts(&corners[i], &corners[j])).unwrap();
                let lin = GpLin::from_pnt_dir(corners[i], dir);
                let mut e = b.make_edge(Arc::new(GeomLine::new(lin)), 0.0, corners[i].distance(&corners[j]));
                b.add_edge_vertices(&mut e, &verts[i], &verts[j]);
                e
            })
            .collect();

        let normals: [GpDir; 6] = [
            GpDir::new(-1.0, 0.0, 0.0).unwrap(),
            GpDir::new(1.0, 0.0, 0.0).unwrap(),
            GpDir::new(0.0, -1.0, 0.0).unwrap(),
            GpDir::new(0.0, 1.0, 0.0).unwrap(),
            GpDir::new(0.0, 0.0, -1.0).unwrap(),
            GpDir::new(0.0, 0.0, 1.0).unwrap(),
        ];
        let face_origins: [GpPnt; 6] = [
            corners[0],
            corners[1],
            corners[0],
            corners[3],
            corners[0],
            corners[4],
        ];

        let mut faces: Vec<Face> = Vec::new();
        for (i, include) in face_mask.iter().enumerate() {
            if !include {
                continue;
            }
            let pln = plane_face(b, face_origins[i], normals[i]);
            let wire_edges: Vec<Edge> = FACE_EDGES[i].iter().map(|&e| edges[e].clone()).collect();
            let wire = b.make_wire(&wire_edges);
            faces.push(b.make_face(Arc::new(GeomPlane::new(pln)), &[wire]));
        }
        let shell = b.make_shell(&faces);
        b.make_solid(&[shell])
    }

    #[test]
    fn closed_six_face_box_is_closed() {
        let b = TopoBuilder::new();
        let solid = build_box(&b, &GpPnt::new(0.0, 0.0, 0.0), &GpPnt::new(1.0, 2.0, 3.0), &[true; 6]);
        let shell = Shell(solid.0.tshape.read().unwrap().children[0].clone());
        assert!(shell_manifold_check(&shell).is_ok(), "unexpected offending edges");
        assert!(shell_is_closed(&shell));
        // V − E + F = 8 − 12 + 6 = 2
        assert_eq!(shell_euler_characteristic(&shell), 2);
        clear_tree(&solid.0);
    }

    #[test]
    fn open_four_face_shell_is_not_closed() {
        let b = TopoBuilder::new();
        // Only the 4 side faces: missing top/bottom.
        let solid = build_box(
            &b,
            &GpPnt::new(0.0, 0.0, 0.0),
            &GpPnt::new(1.0, 1.0, 1.0),
            &[true, true, true, true, false, false],
        );
        let shell = Shell(solid.0.tshape.read().unwrap().children[0].clone());
        let err = shell_manifold_check(&shell).expect_err("open shell must fail");
        assert!(!shell_is_closed(&shell));
        // The 8 top/bottom edges are referenced once.
        assert!(err.contains("used by 1 face"));
        clear_tree(&solid.0);
    }

    #[test]
    fn edge_face_usage_counts_shared_edges() {
        let b = TopoBuilder::new();
        let solid = build_box(&b, &GpPnt::new(0.0, 0.0, 0.0), &GpPnt::new(1.0, 1.0, 1.0), &[true; 6]);
        let usage = edge_face_usage(&solid.0);
        assert_eq!(usage.len(), 12);
        assert!(usage.values().all(|u| u.count == 2), "usage {:?}", usage);
        clear_tree(&solid.0);
    }

    #[test]
    fn closed_shell_wire_is_closed() {
        let b = TopoBuilder::new();
        let edges = [
            b.make_edge_segment(&GpPnt::new(0.0, 0.0, 0.0), &GpPnt::new(1.0, 0.0, 0.0)),
            b.make_edge_segment(&GpPnt::new(1.0, 0.0, 0.0), &GpPnt::new(1.0, 1.0, 0.0)),
            b.make_edge_segment(&GpPnt::new(1.0, 1.0, 0.0), &GpPnt::new(0.0, 1.0, 0.0)),
            b.make_edge_segment(&GpPnt::new(0.0, 1.0, 0.0), &GpPnt::new(0.0, 0.0, 0.0)),
        ];
        let wire = b.make_wire(&edges);
        assert!(shell_wire_is_closed(&wire));
        clear_tree(&wire.0);
    }

    #[test]
    fn open_wire_is_not_closed() {
        let b = TopoBuilder::new();
        let edges = [
            b.make_edge_segment(&GpPnt::new(0.0, 0.0, 0.0), &GpPnt::new(1.0, 0.0, 0.0)),
            b.make_edge_segment(&GpPnt::new(1.0, 0.0, 0.0), &GpPnt::new(1.0, 1.0, 0.0)),
        ];
        let wire = b.make_wire(&edges);
        assert!(!shell_wire_is_closed(&wire));
        clear_tree(&wire.0);
    }

    #[test]
    fn euler_of_face_with_hole_counts_holes() {
        use crate::builder_face::build_face_with_holes;
        // A single annulus face (outer square + inner square hole). The naive
        // V−E+F counts it as 8 − 8 + 1 = 1, but a disk with one hole has Euler
        // characteristic 0. The hole-aware face count (2 − wires per face)
        // gives 8 − 8 + 0 = 0.
        let b = TopoBuilder::new();
        let mk = |pts: &[GpPnt; 4]| -> Vec<Edge> {
            (0..4).map(|i| b.make_edge_segment(&pts[i], &pts[(i + 1) % 4])).collect()
        };
        let outer = [
            GpPnt::new(0.0, 0.0, 0.0),
            GpPnt::new(2.0, 0.0, 0.0),
            GpPnt::new(2.0, 2.0, 0.0),
            GpPnt::new(0.0, 2.0, 0.0),
        ];
        let hole = [
            GpPnt::new(0.5, 0.5, 0.0),
            GpPnt::new(0.5, 1.5, 0.0),
            GpPnt::new(1.5, 1.5, 0.0),
            GpPnt::new(1.5, 0.5, 0.0),
        ];
        let ring = build_face_with_holes(&mk(&outer), &[mk(&hole)]).expect("ring face");
        assert_eq!(wires_of_face_count(&ring.0), 2, "annulus has an outer loop and a hole");
        let shell = Shell(ring.0.clone());
        assert_eq!(
            shell_euler_characteristic(&shell),
            0,
            "an annulus face has Euler 0, not the naive 1"
        );
        clear_tree(&ring);
    }
}
