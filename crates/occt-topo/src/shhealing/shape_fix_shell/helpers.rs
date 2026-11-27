//! Shared helpers for `ShapeFix_Shell` orientation (`ShapeFix_Shell.cxx`).

use std::collections::{HashMap, HashSet};

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, TopoShape};
use crate::topo_tools::{explorer_shapes, is_same, shape_map_key, ShapeMapKey};

/// One oriented edge occurrence on a face (`TopExp_Explorer(face, EDGE)`).
#[derive(Clone)]
pub(super) struct EdgeUse {
    pub key: ShapeMapKey,
    #[allow(dead_code)]
    pub shape: TopoShape,
    pub forward: bool,
    pub reversed: bool,
}

#[derive(Clone)]
pub(super) struct FaceRec {
    pub shape: TopoShape,
    pub edges: Vec<EdgeUse>,
}

/// Faces of `shell` with `TopoDS_Iterator` orientation composition
/// (`cumOri = true`). Location stays on the shell: STEP faces carry an
/// identity location, and `B.Add` onto the replacement shell stores the
/// composed orientation as the child's own.
pub(super) fn composed_faces(shell: &TopoShape) -> Vec<TopoShape> {
    let parent = shell.orientation();
    let stored = shell
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone();
    stored
        .into_iter()
        .filter(|c| c.shape_type() == ShapeType::Face)
        .map(|mut c| {
            c.set_orientation(Orientation::compose(parent, c.orientation()));
            c
        })
        .collect()
}

pub(super) fn face_edge_uses(face: &TopoShape) -> Vec<EdgeUse> {
    let mut out = Vec::new();
    for e in explorer_shapes(face, ShapeType::Edge) {
        let o = e.orientation();
        out.push(EdgeUse {
            key: shape_map_key(&e),
            shape: e.clone(),
            forward: o == Orientation::Forward,
            reversed: o == Orientation::Reversed,
        });
    }
    out
}

pub(super) fn face_rec(shape: TopoShape) -> FaceRec {
    let edges = face_edge_uses(&shape);
    FaceRec { shape, edges }
}

/// `GetFreeEdges` (`ShapeFix_Shell.cxx:178-197`): XOR fold of edge occurrences
/// over faces; returns whether any free edge remains.
pub(super) fn get_free_edges(shape: &TopoShape) -> (bool, Vec<TopoShape>) {
    let mut map: Vec<TopoShape> = Vec::new();
    for face in explorer_shapes(shape, ShapeType::Face) {
        for edge in explorer_shapes(&face, ShapeType::Edge) {
            match map.iter().position(|e| is_same(e, &edge)) {
                Some(i) => {
                    map.remove(i);
                }
                None => map.push(edge),
            }
        }
    }
    (!map.is_empty(), map)
}

/// Build edge -> face indices for `GetConnectedFaceGroups` / orientation.
pub(super) fn edge_face_index(faces: &[FaceRec]) -> HashMap<ShapeMapKey, Vec<usize>> {
    let mut edge_faces: HashMap<ShapeMapKey, Vec<usize>> = HashMap::new();
    for (fi, face) in faces.iter().enumerate() {
        for e in &face.edges {
            let slot = edge_faces.entry(e.key.clone()).or_default();
            if !slot.contains(&fi) {
                slot.push(fi);
            }
        }
    }
    edge_faces
}

/// Connected face groups sorted largest-first
/// (`GetConnectedFaceGroups`, `ShapeFix_Shell.cxx:206-297`).
pub(super) fn connected_face_groups(
    faces: &[FaceRec],
    edge_faces: &HashMap<ShapeMapKey, Vec<usize>>,
) -> Vec<Vec<usize>> {
    let mut visited = vec![false; faces.len()];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for start in 0..faces.len() {
        if visited[start] {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut group = Vec::new();
        while let Some(cur) = stack.pop() {
            group.push(cur);
            for e in &faces[cur].edges {
                if let Some(neigh) = edge_faces.get(&e.key) {
                    for &n in neigh {
                        if !visited[n] {
                            visited[n] = true;
                            stack.push(n);
                        }
                    }
                }
            }
        }
        // Insert sorted by length descending (`cxx:275-293`).
        let mut inserted = false;
        for i in 0..groups.len() {
            if group.len() > groups[i].len() {
                groups.insert(i, group.clone());
                inserted = true;
                break;
            }
        }
        if !inserted {
            groups.push(group);
        }
    }
    groups
}

/// A non-degenerate edge whose ancestor list holds exactly one face is a free
/// boundary (`ShapeFix_Shell.cxx:1455-1466`).
pub(super) fn shell_has_free_edge(shell: &TopoShape) -> bool {
    let mut ancestors: HashMap<ShapeMapKey, usize> = HashMap::new();
    for f in composed_faces(shell) {
        for w in cumulated_children(&f) {
            if w.shape_type() != ShapeType::Wire {
                continue;
            }
            for e in cumulated_children(&w) {
                if e.shape_type() != ShapeType::Edge {
                    continue;
                }
                if BRepTool::is_degenerated(&Edge(e.clone())) {
                    continue;
                }
                *ancestors.entry(shape_map_key(&e)).or_insert(0) += 1;
            }
        }
    }
    ancestors.values().any(|&n| n == 1)
}

/// `ShapeAnalysis_Shell::CheckOrientedShells` free-edge set
/// (`ShapeAnalysis_Shell.cxx:72-130`, `:170-206`).
pub(super) fn shell_analysis_has_free_edges(shell: &TopoShape) -> bool {
    let mut dirs: HashSet<ShapeMapKey> = HashSet::new();
    let mut revs: HashSet<ShapeMapKey> = HashSet::new();
    let mut bads: HashSet<ShapeMapKey> = HashSet::new();
    for edge in cumulated_children(shell) {
        if edge.shape_type() != ShapeType::Edge {
            continue;
        }
        if BRepTool::is_degenerated(&Edge(edge.clone())) {
            continue;
        }
        let key = shape_map_key(&edge);
        match edge.orientation() {
            Orientation::Forward => {
                if !dirs.insert(key.clone()) {
                    bads.insert(key);
                }
            }
            Orientation::Reversed => {
                if !revs.insert(key.clone()) {
                    bads.insert(key);
                }
            }
            _ => {}
        }
    }
    dirs.iter().any(|k| !revs.contains(k) && !bads.contains(k))
        || revs.iter().any(|k| !dirs.contains(k) && !bads.contains(k))
}

pub(super) fn empty_shell() -> TopoShape {
    let sh = TopoShape::new(ShapeType::Shell);
    sh.set_free(true);
    sh
}

pub(super) fn add_face_to_shell(shell: &mut TopoShape, face: &TopoShape) {
    let builder = crate::builder::TopoBuilder::new();
    if !shell.free() {
        shell.set_free(true);
    }
    builder.add(shell, face);
}

pub(super) fn shell_face_count(shell: &TopoShape) -> (usize, Option<TopoShape>) {
    let mut num = 0usize;
    let mut last: Option<TopoShape> = None;
    // `TopoDS_Iterator(nshell, false)` (`cxx:575`, `:597`): no cumOri.
    let children = shell
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone();
    for c in children {
        if c.shape_type() == ShapeType::Face {
            num += 1;
            last = Some(c);
        }
    }
    (num, last)
}

/// First child of `nshell` (`TopoDS_Iterator(nshell, false).Value()`,
/// `ShapeFix_Shell.cxx:577-578`): the face the single-face shell rollback
/// moves back to the unconnected sequence.
pub(super) fn shell_first_face(shell: &TopoShape) -> Option<TopoShape> {
    let children = shell
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone();
    children
        .into_iter()
        .find(|c| c.shape_type() == ShapeType::Face)
}

