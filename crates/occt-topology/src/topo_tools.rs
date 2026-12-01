//! Complete topology traversal and classification — a fuller port of
//! `TopExp.hxx` / `TopTools.hxx` than the lightweight `topexp.rs` module.
//!
//! These helpers walk the real children tree of a `TShape`, uniquifying by
//! `TopoDS_Shape::IsSame` — `TShape` identity plus `Location`, like
//! `TopTools_ShapeMapHasher` — so shared edges/vertices appear once while moved
//! copies of one `TShape` stay apart — and mirror the OCCT `TopExp::MapShapes`,
//! `TopExp::FirstVertex/LastVertex`, `TopTools::MapOfShape` idioms.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::toploc::LocationKey;

use crate::abs::{Orientation, ShapeType};
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Face, TopoShape, Vertex, Wire};
use crate::tgeometry::GeometryRegistry;

/// Map every distinct sub-shape of the given types, keyed by type.
/// Mirrors `TopExp::MapShapes` (which also accepts an `Allocator`).
pub fn map_shapes(shape: &TopoShape, types: &[ShapeType]) -> HashMap<ShapeType, Vec<TopoShape>> {
    let mut out: HashMap<ShapeType, Vec<TopoShape>> = HashMap::new();
    for &t in types {
        out.entry(t).or_default();
    }
    let mut seen = HashSet::new();
    let mut stack = vec![shape.clone()];
    while let Some(s) = stack.pop() {
        // Key like `TopTools_ShapeMapHasher` (used by `TopTools_IndexedMapOfShape`
        // / `TopExp::MapShapes`): it hashes `TShape` and `Location` together, and
        // its `IsSame` test is `TShape` plus `Location` (`TopoDS_Shape.hxx:262-267`),
        // so a shared edge used Forward in one face and Reversed in another (e.g.
        // the box's 12 edges) counts once, while two occurrences of one `TShape`
        // under *different* locations (the two floors of a prism sweep, each a
        // moved copy of the generator face) stay two entries. The orientation is
        // carried on the returned shape view; a seam's two opposite-oriented
        // occurrences stay reachable through `edges_of_wire` (direct children),
        // which does not deduplicate.
        let key = (Arc::as_ptr(&s.tshape) as usize, s.location().key());
        if !seen.insert(key) {
            continue;
        }
        if types.contains(&s.shape_type()) {
            out.get_mut(&s.shape_type()).unwrap().push(s.clone());
        }
        for k in cumulated_children(&s).into_iter().rev() {
            stack.push(k);
        }
    }
    out
}

/// Every distinct sub-shape of `shape` in pre-order (root excluded, like
/// `TopExp_Explorer`). Includes all topological types.
pub fn all_subshapes(shape: &TopoShape) -> Vec<TopoShape> {
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    let mut stack = vec![shape.clone()];
    while let Some(s) = stack.pop() {
        // `TopoDS_Shape::IsSame`: `TShape` plus `Location` (see `map_shapes`).
        let key = (Arc::as_ptr(&s.tshape) as usize, s.location().key());
        if !seen.insert(key) {
            continue;
        }
        out.push(s.clone());
        for k in cumulated_children(&s).into_iter().rev() {
            stack.push(k);
        }
    }
    out
}

/// `isMoreComplex` (`TopExp_Explorer.cxx:32-35`): the `TopAbs_ShapeEnum` order
/// puts a more complex type *below* the target, so the explorer descends.
fn is_more_complex(ty: ShapeType, to_find: ShapeType) -> bool {
    (to_find as u8) > (ty as u8)
}

/// `shouldAvoid` (`TopExp_Explorer.cxx:26-29`): `TopAbs_SHAPE` disables the
/// filter.
fn should_avoid(ty: ShapeType, to_avoid: ShapeType) -> bool {
    to_avoid != ShapeType::Shape && to_avoid == ty
}

fn explorer_walk(root: &TopoShape, to_find: ShapeType, to_avoid: ShapeType, out: &mut Vec<TopoShape>) {
    // TopExp_Explorer keeps an explicit stack (TopExp_Explorer.cxx:110-172), so a
    // deep compound chain cannot exhaust the call stack here. Push children in
    // reverse to keep the recursive pre-order (first child visited first).
    let mut stack = vec![root.clone()];
    while let Some(s) = stack.pop() {
        let ty = s.shape_type();
        if ty == to_find {
            out.push(s);
            continue;
        }
        if !is_more_complex(ty, to_find) || should_avoid(ty, to_avoid) {
            continue;
        }
        for child in cumulated_children(&s).into_iter().rev() {
            stack.push(child);
        }
    }
}

/// `TopExp_Explorer(shape, ToFind, ToAvoid)` (`TopExp_Explorer.cxx:110-172`):
/// a depth-first walk that yields *every occurrence* of a node whose type is
/// `ToFind`, descending only into nodes of a more complex type. There is no
/// visited set - a shape reachable through two parents is yielded once per
/// parent, unlike [`map_shapes`] / [`all_subshapes`], which deduplicate.
/// Callers that must match OCCT's per-occurrence loop (`ShapeFix::SameParameter`,
/// `ShapeFix.cxx:112`) need this walk.
pub fn explorer_shapes_avoiding(
    shape: &TopoShape,
    to_find: ShapeType,
    to_avoid: ShapeType,
) -> Vec<TopoShape> {
    let mut out = Vec::new();
    explorer_walk(shape, to_find, to_avoid, &mut out);
    out
}

/// `TopExp_Explorer(shape, ToFind)` (`toAvoid = TopAbs_SHAPE`).
pub fn explorer_shapes(shape: &TopoShape, to_find: ShapeType) -> Vec<TopoShape> {
    explorer_shapes_avoiding(shape, to_find, ShapeType::Shape)
}

/// `TopTools_ShapeMapHasher` key (`TopTools_ShapeMapHasher.hxx:44-52`): the
/// `TShape` address together with the `TopLoc_Location` value, which is the
/// equality `TopoDS_Shape::IsSame` tests (`TopoDS_Shape.hxx:262-267`). Two
/// occurrences of one `TShape` under different locations are distinct keys, as
/// in OCCT; the orientation is *not* part of the key.
pub type ShapeMapKey = (usize, LocationKey);

/// [`ShapeMapKey`] of one shape occurrence.
pub fn shape_map_key(s: &TopoShape) -> ShapeMapKey {
    (GeometryRegistry::shape_key(s), s.location().key())
}

/// `NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>>`
/// keyed the way `TopTools_ShapeMapHasher` keys it (orientation ignored): the
/// result of `TopExp::MapShapesAndAncestors` (`TopExp.cxx:80-121`).
///
/// Every sub-shape of type `TS` is visited first; each of its `TS` sub-shapes
/// gets the ancestor appended to its list, *once per occurrence* (a seam edge
/// under one face appears twice). Sub-shapes of type `TS` that live under no
/// `TA` are added afterwards with an empty ancestor list
/// (`TopExp.cxx:109-119`). Indices here are 0-based; the reference's are
/// 1-based.
#[derive(Default)]
pub struct AncestorMap {
    items: Vec<(TopoShape, Vec<TopoShape>)>,
    index: HashMap<ShapeMapKey, usize>,
}

impl AncestorMap {
    /// `TopExp::MapShapesAndAncestors(S, TS, TA, M)` (`TopExp.cxx:80-121`).
    pub fn map_shapes_and_ancestors(shape: &TopoShape, ts: ShapeType, ta: ShapeType) -> Self {
        let mut m = Self::default();
        // `cxx:89-107`: ancestors first, in explorer order.
        for anc in explorer_shapes(shape, ta) {
            for s in explorer_shapes(&anc, ts) {
                let i = Self::intern(&mut m, &s);
                m.items[i].1.push(anc.clone());
            }
        }
        // `cxx:109-119`: `TopExp_Explorer(S, TS, TA)`.
        for s in explorer_shapes_avoiding(shape, ts, ta) {
            Self::intern(&mut m, &s);
        }
        m
    }

    /// `M.Add(key, empty)` when the key is not bound yet, answering its index.
    fn intern(m: &mut Self, s: &TopoShape) -> usize {
        let key = shape_map_key(s);
        match m.index.get(&key) {
            Some(&i) => i,
            None => {
                m.items.push((s.clone(), Vec::new()));
                let i = m.items.len() - 1;
                m.index.insert(key, i);
                i
            }
        }
    }

    /// `M.Extent()`.
    pub fn length(&self) -> usize {
        self.items.len()
    }

    /// `M.FindKey(theIdx)`.
    pub fn find_key(&self, idx: usize) -> &TopoShape {
        &self.items[idx].0
    }

    /// `M(theIdx)`: the ancestor list, in insertion order.
    pub fn ancestors(&self, idx: usize) -> &[TopoShape] {
        &self.items[idx].1
    }

    /// `M.FindFromKey(theKey, theList)` (`false` when the key is unbound).
    pub fn find_from_key(&self, s: &TopoShape) -> Option<&[TopoShape]> {
        self.index.get(&shape_map_key(s)).map(|&i| &self.items[i].1[..])
    }

    /// `M.FindIndex(theKey)`: the 0-based index, or `None` for OCCT's `0`.
    pub fn find_index(&self, s: &TopoShape) -> Option<usize> {
        self.index.get(&shape_map_key(s)).copied()
    }

    /// `M(theIdx)`: the ancestor list as a mutable reference
    /// (`NCollection_IndexedDataMap::operator()`, used by
    /// `LocOpe_BuildWires::Perform` to drop consumed edges,
    /// `LocOpe_BuildWires.cxx:206-222`).
    pub fn change_ancestors(&mut self, idx: usize) -> &mut Vec<TopoShape> {
        &mut self.items[idx].1
    }
}

/// `TopoDS_Shape::IsSame` (`TopoDS_Shape.hxx:262-267`): same `TShape`, same
/// location; the orientation is ignored. OCCT's `MyShape` comparison inside
/// `NCollection_*Map<TopoDS_Shape, TopTools_ShapeMapHasher>` reducers.
pub fn is_same_occurrence(a: &TopoShape, b: &TopoShape) -> bool {
    a.same_tshape(b) && a.location().is_equal(b.location())
}

/// `TopoDS_Iterator(S, false)` (`TopoDS_Iterator.cxx:38-55`): the direct
/// children with the parent's location moved into them and their own
/// orientations kept (`theCumOri = false`, `theCumLoc` left at its `true`
/// default).
pub fn children_keep_orientation(s: &TopoShape) -> Vec<TopoShape> {
    let stored = s.tshape.read().expect("poisoned TShape lock").children.clone();
    if s.location().is_identity() {
        return stored;
    }
    let parent_loc = s.location().clone();
    stored
        .into_iter()
        .map(|mut child| {
            child.move_location(&parent_loc);
            child
        })
        .collect()
}

/// `TopExp::MapShapesAndAncestors` (`TopExp.cxx:80-120`): every `TS` occurrence
/// under the `TA` ancestors of `shape` mapped to the list of those ancestors.
///
/// The list is appended once per `(ancestor, sub-shape)` occurrence pair
/// (`cxx:96-105`), so an edge met twice under one face appears twice — this is
/// the non-unique variant; use [`map_shapes_and_unique_ancestors`] for
/// `TopExp::MapShapesAndUniqueAncestors` (`cxx:124-177`). Keys are
/// [`ShapeMapKey`] (`TopTools_ShapeMapHasher`). Sub-shapes that sit under no
/// ancestor are inserted with an empty list by the trailing
/// `TopExp_Explorer(shape, TS, TA)` pass (`cxx:110-119`).
pub fn map_shapes_and_ancestors(
    shape: &TopoShape,
    ts: ShapeType,
    ta: ShapeType,
) -> HashMap<ShapeMapKey, Vec<TopoShape>> {
    let mut map: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
    map_shapes_and_ancestors_into(shape, ts, ta, &mut map);
    map
}

/// `TopExp::MapShapesAndAncestors` with the in/out map of the OCCT signature
/// (`TopExp.cxx:80-120`, `M` appended to, never reset). Callers that run the
/// three `(VERTEX, EDGE)` / `(VERTEX, FACE)` / `(EDGE, FACE)` passes over one
/// solid share a single map exactly as `BOPAlgo_Builder_3.cxx:770-772` does.
pub fn map_shapes_and_ancestors_into(
    shape: &TopoShape,
    ts: ShapeType,
    ta: ShapeType,
    map: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
) {
    for anc in explorer_shapes(shape, ta) {
        for sub in explorer_shapes(&anc, ts) {
            map.entry(shape_map_key(&sub)).or_default().push(anc.clone());
        }
    }
    for sub in explorer_shapes_avoiding(shape, ts, ta) {
        map.entry(shape_map_key(&sub)).or_default();
    }
}

/// `TopExp::MapShapesAndUniqueAncestors` (`TopExp.cxx:124-177`): the same walk,
/// but an ancestor already present in a sub-shape's list is not appended again
/// (`cxx:149-161`). `use_orientation` selects the comparison: `false` tests
/// `IsSame` (`cxx:156`), `true` tests `IsEqual`, i.e. orientation included
/// (`cxx:156`).
pub fn map_shapes_and_unique_ancestors(
    shape: &TopoShape,
    ts: ShapeType,
    ta: ShapeType,
    use_orientation: bool,
) -> HashMap<ShapeMapKey, Vec<TopoShape>> {
    let mut map: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
    map_shapes_and_unique_ancestors_into(shape, ts, ta, use_orientation, &mut map);
    map
}

/// [`map_shapes_and_unique_ancestors`] with the in/out map of the OCCT
/// signature (`TopExp.cxx:124-177`).
pub fn map_shapes_and_unique_ancestors_into(
    shape: &TopoShape,
    ts: ShapeType,
    ta: ShapeType,
    use_orientation: bool,
    map: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
) {
    for anc in explorer_shapes(shape, ta) {
        for sub in explorer_shapes(&anc, ts) {
            let list = map.entry(shape_map_key(&sub)).or_default();
            let already = list.iter().any(|x| {
                if use_orientation {
                    is_equal(x, &anc)
                } else {
                    is_same_occurrence(x, &anc)
                }
            });
            if !already {
                list.push(anc.clone());
            }
        }
    }
    for sub in explorer_shapes_avoiding(shape, ts, ta) {
        map.entry(shape_map_key(&sub)).or_default();
    }
}

/// Per-type occurrence counts (distinct shapes), root included. Mirrors
/// `TopExp::MapShapes` per type, including its stop-at-match rule for
/// `COMPOUND`.
pub fn shape_counts(shape: &TopoShape) -> HashMap<ShapeType, usize> {
    // `TopExp::MapShapes(S, T, M)` is `TopExp_Explorer(S, T)` feeding an
    // `IndexedMap` (`TopExp.cxx:35-45`), so the count per type is the number of
    // *distinct* (`IsSame`) occurrences the explorer yields. The explorer stops
    // at a node whose type matches `ToFind` instead of descending into it
    // (`TopExp_Explorer.cxx:135-146`), which for `T = COMPOUND` yields the root
    // compound and nothing nested inside it - a compound can only be a child of
    // another compound, so `C` is 1 when the root is a compound and 0 otherwise.
    // A plain sub-tree walk would count nested compounds and disagree with the
    // reference census.
    let mut out = HashMap::new();
    for &t in &[
        ShapeType::Vertex,
        ShapeType::Edge,
        ShapeType::Wire,
        ShapeType::Face,
        ShapeType::Shell,
        ShapeType::Solid,
        ShapeType::CompSolid,
        ShapeType::Compound,
    ] {
        let mut seen = HashSet::new();
        let mut n = 0usize;
        for s in explorer_shapes(shape, t) {
            if seen.insert(shape_map_key(&s)) {
                n += 1;
            }
        }
        out.insert(t, n);
    }
    out
}

/// Per-type occurrence counts (every use of a shared sub-shape counted again),
/// root included. This is the census of a plain `TopoDS_Iterator` walk, i.e. what
/// a writer sees when it lays the shape out: `TopExp::MapShapes` above answers
/// how many *distinct* shapes exist, this answers how many times they are used.
/// The gap between the two is the amount of sub-shape sharing the shape carries,
/// and it is what turns into duplicated STEP/IGES entities when a writer does not
/// bind its results per `TShape` (`TopoDSToStep_Tool::Bind`).
pub fn shape_occurrences(shape: &TopoShape) -> HashMap<ShapeType, usize> {
    fn walk(s: &TopoShape, out: &mut HashMap<ShapeType, usize>) {
        *out.entry(s.shape_type()).or_insert(0) += 1;
        let children = {
            let ts = s.tshape.read().expect("poisoned TShape lock");
            ts.children.clone()
        };
        for c in &children {
            walk(c, out);
        }
    }
    let mut out = HashMap::new();
    walk(shape, &mut out);
    out
}

/// Distinct sub-shapes of one type.
pub fn shapes_of(shape: &TopoShape, t: ShapeType) -> Vec<TopoShape> {
    map_shapes(shape, &[t]).remove(&t).unwrap_or_default()
}

/// Distinct vertices of `shape`.
pub fn vertices_of(shape: &TopoShape) -> Vec<Vertex> {
    shapes_of(shape, ShapeType::Vertex).into_iter().map(Vertex).collect()
}

/// Distinct edges of `shape`.
pub fn edges_of(shape: &TopoShape) -> Vec<Edge> {
    shapes_of(shape, ShapeType::Edge).into_iter().map(Edge).collect()
}

/// Distinct wires of `shape`.
pub fn wires_of(shape: &TopoShape) -> Vec<Wire> {
    shapes_of(shape, ShapeType::Wire).into_iter().map(Wire).collect()
}

/// Distinct faces of `shape`.
pub fn faces_of(shape: &TopoShape) -> Vec<Face> {
    shapes_of(shape, ShapeType::Face).into_iter().map(Face).collect()
}

/// Direct child wires of a face (the face's boundary wires).
pub fn wires_of_face(face: &Face) -> Vec<Wire> {
    cumulated_children(&face.0)
        .into_iter()
        .filter(|s| s.shape_type() == ShapeType::Wire)
        .map(Wire)
        .collect()
}

/// Direct child edges of a wire, with `TopoDS_Iterator` Compose so a reversed
/// parent wire yields reversed edge views. Does not uniquify: a seam edge
/// stored twice (Forward and Reversed) is returned twice.
pub fn edges_of_wire(wire: &Wire) -> Vec<Edge> {
    cumulated_children(&wire.0)
        .into_iter()
        .filter(|s| s.shape_type() == ShapeType::Edge)
        .map(Edge)
        .collect()
}

/// The two endpoint vertices of an edge (`TopExp::FirstVertex` / `LastVertex`,
/// `CumOri = false`). First is the child stored `FORWARD`; last is `REVERSED`.
///
/// `TopExp::Vertices` walks the edge with `TopoDS_Iterator(E, CumOri)` whose
/// `theCumLoc` defaults to `Standard_True` (`TopoDS_Iterator.hxx:33-38`), so the
/// edge location is folded into each child before the orientation is read. An
/// edge under a located face therefore answers placed vertices, not the stored
/// ones.
pub fn edge_vertices(edge: &Edge) -> (Option<Vertex>, Option<Vertex>) {
    let stored = children_keep_orientation(&edge.0);
    let verts: Vec<TopoShape> = stored
        .into_iter()
        .filter(|s| s.shape_type() == ShapeType::Vertex)
        .collect();
    let first = verts
        .iter()
        .find(|s| s.orientation() == Orientation::Forward)
        .cloned()
        .map(Vertex);
    let last = verts
        .iter()
        .find(|s| s.orientation() == Orientation::Reversed)
        .cloned()
        .map(Vertex);
    if first.is_some() || last.is_some() {
        return (first, last);
    }
    // Vertices added without FORWARD/REVERSED storage (pre-MakeEdge write).
    let first = verts.first().cloned().map(Vertex);
    let last = verts.get(1).or_else(|| verts.last()).cloned().map(Vertex);
    (first, last)
}

/// `TopExp::CommonVertex(E1, E2, V)` (`TopExp.cxx:323-340`): the first endpoint
/// of `E1` that is also an endpoint of `E2`, `None` for OCCT's `return false`.
pub fn common_vertex(e1: &Edge, e2: &Edge) -> Option<TopoShape> {
    let (f1, l1) = edge_vertices(e1);
    let (f2, l2) = edge_vertices(e2);
    let (f1, l1) = (f1?, l1?);
    let (f2, l2) = (f2?, l2?);
    if is_same(&f1.0, &f2.0) || is_same(&f1.0, &l2.0) {
        return Some(f1.0);
    }
    if is_same(&l1.0, &f2.0) || is_same(&l1.0, &l2.0) {
        return Some(l1.0);
    }
    None
}

/// `TopExp::Vertices(W, Vfirst, Vlast)` (`TopExp.cxx:255-318`): the two
/// boundary vertices of a wire, or the seam vertex twice on a closed wire.
///
/// `TopoDS_Iterator it(W)` is not cumulative, so each edge contributes its
/// *stored* `FORWARD` / `REVERSED` vertices, swapped when the edge itself is
/// `REVERSED` (`cxx:266-273`); the pair is then re-oriented explicitly
/// (`cxx:275-276`) and toggled in and out of `vmap`, keyed by
/// `TopTools_ShapeMapHasher` (`cxx:277-284`).
///
/// `(None, None)` is the OCCT pair of null vertices: the empty map of a
/// 0- or >2-extent map (`cxx:297-318` fills neither). Note that two null
/// `TopoDS_Shape`s are `IsSame` in OCCT, which is why a wire whose map is
/// neither empty nor of extent 2 reads as closed to `V1.IsSame(V2)`.
pub fn wire_vertices(w: &Wire) -> (Option<Vertex>, Option<Vertex>) {
    let mut vmap: Vec<(Vertex, Orientation)> = Vec::new();
    let mut last_end: Option<Vertex> = None;
    for child in cumulated_children(&w.0) {
        // `TopoDS::Edge(it.Value())` (`cxx:265`): only edges take part.
        if child.shape_type() != ShapeType::Edge {
            continue;
        }
        let edge = Edge(child);
        let (stored_first, stored_last) = edge_vertices(&edge);
        let (v1, v2) = if edge.0.orientation() == Orientation::Reversed {
            (stored_last, stored_first)
        } else {
            (stored_first, stored_last)
        };
        // `V1.Orientation(FORWARD); V2.Orientation(REVERSED);` (`cxx:275-276`).
        let v1 = v1.map(|mut v| {
            v.0.set_orientation(Orientation::Forward);
            v
        });
        let v2 = v2.map(|mut v| {
            v.0.set_orientation(Orientation::Reversed);
            v
        });
        // `vmap.Add` returns false for a bound key, which then removes it.
        if let Some(v) = &v1 {
            toggle_vertex(&mut vmap, v);
        }
        if let Some(v) = &v2 {
            toggle_vertex(&mut vmap, v);
        }
        last_end = v2;
    }
    // `if (vmap.IsEmpty())` (`cxx:288-296`): closed, the last `V2` twice.
    if vmap.is_empty() {
        return match last_end {
            Some(v) => {
                let mut first = v.clone();
                first.0.set_orientation(Orientation::Forward);
                let mut last = v;
                last.0.set_orientation(Orientation::Reversed);
                (Some(first), Some(last))
            }
            None => (None, None),
        };
    }
    // `else if (vmap.Extent() == 2)` (`cxx:297-318`): the FORWARD key is the
    // first vertex, the REVERSED key the last.
    if vmap.len() != 2 {
        return (None, None);
    }
    let first = vmap
        .iter()
        .find(|(v, _)| v.0.orientation() == Orientation::Forward)
        .map(|(v, _)| v.clone());
    let last = vmap
        .iter()
        .find(|(v, _)| v.0.orientation() == Orientation::Reversed)
        .map(|(v, _)| v.clone());
    (first, last)
}

/// `NCollection_Map::Add` returning false for a bound key, followed by
/// `Remove` (`TopExp.cxx:277-284`).
fn toggle_vertex(vmap: &mut Vec<(Vertex, Orientation)>, v: &Vertex) {
    let key = shape_map_key(&v.0);
    match vmap
        .iter()
        .position(|(kept, _)| shape_map_key(&kept.0) == key)
    {
        Some(i) => {
            vmap.remove(i);
        }
        None => vmap.push((v.clone(), v.0.orientation())),
    }
}

/// `TopoDS_Shape::IsSame` (`TopoDS_Shape.hxx:262-267`): same `TShape` and same
/// `TopLoc_Location`; the orientation is not compared.
///
/// This is the comparison behind `TopTools_ShapeMapHasher`
/// (`TopTools_ShapeMapHasher.hxx:30-38`) and therefore behind every
/// `TopTools_MapOfShape` / `TopTools_IndexedMapOfShape` /
/// `TopTools_DataMapOfShape*`, as well as the explicit `a.IsSame(b)` calls of
/// the ported algorithms. Two occurrences of one `TShape` at different
/// locations (the translated top of a prism reusing the bottom edge `TShape`)
/// are *not* the same. Use [`is_equal`] when the orientation participates and
/// [`TopoShape::same_tshape`] for the bare `TShape` handle.
pub fn is_same(a: &TopoShape, b: &TopoShape) -> bool {
    is_same_occurrence(a, b)
}

/// `TopoDS_Shape::IsEqual` (`TopoDS_Shape.hxx:276-280`): same TShape, same
/// location and same orientation.
pub fn is_equal(a: &TopoShape, b: &TopoShape) -> bool {
    a.same_tshape(b) && a.orientation() == b.orientation() && a.location().is_equal(b.location())
}

/// Location of a vertex from the geometry side-table (`BRep_Tool::Pnt`).
pub fn vertex_position(v: &Vertex) -> GpPnt {
    GeometryRegistry::global().vertex_point(&v.0)
}

/// Number of distinct shapes of each type under `shape` (verbose form).
pub fn count_types(shape: &TopoShape) -> Vec<(ShapeType, usize)> {
    let mut v: Vec<(ShapeType, usize)> = shape_counts(shape).into_iter().collect();
    v.sort_by_key(|(t, _)| *t as u8);
    v
}

/// A wire is closed if its edges chain end-to-end (each edge's end equals the
/// next edge's start, in child order) and the last edge's end returns to the
/// first edge's start. Mirrors the ordered `TopExp` convention; edges stored
/// in reversed order relative to the wire traversal will read as open.
pub fn wire_is_closed(wire: &Wire) -> bool {
    let edges = edges_of_wire(wire);
    if edges.len() < 3 {
        return false;
    }
    let mut prev_end: Option<GpPnt> = None;
    for e in &edges {
        let (a, b) = edge_vertices(e);
        let (Some(a), Some(b)) = (a, b) else { return false };
        let pa = vertex_position(&a);
        let pb = vertex_position(&b);
        if let Some(pe) = prev_end {
            if pa.distance(&pe) > 1e-9 {
                return false;
            }
        }
        prev_end = Some(pb);
    }
    if let (Some(first), Some(pe)) = (edges.first(), prev_end) {
        let (a, _) = edge_vertices(first);
        return a.map_or(false, |a| vertex_position(&a).distance(&pe) < 1e-9);
    }
    false
}

/// Structural sanity: every vertex child sits on its parent edge, every edge
/// child on its parent wire, every wire on a face, every face on a shell,
/// every shell on a solid. Mirrors `BRepCheck_Analyser`'s basic pass.
pub fn structure_is_valid(shape: &TopoShape) -> bool {
    fn valid_child(parent: ShapeType, child: ShapeType) -> bool {
        matches!(
            (parent, child),
            (ShapeType::Compound, _)
                | (ShapeType::Wire, ShapeType::Edge)
                | (ShapeType::Face, ShapeType::Wire)
                | (ShapeType::Shell, ShapeType::Face)
                | (ShapeType::Solid, ShapeType::Shell)
                | (ShapeType::Edge, ShapeType::Vertex)
        )
    }
    let mut stack = vec![shape.clone()];
    let mut seen = HashSet::new();
    while let Some(s) = stack.pop() {
        if !seen.insert(Arc::as_ptr(&s.tshape)) {
            continue;
        }
        let parent = s.shape_type();
        for k in cumulated_children(&s) {
            let child = k.shape_type();
            if !valid_child(parent, child) {
                return false;
            }
            stack.push(k);
        }
    }
    true
}
