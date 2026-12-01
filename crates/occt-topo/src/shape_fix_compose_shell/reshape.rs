//! ShapeBuild_ReShape equivalence: `Apply` / `applyImpl`
//! (`ShapeBuild_ReShape.cxx:191-324`) plus ShapeFix_ComposeShell::ApplyContext
//! (`ShapeFix_ComposeShell.cxx:382-446`).

use std::collections::HashMap;

use crate::abs::{Orientation, ShapeType};
use crate::builder::TopoBuilder;
use crate::brep_tool::BRepTool;
use occt_core::gp::GpPnt;
pub use crate::shape_empty_copied::{empty_copied_edge, empty_copied_face};
use crate::shape_empty_copied::{copy_edge_geom, copy_face_geom};
use crate::shape::{Edge, TopoShape, Vertex};
use crate::topo_tools::ShapeMapKey;
use occt_core::toploc::TopLocLocation;

use super::wire_segment::WireSegment;

/// ShapeBuild_ReShape substitution interface.
pub trait ReShape {
    /// `ShapeBuild_ReShape::Apply(shape)` (`ShapeBuild_ReShape.cxx:191-196` ->
    /// `applyImpl` `:200-324` with `until = TopAbs_SHAPE`): the recorded
    /// replacement of `s` when there is one, otherwise `s` rebuilt from its
    /// replaced sub-shapes.
    fn apply(&mut self, s: &TopoShape) -> TopoShape;
    /// ShapeBuild_ReShape::Replace: record a substitution. OCCT keys its
    /// TopTools_ShapeMapHasher by IsSame, i.e. by TShape identity.
    fn replace(&mut self, old: &TopoShape, new: &TopoShape);
    /// `ShapeBuild_ReShape::IsRecorded`.
    fn is_recorded(&self, _s: &TopoShape) -> bool {
        false
    }
    /// `ShapeBuild_ReShape::Value`.
    fn value(&self, _s: &TopoShape) -> Option<TopoShape> {
        None
    }
}

/// ReShape with no registered substitutions.
pub struct IdentityReShape;

impl ReShape for IdentityReShape {
    fn apply(&mut self, s: &TopoShape) -> TopoShape {
        s.clone()
    }
    fn replace(&mut self, _old: &TopoShape, _new: &TopoShape) {}
}

/// Minimal ShapeBuild_ReShape: the direct old->new bindings recorded by
/// Replace, plus `applyImpl`'s rebuild (`ShapeBuild_ReShape.cxx:200-324`) of a
/// shape whose direct sub-shapes were replaced.
///
/// The rebuild is what ComposeShell relies on: `SplitWire` empty-copies the
/// endpoint of the first edge it splits and records `Replace(prevV, fV)`
/// (`ShapeFix_ComposeShell.cxx:1262-1296`), so *every other* edge that used
/// the original vertex has to come back rebuilt onto the copy - that is what
/// keeps the split wire closed and lets `CollectWires` join the pieces
/// (`cxx:2119-2126` applies the context to every wire of the sequence right
/// after `SplitByLine`).
#[derive(Default, Clone)]
pub struct MapReShape {
    /// `BRepTools_ReShape::myMap` (`BRepTools_ReShape.hxx:239-240`) is a
    /// `NCollection_DataMap<TopoDS_Shape, TReplacement, TopTools_ShapeMapHasher>`:
    /// it stores the **key shape** and the replacement. The key shape must be
    /// kept alive, otherwise the `TopTools_ShapeMapHasher` key (the TShape
    /// address, `TopTools_ShapeMapHasher.cxx:22-26`) becomes dangling and a
    /// later shape allocated in the freed slot would be read as the replaced
    /// one (a stale edge key matching a Face defeated the edge count of
    /// `ShapeFix_ComposeShell::ApplyContext`, `cxx:415-442`). Storing the pair
    /// keeps the same lifetime as OCCT.
    map: HashMap<ShapeMapKey, (TopoShape, TopoShape)>,
    /// `BRepTools_ReShape::Remove(shape)` (`BRepTools_ReShape.cxx:137-142`):
    /// the shape is bound to a *null* replacement, and `Apply` answers a null
    /// shape for it, so a rebuild drops it from its parent (`applyImpl`'s
    /// `if (newsh.IsNull()) continue`, `ShapeBuild_ReShape.cxx:225-229`).
    /// `BRepBuilderAPI_Sewing::FaceAnalysis` is the caller that needs it
    /// (`BRepBuilderAPI_Sewing.cxx:2562`).
    ///
    /// The removed shape itself is kept as the value: OCCT's `NCollection_DataMap`
    /// holds the `TopoDS_Shape` key, so the `TShape` stays alive for as long as
    /// the binding does. Dropping it here would leave the address-based
    /// `ShapeMapKey` dangling - a later vertex allocated in the freed slot then
    /// reads as removed and `Apply` drops it from its parent's rebuild (a
    /// single-vertex edge, which is exactly what broke `bearing.iges`).
    removed: HashMap<ShapeMapKey, TopoShape>,
    /// `BRepTools_ReShape::myConsiderLocation` (`BRepTools_ReShape.hxx:252`,
    /// ctor `cxx:143`): when true, Replace/Value/IsRecorded strip the location
    /// from the map key and Value/Status re-apply the query location
    /// (`BRepTools_ReShape.cxx:188-194`, `:216-220`, `:238-276`, `:333-385`).
    consider_location: bool,
}

impl MapReShape {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepTools_ReShape::ModeConsiderLocation` (`BRepTools_ReShape.hxx:136`).
    pub fn mode_consider_location(&self) -> bool {
        self.consider_location
    }

    /// `BRepTools_ReShape::ModeConsiderLocation()` assign (`hxx:136`).
    pub fn set_mode_consider_location(&mut self, on: bool) {
        self.consider_location = on;
    }

    /// `BRepTools_ReShape::Clear` (`BRepTools_ReShape.cxx:148-152`).
    pub fn clear(&mut self) {
        self.map.clear();
        self.removed.clear();
    }

    /// `BRepTools_ReShape::Remove` (`BRepTools_ReShape.cxx:137-142`).
    pub fn remove(&mut self, s: &TopoShape) {
        let mut shape = s.clone();
        if shape.orientation() == Orientation::Reversed {
            shape.reverse();
        } else if matches!(shape.orientation(), Orientation::Internal | Orientation::External) {
            shape.set_orientation(Orientation::Forward);
        }
        if self.consider_location {
            shape.set_location(&TopLocLocation::identity());
        }
        self.removed.insert(key(&shape), shape.clone());
    }

    /// `TopoDS_Shape::IsNull()` of the replacement recorded for `s`.
    pub fn is_removed(&self, s: &TopoShape) -> bool {
        self.removed.contains_key(&self.lookup_key(s))
    }

    /// `Apply(shape)` answering the null shape as `None` (`ShapeBuild_ReShape.
    /// cxx:180-186`).
    pub fn apply_option(&mut self, s: &TopoShape) -> Option<TopoShape> {
        self.apply_impl(s, ShapeType::Shape, &mut Vec::new())
    }

    /// `ShapeBuild_ReShape::Apply(shape, until)` (`ShapeBuild_ReShape.cxx` 2-arg
    /// / `applyImpl` stop when `st >= until`).
    pub fn apply_until(&mut self, s: &TopoShape, until: ShapeType) -> TopoShape {
        self.apply_impl(s, until, &mut Vec::new())
            .unwrap_or_else(|| s.clone())
    }

    /// `BRepTools_ReShape::Replace` (`BRepTools_ReShape.cxx:164-209`), as an
    /// inherent door so callers do not need the [`ReShape`] trait in scope.
    pub fn replace(&mut self, old: &TopoShape, new: &TopoShape) {
        <Self as ReShape>::replace(self, old, new);
    }

    /// `BRepTools_ReShape::IsRecorded`.
    pub fn is_recorded(&self, s: &TopoShape) -> bool {
        <Self as ReShape>::is_recorded(self, s)
    }

    /// `BRepTools_ReShape::Value`.
    pub fn value(&self, s: &TopoShape) -> Option<TopoShape> {
        <Self as ReShape>::value(self, s)
    }

    /// `ShapeBuild_ReShape::Apply(shape)` for a shape that is not removed.
    pub fn apply(&mut self, s: &TopoShape) -> TopoShape {
        <Self as ReShape>::apply(self, s)
    }

    /// `BRepTools_ReShape::myShapeToReplacement(shape).Result()`
    /// (`BRepTools_ReShape.cxx:346`): the replacement stored for `shape`, with
    /// no orientation adjustment — exactly what `Status` reads, as opposed to
    /// [`ReShape::value`] which is `Value`.
    pub fn recorded(&self, s: &TopoShape) -> Option<TopoShape> {
        self.map.get(&self.lookup_key(s)).map(|(_, new)| new.clone())
    }

    /// Map key for `s`, stripping location when [`Self::mode_consider_location`].
    fn lookup_key(&self, s: &TopoShape) -> ShapeMapKey {
        if self.consider_location {
            let mut stripped = s.clone();
            stripped.set_location(&TopLocLocation::identity());
            key(&stripped)
        } else {
            key(s)
        }
    }

    /// `BRepTools_ReShape::Status(shape, newsh, /*last=*/true)`
    /// (`BRepTools_ReShape.cxx:322-386`): `Some(last)` when the returned status
    /// is `> 0`, i.e. when a substitution for `shape` is recorded and its final
    /// representative differs from `shape`; `None` when the status is `0`
    /// (`cxx:339-343`, `:355-358`, `:374-377`).
    ///
    /// The traversal of `cxx:369` is `Apply(shape, TopAbs_SHAPE)` on the
    /// location-stripped key shape when `ModeConsiderLocation` is on;
    /// `cxx:380-385` re-applies the query's location in that mode
    /// (`ShapeFix_Shape.cxx:76-78`).
    pub fn status_last(&mut self, s: &TopoShape) -> Option<TopoShape> {
        let a_loc_sh = s.location().clone();
        let mut shape = s.clone();
        if self.consider_location {
            shape.set_location(&TopLocLocation::identity());
        }
        let stored = self.recorded(&shape)?; // `cxx:339-348`.
        if crate::topo_tools::is_equal(&stored, &shape) {
            return None; // `cxx:355-358`: newsh.IsEqual(shape) -> res = 0.
        }
        // `cxx:359-371`: when `last`, Apply if !IsPartner (mode on) / !IsSame.
        let mut newsh = stored;
        let need_apply = if self.consider_location {
            !newsh.same_tshape(&shape)
        } else {
            !crate::topo_tools::is_same(&newsh, &shape)
        };
        if need_apply {
            newsh = self.apply(&shape); // `cxx:369`.
            if crate::topo_tools::is_equal(&newsh, &shape) {
                return None; // `cxx:374-377`: res = 0.
            }
        }
        // `cxx:380-385`.
        if self.consider_location {
            let res_loc = if !newsh.location().is_identity() {
                a_loc_sh.multiplied(newsh.location())
            } else {
                a_loc_sh
            };
            newsh.set_location(&res_loc);
        }
        Some(newsh)
    }

    /// `ShapeBuild_ReShape::applyImpl` (`ShapeBuild_ReShape.cxx`): `in_flight` is
    /// OCCT's DFS cycle guard. `None` is OCCT's null shape. Stop when
    /// `st >= until` (`ShapeBuild_ReShape.cxx` 2-arg Apply).
    fn apply_impl(
        &mut self,
        s: &TopoShape,
        until: ShapeType,
        in_flight: &mut Vec<ShapeMapKey>,
    ) -> Option<TopoShape> {
        if s.is_null() {
            return Some(s.clone()); // `cxx:205-208`.
        }
        // `cxx:210-219`: a removed shape (`Value` answers a null replacement)
        // is returned as null.
        if self.is_removed(s) {
            return None;
        }
        // `cxx:210-226`: direct replacement first, `NULL` when removed.
        let new_shape = match self.value(s) {
            Some(v) => v,
            None => s.clone(),
        };
        if in_flight.contains(&key(s)) {
            return Some(new_shape);
        }
        // `ShapeBuild_ReShape.cxx:229-237`: IsPartner when ModeConsiderLocation,
        // else IsSame.
        let replaced = if self.consider_location {
            !new_shape.same_tshape(s)
        } else {
            !crate::topo_tools::is_same(&new_shape, s)
        };
        if replaced {
            // `cxx:228-237`: the modifications apply to the replacement as well.
            in_flight.push(key(s));
            let res = self.apply_impl(&new_shape, until, in_flight);
            in_flight.pop();
            return res;
        }
        let st = s.shape_type();
        // `if (aST >= theUntil) return aNewShape;` (ShapeBuild_ReShape applyImpl).
        if (st as i32) >= (until as i32) {
            return Some(new_shape);
        }
        if matches!(st, ShapeType::Vertex | ShapeType::Shape) {
            return Some(s.clone()); // `cxx:244-247`.
        }
        let children: Vec<TopoShape> = {
            let ts = s.tshape.read().expect("poisoned TShape lock");
            ts.children.clone()
        };
        if children.is_empty() {
            return Some(s.clone()); // `cxx:302-305`: nothing was modified.
        }
        let mut modified = false;
        let mut new_children: Vec<(TopoShape, TopoShape)> = Vec::with_capacity(children.len());
        for c in &children {
            match self.apply_impl(c, until, in_flight) {
                Some(nc) => {
                    if !crate::topo_tools::is_same(&nc, c) {
                        modified = true;
                    }
                    // `cxx:222-224`: only a component that came back *same*
                    // keeps the occurrence; the rest are re-added below.
                    new_children.push((c.clone(), nc));
                }
                None => {
                    // `cxx:225-229`: the removed component is skipped and the
                    // parent counts as modified.
                    modified = true;
                }
            }
        }
        if !modified {
            return Some(s.clone()); // `cxx:302-305`.
        }
        // `cxx:249-254`: `EmptyCopied()` (a new empty shape of the same
        // type) put FORWARD while the components are added, so
        // `TopoDS_Builder::Add` (`TopoDS_Builder.cxx:74-91`) stores each one
        // with the very orientation it has in `theShape`; the source
        // orientation is restored at `cxx:317`.
        let builder = TopoBuilder::new();
        let mut copy = TopoShape::new(st);
        copy.set_orientation(Orientation::Forward);
        copy.set_location(s.location());
        if st == ShapeType::Edge {
            // `BRep_TEdge::EmptyCopy` (`BRep_TEdge.cxx:104-129`) keeps the
            // tolerance, the `SameParameter` / `SameRange` / `Degenerated`
            // flags and a copy of every curve representation, and the edge core
            // carries the 3D range (`cxx:308-311` restores it through
            // `ShapeBuild_Edge::CopyRanges`).
            copy_edge_geom(&copy, s);
        } else if st == ShapeType::Face {
            // `BRep_TFace::EmptyCopy` (`BRep_TFace.cxx:37-43`) keeps the
            // surface, the location and the tolerance. Without this a rebuilt
            // face lost its `Geom_Surface` and every later query (bounding box,
            // pcurve projection, meshing) saw a null-surface face.
            copy_face_geom(&copy, s);
        }
        for (orig, nc) in new_children.iter() {
            if st == ShapeType::Compound || nc.shape_type() == orig.shape_type() {
                builder.add(&mut copy, nc); // `cxx:278-281`.
                continue;
            }
            // `cxx:282-299`: the replacement holds the components of the
            // replaced shape's type; anything else is dropped (FAIL1). The
            // components are taken through `TopoDS_Iterator aSubIt(aNewShape)`
            // (`ShapeBuild_ReShape.cxx:284`), i.e. with `cumOri = true`: each
            // component is oriented by `aNewShape`'s orientation first.
            let subs = {
                let ts = nc.tshape.read().expect("poisoned TShape lock");
                ts.children.clone()
            };
            let nc_ori = nc.orientation();
            for sub in subs {
                if sub.shape_type() == orig.shape_type() {
                    let mut c = sub;
                    c.set_orientation(Orientation::compose(nc_ori, c.orientation()));
                    builder.add(&mut copy, &c);
                }
            }
        }
        // `cxx:306-315`: the 3D range of an edge is restored by `CopyRanges`
        // (the edge core carries it, see `copy_edge_geom`), while a WIRE / SHELL
        // carries a `Closed` flag that `EmptyCopied` drops and OCCT recomputes
        // with `BRep_Tool::IsClosed(aResult)`.
        if matches!(st, ShapeType::Wire | ShapeType::Shell) {
            copy.set_closed(brep_tool_is_closed(&copy));
        }
        copy.set_orientation(s.orientation()); // `cxx:317`.
        let result = copy;
        // `cxx:320`: the rebuilt shape is recorded, so every later `Apply` of
        // the same source shape returns this very shape.
        self.replace(s, &result);
        Some(result)
    }
}


/// `NCollection_DataMap` key of `ShapeBuild_ReShape::myMap`
/// (`BRepTools_ReShape.hxx:239-240`, `TopTools_ShapeMapHasher`) and of the
/// `BRep_Tool::IsClosed` boundary map (`BRep_Tool.cxx:1710`): `TShape` +
/// `Location`, i.e. `TopoDS_Shape::IsSame`.
fn key(s: &TopoShape) -> ShapeMapKey {
    crate::topo_tools::shape_map_key(s)
}

/// `BRep_Tool::IsClosed(theShape)` (`BRep_Tool.cxx:1707-1755`) for a WIRE or a
/// SHELL, which is the `cxx:313` recomputation for a rebuilt composite.
///
/// OCCT walks the FORWARD-oriented shape with a `TopExp_Explorer`, skips the
/// components whose explored orientation is INTERNAL or EXTERNAL (plus
/// degenerated edges for a shell), and toggles each remaining boundary
/// component in a map keyed by `IsSame` (TShape identity, `TopTools_ShapeMapHasher`):
/// `if (!aMap.Add(x)) aMap.Remove(x);`. The shape is closed when at least one
/// boundary component exists and the map ends up empty, i.e. when every one of
/// them appears an even number of times.
///
/// This is *not* the stored `Closed` flag (dropped by `EmptyCopied`) and *not*
/// a positional chain test.
fn brep_tool_is_closed(s: &TopoShape) -> bool {
    let mut has_bound = false;
    let mut odd: Vec<ShapeMapKey> = Vec::new();
    match s.shape_type() {
        ShapeType::Wire => {
            for v in crate::topo_tools::vertices_of(s) {
                if matches!(v.0.orientation(), Orientation::Internal | Orientation::External) {
                    continue;
                }
                has_bound = true;
                toggle(&mut odd, key(&v.0));
            }
        }
        ShapeType::Shell => {
            for e in crate::topo_tools::edges_of(s) {
                if crate::brep_tool::BRepTool::is_degenerated(&e)
                    || matches!(e.0.orientation(), Orientation::Internal | Orientation::External)
                {
                    continue;
                }
                has_bound = true;
                toggle(&mut odd, key(&e.0));
            }
        }
        // `BRep_Tool.cxx:1755`: `return theShape.Closed();`
        _ => return s.is_closed(),
    }
    has_bound && odd.is_empty()
}

/// `NCollection_Map::Add` + `Remove` pair (`BRep_Tool.cxx:1722-1724`): keep the
/// members with an odd number of occurrences. The map is a
/// `NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>` (`BRep_Tool.cxx:1710`),
/// so its key is [`ShapeMapKey`].
fn toggle(set: &mut Vec<ShapeMapKey>, k: ShapeMapKey) {
    match set.iter().position(|x| *x == k) {
        Some(i) => {
            set.remove(i);
        }
        None => set.push(k),
    }
}

impl ReShape for MapReShape {
    fn apply(&mut self, s: &TopoShape) -> TopoShape {
        // `Apply` answers a null shape for a removed one; `ReShape::apply` is
        // the non-nullable door, so a removed shape answers itself here (the
        // nullable door is [`MapReShape::apply_option`]).
        self.apply_option(s).unwrap_or_else(|| s.clone())
    }
    /// `BRepTools_ReShape::replace` (`BRepTools_ReShape.cxx:164-209`): the
    /// replacement is stored **orientation-normalised** — when the key shape is
    /// REVERSED, both it and the replacement are reversed before the bind; for
    /// INTERNAL/EXTERNAL the replacement keeps the relative orientation and the
    /// key becomes FORWARD. `Value` re-applies the query's orientation.
    ///
    /// With `ModeConsiderLocation` (`cxx:188-194`): the replacement location is
    /// `new * shape.Inverted()`, then the key shape is stored location-free.
    fn replace(&mut self, old: &TopoShape, new: &TopoShape) {
        let mut shape = old.clone();
        let mut newshape = new.clone();
        if shape.orientation() == Orientation::Reversed {
            shape.reverse();
            newshape.reverse();
        } else if matches!(shape.orientation(), Orientation::Internal | Orientation::External) {
            newshape.set_orientation(if newshape.orientation() == shape.orientation() {
                Orientation::Forward
            } else {
                Orientation::Reversed
            });
            shape.set_orientation(Orientation::Forward);
        }
        if self.consider_location {
            // `cxx:191-193`.
            let adjusted = newshape.location().multiplied(&shape.location().inverted());
            newshape.set_location(&adjusted);
            shape.set_location(&TopLocLocation::identity());
        }
        self.map.insert(key(&shape), (shape, newshape));
    }
    fn is_recorded(&self, s: &TopoShape) -> bool {
        self.map.contains_key(&self.lookup_key(s))
    }
    /// `BRepTools_ReShape::Value` (`BRepTools_ReShape.cxx:230-279`): the stored
    /// replacement, REVERSED again when the queried shape is REVERSED.
    ///
    /// Without this a seam edge that appears twice in a wire (Forward and
    /// Reversed) got the *same* stored orientation for both occurrences, which
    /// collapsed the periodic face's boundary (a3n00 f173/f176).
    ///
    /// `ModeConsiderLocation` (`cxx:238-276`): lookup is location-free; a hit
    /// composes `ashape.Location() * res.Location()`.
    fn value(&self, s: &TopoShape) -> Option<TopoShape> {
        let mut shape = s.clone();
        if self.consider_location {
            shape.set_location(&TopLocLocation::identity());
        }
        let mut res = self.map.get(&key(&shape))?.1.clone();
        if shape.orientation() == Orientation::Reversed {
            res.reverse();
        }
        if matches!(shape.orientation(), Orientation::Internal | Orientation::External) {
            res.set_orientation(shape.orientation());
        }
        if self.consider_location {
            // `cxx:268-270`: fromMap path — `ashape.Location() * res.Location()`.
            let composed = s.location().multiplied(res.location());
            res.set_location(&composed);
        }
        Some(res)
    }
}
/// `Handle(ShapeBuild_ReShape)`: the *same* instance reaches every fix tool of
/// one `ShapeFix_Shape` pass.
///
/// `ShapeFix_Shape.cxx:75` creates the context once, and
/// `ShapeFix_Solid.cxx:468` / `ShapeFix_Shell.cxx:108` /
/// `ShapeFix_Face.cxx:379` hand that same handle down to every face. So a
/// substitution recorded by one face's `ShapeFix_ComposeShell`
/// (`ShapeFix_ComposeShell.cxx:3456-3457`, `:1397`, `:1412`) is visible to
/// every later `Context()->Apply` of the pass - in particular to the final
/// `myResult = Context()->Apply(S)` (`ShapeFix_Shape.cxx:257`,
/// `ShapeFix_Shell.cxx:139`), which is what rewrites a face whose *neighbor*
/// was split: T0M face 1693 (torus, R=12.5/r=3) gets its bottom R=9.5 circle
/// cut at U=4.97868 by the seam the neighboring cylinder
/// (face 1695, R=9.5) inserts at its own existing vertex azimuth, and has 5
/// edges only because of that shared pass.
#[derive(Clone, Default)]
pub struct SharedReShape(std::rc::Rc<std::cell::RefCell<MapReShape>>);

impl SharedReShape {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepTools_ReShape::ModeConsiderLocation` (`BRepTools_ReShape.hxx:136`).
    pub fn mode_consider_location(&self) -> bool {
        self.0.borrow().mode_consider_location()
    }

    /// `BRepTools_ReShape::ModeConsiderLocation()` assign (`hxx:136`).
    pub fn set_mode_consider_location(&self, on: bool) {
        self.0.borrow_mut().set_mode_consider_location(on);
    }

    /// `BRepTools_ReShape::Status(shape, newsh, /*last=*/true)` through the
    /// shared handle; see [`MapReShape::status_last`].
    pub fn status_last(&self, s: &TopoShape) -> Option<TopoShape> {
        self.0.borrow_mut().status_last(s)
    }

    /// `Apply` answering null as `None` (removed shape); see [`MapReShape::apply_option`].
    pub fn apply_option(&mut self, s: &TopoShape) -> Option<TopoShape> {
        self.0.borrow_mut().apply_option(s)
    }

    /// `ShapeBuild_ReShape::Apply(shape, until)`.
    pub fn apply_until(&mut self, s: &TopoShape, until: ShapeType) -> TopoShape {
        self.0.borrow_mut().apply_until(s, until)
    }

    /// Mutable access to the underlying [`MapReShape`] (for `Remove`).
    pub fn map_mut(&self) -> std::cell::RefMut<'_, MapReShape> {
        self.0.borrow_mut()
    }

    /// `BRepTools_ReShape::Clear` (`BRepTools_ReShape.cxx:148-152`).
    pub fn clear(&self) {
        self.0.borrow_mut().clear();
    }

    /// `BRepTools_ReShape::Remove` (`BRepTools_ReShape.cxx:137-142`).
    pub fn remove(&self, s: &TopoShape) {
        self.0.borrow_mut().remove(s);
    }

    /// `BRepTools_ReShape::CopyVertex(V, tol)` (`BRepTools_ReShape.cxx:613-637`).
    /// A vertex that is not yet recorded is empty-copied and `Replace`d. A
    /// recorded vertex is `Apply`'d and `UpdateVertex`'d in place.
    pub fn copy_vertex(&mut self, vertex: &TopoShape, tol: f64) {
        let point = BRepTool::vertex_point(&Vertex(vertex.clone()));
        self.copy_vertex_at(vertex, &point, tol);
    }

    /// `BRepTools_ReShape::CopyVertex(V, newPos, tol)`
    /// (`BRepTools_ReShape.cxx:620-638`).
    pub fn copy_vertex_at(&mut self, vertex: &TopoShape, point: &GpPnt, tol: f64) {
        if !vertex.is_vertex() {
            return;
        }
        let new_tol = if tol > 0.0 {
            tol
        } else {
            BRepTool::vertex_tolerance(&Vertex(vertex.clone()))
        };
        if self.is_recorded(vertex) {
            let applied = self.apply(vertex);
            if !applied.is_vertex() {
                return;
            }
            let copy = Vertex(applied);
            copy.set_point(point.clone());
            // `BRep_Builder::UpdateVertex` -> `BRep_TVertex::UpdateTolerance`
            // raises only (`BRep_TVertex.hxx: if (T > myTolerance) ...`).
            copy.set_tolerance(BRepTool::vertex_tolerance(&copy).max(new_tol));
            return;
        }
        let mut copy =
            TopoBuilder::new().make_vertex(point.clone(), BRepTool::vertex_tolerance(&Vertex(vertex.clone())));
        copy.0.set_orientation(vertex.orientation());
        copy.0.set_location(vertex.location());
        copy.set_tolerance(BRepTool::vertex_tolerance(&copy).max(new_tol));
        self.replace(vertex, &copy.0);
    }
}

impl ReShape for SharedReShape {
    fn apply(&mut self, s: &TopoShape) -> TopoShape {
        self.0.borrow_mut().apply(s)
    }
    fn replace(&mut self, old: &TopoShape, new: &TopoShape) {
        self.0.borrow_mut().replace(old, new);
    }
    fn is_recorded(&self, s: &TopoShape) -> bool {
        self.0.borrow().is_recorded(s)
    }
    fn value(&self, s: &TopoShape) -> Option<TopoShape> {
        self.0.borrow().value(s)
    }
}

/// ApplyContext (cxx:382-446): substitute edge iedge through context and
/// return how many edges took its place (1 when nothing changed).
pub fn apply_context(wire: &mut WireSegment, iedge: usize, context: &mut dyn ReShape) -> i32 {
    let edge = match wire.edge(iedge) {
        Some(e) => e.clone(),
        None => return 1,
    };
    let res = context.apply(&edge.0);
    if crate::topo_tools::is_same(&res, &edge.0) {
        return 1;
    }
    if res.shape_type() == ShapeType::Edge {
        wire.set_edge(iedge, Edge(res));
        return 1;
    }
    let mut index = iedge as i32;
    let segw: Vec<Edge> = {
        let ts = res.tshape.read().expect("poisoned TShape lock");
        ts.children
            .iter()
            .filter(|c| c.is_edge())
            .map(|c| Edge(c.clone()))
            .collect()
    };
    if !segw.is_empty() {
        let (iumin, iumax, ivmin, ivmax) =
            wire.patch_index(iedge).unwrap_or((0, 0, 0, 0));
        let nb_edges = segw.len() as i32;
        let eo = edge.0.orientation();
        for i in 1..=nb_edges {
            let ind = if eo == Orientation::Forward || eo == Orientation::Internal {
                i
            } else {
                nb_edges - i + 1
            };
            let ae = segw[(ind - 1) as usize].clone();
            if i == 1 {
                wire.set_edge(index as usize, ae);
            } else {
                wire.add_edge_patch(index as usize, ae, iumin, iumax, ivmin, ivmax);
            }
            index += 1;
        }
    }
    index - iedge as i32
}
