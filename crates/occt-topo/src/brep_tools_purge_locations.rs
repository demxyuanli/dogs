//! `BRepTools_PurgeLocations` — remove location datums whose transform is
//! negative or has a scale factor that is not unit.
//!
//! Source: `ModelingData/TKBRep/BRepTools/BRepTools_PurgeLocations.cxx` (202
//! lines) and `.hxx` (46 lines), OCCT 8.0.1.
//!
//! The class collects every sub-shape of the input together with its location,
//! then decides per *distinct location* whether it is "bad"
//! (`aTrsf.IsNegative() || (std::abs(std::abs(aTrsf.ScaleFactor()) - 1.) >
//! TopLoc_Location::ScalePrec())`, `cxx:51-53`). For every sub-shape carrying a
//! bad location the datum chain is walked link by link: a bad link is baked into
//! the geometry through `BRepTools_TrsfModification` +
//! `BRepTools_Modifier`, a good link is re-applied as a plain location. The
//! rebuilt sub-shapes are then substituted into the tree by a
//! `BRepTools_ReShape`.
//!
//! | OCCT method                       | Rust method                            |
//! |-----------------------------------|----------------------------------------|
//! | `Perform` (`cxx:33-111`)          | [`PurgeLocations::perform`]            |
//! | `PurgeLocation` (`cxx:116-164`)   | [`PurgeLocations::purge_location`]     |
//! | `AddShape` (`cxx:168-178`)        | [`PurgeLocations::add_shape`]          |
//! | `GetResult` (`cxx:183-186`)       | [`PurgeLocations::result`]             |
//! | `IsDone` (`cxx:190-193`)          | [`PurgeLocations::is_done`]            |
//! | `ModifiedShape` (`cxx:197-204`)   | [`PurgeLocations::modified_shape`]     |
//!
//! # Prerequisites
//!
//! All collaborators are already ported:
//! [`crate::brep_tools_modifier::TrsfModification`]
//! (`BRepTools_TrsfModification`), [`crate::brep_tools_modifier::Modifier`]
//! (`BRepTools_Modifier`), [`crate::shape_fix_compose_shell::reshape::MapReShape`]
//! (`BRepTools_ReShape`), [`occt_core::toploc::LocationSet`]
//! (`TopTools_LocationSet`) and [`occt_core::toploc::TopLocLocation`] with
//! `first_datum` / `first_power` / `next_location` / `powered` / `transformation`.
//!
//! # Deviations
//!
//! * `myMapShapes` is an `NCollection_IndexedMap`; the port keeps a `Vec` in
//!   the same first-visit order. `TopoDS_Iterator(theS, false, false)`
//!   (`cxx:172`) walks the *stored* children, without composing the parent
//!   orientation or location — that is [`TopoShape::tshape`] children.
//! * `myLocations.Index(anS.Location())` (`cxx:71`) is
//!   [`LocationSet::index`], which answers `Some(0)` for the identity; the
//!   reference's `aLocInd == 0` test (`cxx:72-75`) therefore skips identity
//!   locations.
//! * `theRes.Moved(aLoc)` (`cxx:150`, `:154`) has no by-value counterpart:
//!   `TopoDS_Shape::Move` (`myLocation = thePosition * myLocation`) is
//!   [`TopoShape::move_location`].
//! * `occ::handle<TopLoc_Datum3D> aFD = aRefLoc.FirstDatum(); aTrsf =
//!   aFD->Trsf();` (`cxx:131-132`) reads the datum transform. The port's
//!   [`TopLocLocation::first_datum`] returns a unit-power location of the same
//!   datum, so `transformation()` of it is that datum's `gp_Trsf`.
//! * `TopLoc_Location::ScalePrec()` (`TopLoc_Location.hxx:157`) is
//!   `1.0e-14`, shared with `BRepTools_TrsfModification` (`SCALE_PREC`).

use std::collections::HashMap;

use occt_core::toploc::{LocationSet, TopLocLocation};

use crate::brep_tools_modifier::{Modifier, TrsfModification};
use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::MapReShape;
use crate::topo_tools::{shape_map_key, ShapeMapKey};

/// `TopLoc_Location::ScalePrec()` (`TopLoc_Location.hxx:157`).
const SCALE_PREC: f64 = 1.0e-14;

/// `BRepTools_PurgeLocations` (`BRepTools_PurgeLocations.hxx:26-54`).
#[derive(Clone, Default)]
pub struct PurgeLocations {
    /// `myDone` (`hxx:47`).
    done: bool,
    /// `myShape` (`hxx:48`).
    shape: Option<TopoShape>,
    /// `myMapShapes` (`hxx:49`) — every sub-shape in first-visit order.
    map_shapes: Vec<TopoShape>,
    /// The `NCollection_IndexedMap` membership set behind `myMapShapes`
    /// (`TopTools_ShapeMapHasher`, i.e. `IsSame`).
    map_shape_keys: std::collections::HashSet<ShapeMapKey>,
    /// `myLocations` (`hxx:50`).
    locations: LocationSet,
    /// `myMapNewShapes` (`hxx:51`) — old sub-shape → purged sub-shape.
    map_new_shapes: HashMap<ShapeMapKey, TopoShape>,
    /// `myReShape` (`hxx:52`).
    re_shape: Option<MapReShape>,
}

impl PurgeLocations {
    /// Empty constructor (`cxx:25-28`): `myDone = false`.
    pub fn new() -> Self {
        Self {
            done: false,
            shape: None,
            map_shapes: Vec::new(),
            map_shape_keys: std::collections::HashSet::new(),
            locations: LocationSet::new(),
            map_new_shapes: HashMap::new(),
            re_shape: None,
        }
    }

    /// `Perform(theShape)` (`cxx:33-111`) — removes all locations matching the
    /// criterion from `the_shape` and its sub-shapes.
    pub fn perform(&mut self, the_shape: &TopoShape) -> bool {
        // `myShape = theShape; myMapShapes.Clear(); myLocations.Clear();
        // myDone = true; AddShape(myShape);` (`cxx:35-39`).
        self.shape = Some(the_shape.clone());
        self.map_shapes.clear();
        self.map_shape_keys.clear();
        self.locations.clear();
        self.done = true;
        let root = the_shape.clone();
        self.add_shape(&root);

        // `int ind; NCollection_DynamicArray<int> aBadTrsfInds; for (ind = 1;;
        // ++ind) { const TopLoc_Location& aLoc = myLocations.Location(ind); if
        // (aLoc.IsIdentity()) break; const gp_Trsf& aTrsf =
        // aLoc.Transformation(); bool isBadTrsf = aTrsf.IsNegative() ||
        // (std::abs(std::abs(aTrsf.ScaleFactor()) - 1.) >
        // TopLoc_Location::ScalePrec()); if (isBadTrsf)
        // aBadTrsfInds.Append(ind); }` (`cxx:40-59`).
        //
        // The loop walks the 1-based location table and stops at the first
        // identity entry, i.e. it scans the `myLocations.Extent()` real entries.
        let mut a_bad_trsf_inds: Vec<usize> = Vec::new();
        let mut ind = 1usize;
        loop {
            let a_loc = self.locations.location(ind);
            if a_loc.is_identity() {
                break;
            }
            let a_trsf = a_loc.transformation();
            let is_bad_trsf = a_trsf.is_negative()
                || (a_trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC;
            if is_bad_trsf {
                a_bad_trsf_inds.push(ind);
            }
            ind += 1;
        }

        // `if (aBadTrsfInds.IsEmpty()) return myDone;` (`cxx:61-64`).
        if a_bad_trsf_inds.is_empty() {
            return self.done;
        }

        // `int aNbShapes = myMapShapes.Extent(); myMapNewShapes.Clear(); for
        // (inds = 1; inds <= aNbShapes; ++inds) { const TopoDS_Shape& anS =
        // myMapShapes(inds); int aLocInd = myLocations.Index(anS.Location()); if
        // (aLocInd == 0) continue; int il; for (il = 0; il <
        // aBadTrsfInds.Length(); ++il) { if (aBadTrsfInds(il) == aLocInd) {
        // TopoDS_Shape aTrS; bool isDone = PurgeLocation(anS, aTrS); myDone =
        // myDone && isDone; myMapNewShapes.Bind(anS, aTrS); break; } } }`
        // (`cxx:66-89`).
        let a_nb_shapes = self.map_shapes.len();
        self.map_new_shapes.clear();
        for inds in 0..a_nb_shapes {
            let an_s = self.map_shapes[inds].clone();
            let a_loc_ind = self.locations.index(an_s.location()).unwrap_or(0);
            if a_loc_ind == 0 {
                continue;
            }
            for &bad in &a_bad_trsf_inds {
                if bad == a_loc_ind {
                    let (is_done, a_tr_s) = self.purge_location(&an_s);
                    self.done = self.done && is_done;
                    self.map_new_shapes.insert(shape_map_key(&an_s), a_tr_s);
                    break;
                }
            }
        }

        // `if (myReShape.IsNull()) myReShape = new BRepTools_ReShape; else
        // myReShape->Clear();` (`cxx:91-96`).
        match self.re_shape.as_mut() {
            Some(rs) => rs.clear(),
            None => self.re_shape = Some(MapReShape::new()),
        }
        // `NCollection_DataMap<...>::Iterator anIter(myMapNewShapes); for (;
        // anIter.More(); anIter.Next()) { const TopoDS_Shape& anOldS =
        // anIter.Key(); const TopoDS_Shape& aNewS = anIter.Value();
        // myReShape->Replace(anOldS, aNewS); }` (`cxx:97-106`).
        let bindings: Vec<(TopoShape, TopoShape)> = self
            .map_shapes
            .iter()
            .filter_map(|s| {
                self.map_new_shapes
                    .get(&shape_map_key(s))
                    .map(|n| (s.clone(), n.clone()))
            })
            .collect();
        if let Some(rs) = self.re_shape.as_mut() {
            for (an_old_s, a_new_s) in bindings {
                rs.replace(&an_old_s, &a_new_s);
            }
        }

        // `myShape = myReShape->Apply(myShape); return myDone;` (`cxx:108-110`).
        let root = self.shape.clone();
        if let (Some(rs), Some(r)) = (self.re_shape.as_mut(), root) {
            self.shape = Some(rs.apply(&r));
        }
        self.done
    }

    /// `PurgeLocation(theS, theRes)` (`cxx:116-164`) — bakes the bad datums of
    /// `the_s`'s location into its geometry and re-applies the good ones.
    fn purge_location(&self, the_s: &TopoShape) -> (bool, TopoShape) {
        // `bool isDone = true; TopLoc_Location aRefLoc = theS.Location(); bool
        // isEmpty = aRefLoc.IsIdentity(); if (isEmpty) { theRes = theS; return
        // isDone; }` (`cxx:118-123`).
        let mut is_done = true;
        let mut a_ref_loc = the_s.location().clone();
        let mut is_empty = a_ref_loc.is_identity();
        if is_empty {
            return (is_done, the_s.clone());
        }
        // `TopLoc_Location aNullLoc; theRes = theS.Located(aNullLoc);`
        // (`cxx:125-126`).
        let mut the_res = the_s.located(&TopLocLocation::identity());

        // `while (!isEmpty) { ... aRefLoc = aRefLoc.NextLocation(); isEmpty =
        // aRefLoc.IsIdentity(); }` (`cxx:128-161`).
        while !is_empty {
            // `const occ::handle<TopLoc_Datum3D>& aFD = aRefLoc.FirstDatum();
            // gp_Trsf aTrsf = aFD->Trsf(); int aFP = aRefLoc.FirstPower();`
            // (`cxx:131-133`).
            let a_fd = a_ref_loc.first_datum();
            let mut a_trsf = a_fd.transformation();
            let a_fp = a_ref_loc.first_power();
            // `bool isBad = aTrsf.IsNegative() || (std::abs(std::abs(
            // aTrsf.ScaleFactor()) - 1.) > TopLoc_Location::ScalePrec());`
            // (`cxx:134-135`).
            let is_bad = a_trsf.is_negative()
                || (a_trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC;
            // `TopLoc_Location aLoc(aFD); aLoc = aLoc.Powered(aFP); aTrsf =
            // aLoc.Transformation();` (`cxx:136-138`).
            let a_loc = a_fd.powered(a_fp);
            a_trsf = a_loc.transformation();
            if is_bad {
                // `occ::handle<BRepTools_TrsfModification> aModification = new
                // BRepTools_TrsfModification(aTrsf); BRepTools_Modifier
                // aModifier(theRes, aModification);` (`cxx:140-142`).
                let a_modification = TrsfModification::new(a_trsf);
                match Modifier::on_shape_with(&the_res, &a_modification) {
                    Ok(a_modifier) => {
                        // `if (aModifier.IsDone()) theRes =
                        // aModifier.ModifiedShape(theRes);` (`cxx:143-146`).
                        if a_modifier.is_done() {
                            if let Ok(s) = a_modifier.modified_shape(&the_res) {
                                the_res = s;
                            }
                        } else {
                            // `else { isDone = false; theRes = theRes.Moved(aLoc);
                            // }` (`cxx:147-151`).
                            is_done = false;
                            the_res.move_location(&a_loc);
                        }
                    }
                    Err(_) => {
                        // A `BRepTools_Modifier` that cannot run is the
                        // `!IsDone()` arm of `cxx:147-151`.
                        is_done = false;
                        the_res.move_location(&a_loc);
                    }
                }
            } else {
                // `else { theRes = theRes.Moved(aLoc); }` (`cxx:152-155`).
                the_res.move_location(&a_loc);
            }
            // `aRefLoc = aRefLoc.NextLocation(); isEmpty =
            // aRefLoc.IsIdentity();` (`cxx:158-159`).
            a_ref_loc = a_ref_loc.next_location();
            is_empty = a_ref_loc.is_identity();
        }
        (is_done, the_res)
    }

    /// `AddShape(theS)` (`cxx:168-178`) — records the shape and its location,
    /// then recurses over the *stored* children.
    fn add_shape(&mut self, the_s: &TopoShape) {
        // `myMapShapes.Add(theS); myLocations.Add(theS.Location());`
        // (`cxx:169-170`).
        //
        // `myMapShapes` is an `NCollection_IndexedMap` with
        // `TopTools_ShapeMapHasher`, so `Add` collapses a shape that is already
        // present under `IsSame` — the map keeps one entry per `(TShape,
        // Location)`. `myLocations.Add` does its own dedup inside
        // [`LocationSet`].
        let key = shape_map_key(the_s);
        if !self.map_shape_keys.contains(&key) {
            self.map_shape_keys.insert(key);
            self.map_shapes.push(the_s.clone());
        }
        self.locations.add(the_s.location());
        // `TopoDS_Iterator It(theS, false, false); while (It.More()) {
        // AddShape(It.Value()); It.Next(); }` (`cxx:172-177`) — no orientation
        // and no location composition.
        let stored = the_s.tshape.read().expect("poisoned TShape lock").children.clone();
        for child in stored {
            self.add_shape(&child);
        }
    }

    /// `GetResult()` (`cxx:183-186`) — the shape with the locations removed.
    pub fn result(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `IsDone()` (`cxx:190-193`).
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// `ModifiedShape(theInitShape)` (`cxx:197-204`) — the purged counterpart
    /// of `the_init_shape`, or the shape itself when it was not recorded.
    pub fn modified_shape(&self, the_init_shape: &TopoShape) -> TopoShape {
        self.map_new_shapes
            .get(&shape_map_key(the_init_shape))
            .cloned()
            .unwrap_or_else(|| the_init_shape.clone())
    }
}
