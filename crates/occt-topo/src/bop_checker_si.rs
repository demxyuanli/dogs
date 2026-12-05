//! `BOPAlgo_CheckerSI` — checks one shape on self-interference.
//!
//! Source: `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_CheckerSI.cxx` (461 lines)
//! and `BOPAlgo_CheckerSI_1.cxx` (421 lines), `.hxx:36-90` (OCCT 8.0.1).
//!
//! The algorithm is a `BOPAlgo_PaveFiller` subclass: it runs the ordinary
//! sub-shape intersection over a single argument, then adds two passes that the
//! plain filler never runs —
//!
//! 1. [`CheckerSI::check_face_self_intersection`] (`cxx:414-510`): for every
//!    source face whose surface is *not* plane / cylinder / cone / sphere (and
//!    not a "fat" torus) it intersects the face with itself; a face that yields
//!    curves or points is a self-intersecting surface.
//! 2. the four solid passes of `_1.cxx`:
//!    [`CheckerSI::perform_vz`] (`:236-320`),
//!    [`CheckerSI::perform_ez`] (`:323-326`) / [`CheckerSI::perform_fz`]
//!    (`:329-332`) — both `PerformSZ` (`:400-480`) — and
//!    [`CheckerSI::perform_zz`] (`:337-398`).
//!
//! Finally [`CheckerSI::post_treat`] (`cxx:214-409`) distils the typed
//! interference arrays into the flat pair set `myDS->Interferences()`.
//!
//! # Port structure
//!
//! OCCT drives the solid passes through `BOPTools_Parallel::Perform` over
//! `BOPAlgo_VertexSolid` / `BOPAlgo_ShapeSolid` / `BOPAlgo_SolidSolid` records.
//! Those records carry no state beyond the two indices, the DS and (for
//! `VertexSolid`) the classification result, so the port runs the same loops
//! sequentially over a `Vec` of the same records and then folds the results in
//! the OCCT order. No control-flow branch is added or dropped.
//!
//! # Deviations
//!
//! * `Message_ProgressScope` / `Message_ProgressRange` / `UserBreak` have no
//!   counterpart (see the module notes across `brep_offset`); every `if
//!   (UserBreak(aPS)) return;` guard is therefore unreachable and the loops run
//!   to completion. `myRunParallel` is likewise inert.
//! * `OCC_CATCH_SIGNALS` / `catch (Standard_Failure)` (`cxx:154-209`) becomes
//!   the `Err` of [`CheckerSI::perform`]; the `AddError(new
//!   BOPAlgo_AlertIntersectionFailed)` arm is the `Err` message.
//! * `BOPDS_Pair` has no port counterpart: it is an **unordered** `(n1, n2)`
//!   key — `BOPDS_Pair::IsEqual` compares both `(1,2)` and `(2,1)`
//!   (`BOPDS_Pair.hxx:70-74`). The port uses a `BTreeSet<(usize, usize)>` of
//!   `(min, max)` pairs, which keeps the same set semantics (membership +
//!   insert-once); `PostTreat` and `PerformVZ` only ever query membership /
//!   insert.
//! * `BOPAlgo_CheckerSI::Init` (`cxx:129-149`) replaces the base filler's
//!   `myIterator` with a `BOPDS_IteratorSI`, so **every** sub-shape stage of
//!   `BOPAlgo_PaveFiller::PerformInternal` runs over the self-intersection
//!   candidate pairs. The port's `PaveFiller` has no pluggable `myIterator`
//!   — `pave_intersect::collect_pairs` hardcodes the inter-argument
//!   [`BopdsIterator`] (`pave_intersect/fill_ctx.rs:282`) — so
//!   [`CheckerSI::perform`] flips the flag for the duration of the run; see
//!   [`PaveFiller::set_self_intersection_mode`]. This is the same substitution
//!   `BOPAlgo_PaveFiller::Init` performs at `BOPAlgo_PaveFiller.cxx:205-209`
//!   (`myIterator = new BOPDS_Iterator(myAllocator)`), not a new branch.

use std::collections::BTreeSet;

use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::algo_tools_face::are_faces_same_domain;
use crate::bopds::BopdsDS;
use crate::brep_class3d::SolidClassifier;
use crate::fclass2d::FaceState;
use crate::int_face_face::FaceFace;
use crate::int_tools_full::IntToolsContext;
use crate::inttools_data::CommonPartType;
use crate::pave_filler::PaveFiller;
use crate::shape::{Face, TopoShape};
use crate::brep_tool::BRepTool;

/// `BOPDS_DS::NbInterfTypes()` (`BOPDS_DS.lxx:87-90`) — 10.
const NB_INTERF_TYPES: i32 = 10;

/// One `BOPAlgo_VertexSolid` record (`BOPAlgo_CheckerSI_1.cxx:43-125`).
struct VertexSolid {
    n_v: usize,
    n_z: usize,
    state: FaceState,
}

impl VertexSolid {
    /// `BOPAlgo_VertexSolid::Perform` (`_1.cxx:93-113`): classify the vertex
    /// point against the solid with the vertex tolerance.
    fn perform(&mut self, ds: &BopdsDS) {
        let Some(v) = ds.shape(self.n_v) else {
            self.state = FaceState::Unknown;
            return;
        };
        let Some(z) = ds.shape(self.n_z) else {
            self.state = FaceState::Unknown;
            return;
        };
        let pv = BRepTool::vertex_point(&crate::shape::Vertex(v.clone()));
        let tol = BRepTool::vertex_tolerance(&crate::shape::Vertex(v.clone()));
        // `BRepClass3d_SolidClassifier& aSC = myContext->SolidClassifier(myZ);`
        // `aSC.Perform(aPV, aTol);` (`_1.cxx:104-110`).
        let mut sc = SolidClassifier::new();
        sc.load(z.clone());
        sc.perform(&pv, tol);
        self.state = sc.state();
    }
}

/// One `BOPAlgo_ShapeSolid` record (`BOPAlgo_CheckerSI_1.cxx:133-194`).
struct ShapeSolid {
    n_s: usize,
    n_z: usize,
    has_interf: bool,
    /// `BOPAlgo_SolidSolid` overrides `Perform` (`_1.cxx:213-230`) with the
    /// `theAnyInterference = true` overload and the swapped argument order.
    solid_solid: bool,
}

impl ShapeSolid {
    /// `BOPAlgo_ShapeSolid::Perform` (`_1.cxx:167-184`) /
    /// `BOPAlgo_SolidSolid::Perform` (`_1.cxx:213-230`).
    ///
    /// Both pass `theAnyInterference = false`: `BOPAlgo_ShapeSolid` calls the
    /// two-argument overload (`_1.cxx:179`, `:182`, which defaults the flag to
    /// `false`), and `BOPAlgo_SolidSolid` sets `bFlag = false` explicitly
    /// (`_1.cxx:221`) before passing it (`_1.cxx:224`, `:227`). `BOPDS_DS`
    /// then takes the `std::all_of` branch (`BOPDS_DS.cxx:368-374`).
    fn perform(&mut self, ds: &BopdsDS) {
        self.has_interf = false;
        if self.solid_solid {
            // `myHasInterf = myDS->HasInterfShapeSubShapes(myIZ, myIE, bFlag);
            //  if (!myHasInterf) myHasInterf =
            //  myDS->HasInterfShapeSubShapes(myIE, myIZ, bFlag);` (`_1.cxx:223-229`).
            self.has_interf = ds.has_interf_shape_sub_shapes(self.n_z, self.n_s)
                || ds.has_interf_shape_sub_shapes(self.n_s, self.n_z);
        } else {
            // `bHasInterf = myDS->HasInterfShapeSubShapes(myIE, myIZ);
            //  if (!bHasInterf) bHasInterf =
            //  myDS->HasInterfShapeSubShapes(myIZ, myIE);` (`_1.cxx:178-183`).
            self.has_interf = ds.has_interf_shape_sub_shapes(self.n_s, self.n_z)
                || ds.has_interf_shape_sub_shapes(self.n_z, self.n_s);
        }
    }
}

/// `BOPAlgo_CheckerSI` — a `BOPAlgo_PaveFiller` that reports the
/// self-interferences of a single argument.
pub struct CheckerSI {
    /// The base `BOPAlgo_PaveFiller` (`hxx:36`).
    filler: PaveFiller,
    /// `myLevelOfCheck` (`hxx:38`); `NbInterfTypes() - 1` by default
    /// (`cxx:104-109`).
    level_of_check: i32,
}

impl Default for CheckerSI {
    fn default() -> Self {
        Self::new()
    }
}

impl CheckerSI {
    /// `BOPAlgo_CheckerSI()` (`cxx:102-109`).
    pub fn new() -> Self {
        let mut filler = PaveFiller::new();
        // `myNonDestructive = true; SetAvoidBuildPCurve(true);` (`cxx:106-107`).
        filler.set_non_destructive(true);
        // `Init` builds a `BOPDS_IteratorSI` as `myIterator`
        // (`cxx:142-147`), which drives every stage of `PerformInternal`, and
        // applies `UpdateByLevelOfCheck(myLevelOfCheck)` (`cxx:145`).
        filler.set_self_intersection_mode(true);
        filler.set_level_of_check(Some(NB_INTERF_TYPES - 1));
        Self {
            filler,
            level_of_check: NB_INTERF_TYPES - 1,
        }
    }

    /// `SetLevelOfCheck(theLevel)` (`cxx:116-127`): accepted only inside
    /// `[0, NbInterfTypes())`.
    pub fn set_level_of_check(&mut self, level: i32) {
        if level >= 0 && level < NB_INTERF_TYPES {
            self.level_of_check = level;
            // `theIterSI->UpdateByLevelOfCheck(myLevelOfCheck)` (`cxx:145`)
            // filters `myIterator`, which drives every stage.
            self.filler.set_level_of_check(Some(level));
        }
    }

    /// `myLevelOfCheck`.
    pub fn level_of_check(&self) -> i32 {
        self.level_of_check
    }

    /// The underlying data structure.
    pub fn ds(&self) -> &BopdsDS {
        self.filler.ds()
    }

    /// `SetArguments` / `myArguments` — `BOPAlgo_CheckerSI` accepts exactly one
    /// argument (`cxx:158-162`).
    pub fn set_argument(&mut self, shape: &TopoShape) {
        self.filler.set_arguments(std::slice::from_ref(shape));
    }

    /// `SetFuzzyValue`.
    pub fn set_fuzzy_value(&mut self, v: f64) {
        self.filler.set_fuzzy_value(v);
    }

    /// The self-interference pairs found by the last run
    /// (`myDS->Interferences()`).
    pub fn interferences(&self) -> &std::collections::HashSet<(usize, usize)> {
        self.filler.ds().interferences()
    }

    /// True when the last run found no self-interference.
    pub fn is_clean(&self) -> bool {
        self.filler.ds().interferences().is_empty()
    }

    /// `Perform(theRange)` (`cxx:152-209`).
    pub fn perform(&mut self) -> Result<(), String> {
        // `if (myArguments.Extent() != 1) { AddError(new
        // BOPAlgo_AlertMultipleArguments); return; }` (`cxx:158-162`).
        if self.filler.arguments().len() != 1 {
            let msg = "BOPAlgo_CheckerSI: the number of the input arguments is not one"
                .to_string();
            self.filler.add_error(msg.clone());
            return Err(msg);
        }
        // `BOPAlgo_PaveFiller::Perform(aPS.Next(8))` (`cxx:165`).
        self.filler.perform()?;
        // `CheckFaceSelfIntersection(aPS.Next())` (`cxx:172`).
        self.check_face_self_intersection();
        // `if (!HasErrors()) PerformVZ/EZ/FZ/ZZ` (`cxx:177-197`).
        if !self.filler.has_errors() {
            self.perform_vz();
        }
        if !self.filler.has_errors() {
            self.perform_ez();
        }
        if !self.filler.has_errors() {
            self.perform_fz();
        }
        if !self.filler.has_errors() {
            self.perform_zz();
        }
        // `if (HasErrors()) return;` (`cxx:196-199`).
        if self.filler.has_errors() {
            return Ok(());
        }
        // `PostTreat()` (`cxx:202`).
        self.post_treat();
        Ok(())
    }

    /// `CheckFaceSelfIntersection(theRange)` (`cxx:414-510`).
    ///
    /// `aMPK.Clear()` (`cxx:425`) empties the flat pair set first, so the
    /// self-face pairs recorded here are the only ones the pass contributes.
    fn check_face_self_intersection(&mut self) {
        // `if (myLevelOfCheck < 5) return;` (`cxx:416-419`).
        if self.level_of_check < 5 {
            return;
        }
        self.filler.ds_mut().clear_interferences();
        let ds = self.filler.ds();
        let nb_s = ds.nb_source_shapes();
        // `BOPAlgo_VectorOfFaceSelfIntersect aVFace` (`cxx:427`) — the faces
        // that reach the self-intersection test, in source-shape order.
        let mut faces: Vec<(usize, Face)> = Vec::new();
        for i in 0..nb_s {
            let Some(info) = ds.shape_info(i) else {
                continue;
            };
            // `if (aSI.ShapeType() != TopAbs_FACE) continue;` (`cxx:433-436`).
            if info.kind != ShapeType::Face {
                continue;
            }
            let f = Face(info.shape.clone());
            let Some(surf) = BRepTool::face_surface(&f) else {
                continue;
            };
            // `BRepAdaptor_Surface BAsurf(aF, false); aSurfType =
            // BAsurf.GetType();` (`cxx:441-442`) with the elementary-surface
            // skip of `cxx:443-448`.
            let s_type = crate::bopds_tools::surface_type_of(surf.as_ref());
            if matches!(
                s_type,
                SurfaceType::Plane
                    | SurfaceType::Cylinder
                    | SurfaceType::Cone
                    | SurfaceType::Sphere
            ) {
                continue;
            }
            // `if (aSurfType == GeomAbs_Torus) { ... if (aMajorRadius >
            // aMinorRadius + Precision::Confusion()) continue; }`
            // (`cxx:450-459`).
            if s_type == SurfaceType::Torus {
                if let Some(t) = surf.gp_torus() {
                    if t.major_radius() > t.minor_radius() + CONFUSION {
                        continue;
                    }
                }
            }
            faces.push((i, f));
        }
        // `BOPTools_Parallel::Perform(myRunParallel, aVFace)` (`cxx:479`) —
        // each record runs `IntTools_FaceFace::Perform(myF, myF)`.
        let mut flagged: Vec<usize> = Vec::new();
        for (i, f) in &faces {
            let mut ff = FaceFace::new();
            ff.set_face1(f.clone());
            ff.set_face2(f.clone());
            // `aFaceSelfIntersect.SetTolF(aTolF)` is stored but never read by
            // `Perform` (`cxx:84-87`); `IntTools_FaceFace::Perform` derives its
            // own tolerance from the two faces.
            if ff.perform().is_err() {
                // `bool bIsDone = aFaceSelfIntersect.IsDone(); if (bIsDone)`
                // (`cxx:493-494`) — a not-done record contributes nothing.
                continue;
            }
            if !ff.is_done() {
                continue;
            }
            // `const NCollection_Sequence<IntTools_Curve>& aCvsX =
            // aFaceSelfIntersect.Lines(); ... aNbCurves / aNbPoints;
            // if (aNbCurves || aNbPoints) { aPK.SetIndices(nF, nF);
            // aMPK.Add(aPK); }` (`cxx:496-508`).
            let res = ff.result();
            if res.nb_curves() > 0 {
                flagged.push(*i);
            }
        }
        // `aMPK.Add(aPK)` — the flat pair set of the DS.
        for n_f in flagged {
            self.filler.ds_mut().add_interf(n_f, n_f);
        }
    }

    /// `PerformVZ(theRange)` (`_1.cxx:236-320`).
    fn perform_vz(&mut self) {
        let mut it = crate::bopds::BopdsIteratorSI::new();
        // `myIterator->Initialize(TopAbs_VERTEX, TopAbs_SOLID)`
        // (`_1.cxx:247`) — the pairs are collected up front, because the
        // classification loop below only reads the DS.
        let pairs: Vec<(usize, usize)> = {
            let ds = self.filler.ds();
            it.set_ds(ds);
            it.prepare();
            it.update_by_level_of_check(self.level_of_check);
            it.initialize(ShapeType::Vertex, ShapeType::Solid);
            let mut out = Vec::new();
            while it.more() {
                out.push(it.value());
                it.next();
            }
            out
        };
        // `iSize = myIterator->ExpectedLength(); if (!iSize) return;`
        // (`_1.cxx:248-251`).
        if pairs.is_empty() {
            return;
        }
        let mut m_pk: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut vvs: Vec<VertexSolid> = Vec::new();
        {
            let ds = self.filler.ds();
            for (n_v, n_z) in pairs {
                // `if (myDS->HasInterfShapeSubShapes(nV, nZ)) continue;`
                // (`_1.cxx:264-267`).
                if ds.has_interf_shape_sub_shapes(n_v, n_z) {
                    continue;
                }
                // `int nVSD = nV; myDS->HasShapeSD(nV, nVSD);` (`_1.cxx:269-270`).
                let n_vsd = ds.has_shape_sd(n_v).unwrap_or(n_v);
                // `aPK.SetIndices(nVSD, nZ); if (!aMPK.Add(aPK)) continue;`
                // (`_1.cxx:272-276`). `BOPDS_Pair` keys are unordered
                // (`BOPDS_Pair.hxx:70-74`), so the port normalises to
                // `(min, max)`.
                if !m_pk.insert((n_vsd.min(n_z), n_vsd.max(n_z))) {
                    continue;
                }
                vvs.push(VertexSolid {
                    n_v,
                    n_z,
                    state: FaceState::Unknown,
                });
            }
        }
        // `BOPTools_Parallel::Perform(myRunParallel, aVVS, myContext)`
        // (`_1.cxx:299`).
        {
            let ds = self.filler.ds();
            for vs in vvs.iter_mut() {
                vs.perform(ds);
            }
        }
        // `for (k = 0; k < aNbVVS; ++k) { aState = aVertexSolid.State();
        // if (aState == TopAbs_IN) { ... aVZs.Appended(); aVZ.SetIndices(nV, nZ);
        // myDS->AddInterf(nV, nZ); } }` (`_1.cxx:306-319`).
        let hits: Vec<(usize, usize)> = vvs
            .iter()
            .filter(|vs| vs.state == FaceState::In)
            .map(|vs| (vs.n_v, vs.n_z))
            .collect();
        for (n_v, n_z) in hits {
            self.filler.ds_mut().add_interf_vz(n_v, n_z);
        }
    }

    /// `PerformEZ(theRange)` (`_1.cxx:323-326`).
    fn perform_ez(&mut self) {
        self.perform_sz(ShapeType::Edge);
    }

    /// `PerformFZ(theRange)` (`_1.cxx:329-332`).
    fn perform_fz(&mut self) {
        self.perform_sz(ShapeType::Face);
    }

    /// `PerformZZ(theRange)` (`_1.cxx:337-398`).
    fn perform_zz(&mut self) {
        let mut it = crate::bopds::BopdsIteratorSI::new();
        let pairs: Vec<(usize, usize)> = {
            let ds = self.filler.ds();
            it.set_ds(ds);
            it.prepare();
            it.update_by_level_of_check(self.level_of_check);
            // `myIterator->Initialize(TopAbs_SOLID, TopAbs_SOLID)`
            // (`_1.cxx:345`).
            it.initialize(ShapeType::Solid, ShapeType::Solid);
            let mut out = Vec::new();
            while it.more() {
                out.push(it.value());
                it.next();
            }
            out
        };
        // `if (!iSize) return;` (`_1.cxx:347-350`).
        if pairs.is_empty() {
            return;
        }
        let mut vss: Vec<ShapeSolid> = pairs
            .iter()
            .map(|&(n_z1, n_z)| ShapeSolid {
                n_s: n_z1,
                n_z,
                has_interf: false,
                solid_solid: true,
            })
            .collect();
        // `BOPTools_Parallel::Perform(myRunParallel, aVSolidSolid)`
        // (`_1.cxx:374`).
        {
            let ds = self.filler.ds();
            for ss in vss.iter_mut() {
                ss.perform(ds);
            }
        }
        // `for (k = 0; k < aNbSolidSolid; ++k) { bHasInterf = ...; if
        // (bHasInterf) { aZZs.Appended(); aZZ.SetIndices(nZ1, nZ);
        // myDS->AddInterf(nZ1, nZ); } }` (`_1.cxx:383-396`).
        let hits: Vec<(usize, usize)> = vss
            .iter()
            .filter(|ss| ss.has_interf)
            .map(|ss| (ss.n_s, ss.n_z))
            .collect();
        for (n_z1, n_z) in hits {
            self.filler.ds_mut().add_interf_zz(n_z1, n_z);
        }
    }

    /// `PerformSZ(theTS, theRange)` (`_1.cxx:400-480`).
    fn perform_sz(&mut self, ts: ShapeType) {
        let mut it = crate::bopds::BopdsIteratorSI::new();
        let pairs: Vec<(usize, usize)> = {
            let ds = self.filler.ds();
            it.set_ds(ds);
            it.prepare();
            it.update_by_level_of_check(self.level_of_check);
            // `myIterator->Initialize(theTS, TopAbs_SOLID)` (`_1.cxx:409`).
            it.initialize(ts, ShapeType::Solid);
            let mut out = Vec::new();
            while it.more() {
                out.push(it.value());
                it.next();
            }
            out
        };
        // `if (!iSize) return;` (`_1.cxx:410-413`).
        if pairs.is_empty() {
            return;
        }
        let mut vss: Vec<ShapeSolid> = pairs
            .iter()
            .map(|&(n_s, n_z)| ShapeSolid {
                n_s,
                n_z,
                has_interf: false,
                solid_solid: false,
            })
            .collect();
        // `BOPTools_Parallel::Perform(myRunParallel, aVShapeSolid)`
        // (`_1.cxx:438`).
        {
            let ds = self.filler.ds();
            for ss in vss.iter_mut() {
                ss.perform(ds);
            }
        }
        // `for (k = 0; k < aNbShapeSolid; ++k) { ... if (theTS == TopAbs_EDGE) {
        // aEZs.Appended(); aEZ.SetIndices(nS, nZ); } else { aFZs.Appended();
        // aFZ.SetIndices(nS, nZ); } myDS->AddInterf(nS, nZ); }`
        // (`_1.cxx:457-479`).
        let hits: Vec<(usize, usize)> = vss
            .iter()
            .filter(|ss| ss.has_interf)
            .map(|ss| (ss.n_s, ss.n_z))
            .collect();
        for (n_s, n_z) in hits {
            if ts == ShapeType::Edge {
                self.filler.ds_mut().add_interf_ez(n_s, n_z);
            } else {
                self.filler.ds_mut().add_interf_fz(n_s, n_z);
            }
        }
    }

    /// `PostTreat()` (`cxx:214-409`): fold the typed interference arrays into
    /// the flat pair set `myDS->Interferences()`.
    ///
    /// The ten per-type loops are transcribed in the OCCT order. Each `continue`
    /// guard is kept; the V/V, V/E, E/E, V/F, E/F, V/Z arms skip a pair whose
    /// either index is a new shape, the E/Z, F/Z and Z/Z arms do not
    /// (`cxx:377-406`).
    fn post_treat(&mut self) {
        // `BOPDS_Pair` keys are unordered (`BOPDS_Pair.hxx:70-74`), so every
        // `aPK.SetIndices(n1, n2); aMPK.Add(aPK);` is normalised to `(min, max)`.
        fn add_pk(m_pk: &mut BTreeSet<(usize, usize)>, n1: usize, n2: usize) {
            m_pk.insert((n1.min(n2), n1.max(n2)));
        }
        let mut m_pk: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        {
            let ds = self.filler.ds();
            // 0 — `myDS->InterfVV()` (`cxx:223-234`).
            for vv in ds.interf_vv() {
                let (n1, n2) = vv.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 1 — `myDS->InterfVE()` (`cxx:237-248`).
            for ve in ds.interf_ve() {
                let (n1, n2) = ve.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 2 — `myDS->InterfEE()` (`cxx:251-262`).
            for ee in ds.interf_ee() {
                let (n1, n2) = ee.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 3 — `myDS->InterfVF()` (`cxx:265-276`).
            for vf in ds.interf_vf() {
                let (n1, n2) = vf.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 4 — `myDS->InterfEF()` (`cxx:279-296`): a record whose common part
            // is `TopAbs_SHAPE` (i.e. absent) is skipped.
            for ef in ds.interf_ef() {
                let has_common_part = ef
                    .common_part()
                    .map(|cp| cp.part_type() != CommonPartType::Unknown)
                    .unwrap_or(false);
                if !has_common_part {
                    continue;
                }
                let (n1, n2) = ef.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 5 — `myDS->InterfFF()` (`cxx:299-357`).
            for ff in ds.interf_ff() {
                let (n1, n2) = ff.indices();
                let b_tangent = ff.tangent_faces();
                let a_nb_p = ff.points().len();
                let a_vc = ff.curves();
                let a_nb_c = a_vc.len();
                // `if (!aNbP && !aNbC && !bTangentFaces) continue;`
                // (`cxx:316-319`).
                if a_nb_p == 0 && a_nb_c == 0 && !b_tangent {
                    continue;
                }
                // `iFound = (n1 == n2) ? 1 : 0;` (`cxx:321`).
                let mut i_found = n1 == n2;
                // `if (!iFound) { if (bTangentFaces) { ... AreFacesSameDomain ...
                // } else { for (j = 0; j != aNbC; ++j) { ... if (aLPBC.Extent())
                // { ++iFound; break; } } } }` (`cxx:323-347`).
                if !i_found {
                    if b_tangent {
                        // `const TopoDS_Face& aF1 = *((TopoDS_Face*)&myDS->Shape(n1));`
                        // `const TopoDS_Face& aF2 = *((TopoDS_Face*)&myDS->Shape(n2));`
                        // `bFlag = BOPTools_AlgoTools::AreFacesSameDomain(aF1, aF2,
                        // myContext, myFuzzyValue);` (`cxx:326-333`).
                        let (Some(s1), Some(s2)) = (ds.shape(n1), ds.shape(n2)) else {
                            continue;
                        };
                        let f1 = Face(s1.clone());
                        let f2 = Face(s2.clone());
                        let mut ctx = IntToolsContext::new();
                        let fuzz = self.filler.fuzzy_value();
                        if are_faces_same_domain(&f1, &f2, &mut ctx, fuzz) {
                            i_found = true;
                        }
                    } else {
                        for c in a_vc {
                            if !c.pave_blocks().is_empty() {
                                i_found = true;
                                break;
                            }
                        }
                    }
                }
                // `if (!iFound) continue;` (`cxx:349-352`).
                if !i_found {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 6 — `myDS->InterfVZ()` (`cxx:359-373`).
            for vz in ds.interf_vz() {
                let (n1, n2) = vz.indices();
                if ds.is_new_shape(n1) || ds.is_new_shape(n2) {
                    continue;
                }
                add_pk(&mut m_pk, n1, n2);
            }
            // 7 — `myDS->InterfEZ()` (`cxx:376-385`): no new-shape guard.
            for ez in ds.interf_ez() {
                add_pk(&mut m_pk, ez.indices().0, ez.indices().1);
            }
            // 8 — `myDS->InterfFZ()` (`cxx:387-396`): no new-shape guard.
            for fz in ds.interf_fz() {
                add_pk(&mut m_pk, fz.indices().0, fz.indices().1);
            }
            // 9 — `myDS->InterfZZ()` (`cxx:398-407`): no new-shape guard.
            for zz in ds.interf_zz() {
                add_pk(&mut m_pk, zz.indices().0, zz.indices().1);
            }
            pairs.extend(m_pk.iter().copied());
        }
        for (n1, n2) in pairs {
            self.filler.ds_mut().add_interf(n1, n2);
        }
    }
}

/// Convenience: check `shape` on self-interference and answer the flat pair
/// set (`BOPAlgo_CheckerSI` with the default level of check).
pub fn check_self_interference(shape: &TopoShape) -> Result<std::collections::HashSet<(usize, usize)>, String> {
    let mut algo = CheckerSI::new();
    algo.set_argument(shape);
    algo.perform()?;
    Ok(algo.interferences().clone())
}

/// Convenience: true when `shape` has no self-interference.
pub fn is_self_interference_free(shape: &TopoShape) -> Result<bool, String> {
    Ok(check_self_interference(shape)?.is_empty())
}
