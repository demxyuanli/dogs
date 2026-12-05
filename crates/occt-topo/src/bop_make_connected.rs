//! `BOPAlgo_MakeConnected` — make touching shapes connected (glued), associate
//! their border elements with the input "materials", and optionally make the
//! result periodic / repeated.
//!
//! Source: `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_MakeConnected.cxx` (322
//! lines) and `.hxx` (261 lines), OCCT 8.0.1.
//!
//! | OCCT method                        | Rust function                          |
//! |------------------------------------|----------------------------------------|
//! | `Perform` (`cxx:30-56`)            | [`MakeConnected::perform`]             |
//! | `CheckData` (`cxx:64-106`)         | [`MakeConnected::check_data`]          |
//! | `MakeConnected` (`cxx:110-154`)    | [`MakeConnected::make_connected`]      |
//! | `FillOrigins` (`cxx:158-202`)      | [`MakeConnected::fill_origins`]        |
//! | `AssociateMaterials` (`cxx:208-262`) | [`MakeConnected::associate_materials`] |
//! | `Update` (`cxx:268-286`)           | [`MakeConnected::update`]              |
//! | `MakePeriodic` (`cxx:292-316`)     | [`MakeConnected::make_periodic`]       |
//! | `RepeatShape` (`cxx:322-344`)      | [`MakeConnected::repeat_shape`]        |
//! | `ClearRepetitions` (`cxx:350-369`) | [`MakeConnected::clear_repetitions`]   |
//!
//! # Prerequisites
//!
//! Every collaborator is already ported: [`crate::bop_builder2::BopBuilder`]
//! (`BOPAlgo_Builder`, used as the gluer with `BOPAlgo_GlueShift`),
//! [`crate::bop_make_periodic::MakePeriodic`] (`BOPAlgo_MakePeriodic`),
//! [`crate::bop_hist::BopHistory`] (`BRepTools_History`),
//! [`crate::bop_occt_util::treat_compound`] (`BOPTools_AlgoTools::TreatCompound`)
//! and [`crate::algo_tools_range::dimension`] (`BOPTools_AlgoTools::Dimension`).
//!
//! # Deviations
//!
//! * `BOPAlgo_Options::myRunParallel` is inert in the port, so
//!   `aGluer.SetRunParallel(myRunParallel)` /
//!   `myPeriodicityMaker.SetRunParallel(myRunParallel)` have no counterpart.
//! * `myAllInputsMap` is an `NCollection_IndexedMap`; the port keeps the same
//!   index-stable order through [`crate::topo_tools::all_subshapes`], whose
//!   `IsSame` key (`TShape` + `Location`) matches `TopTools_ShapeMapHasher`.
//! * `myOrigins` / `myMaterials` are `NCollection_DataMap` keyed by
//!   `TopTools_ShapeMapHasher` and (for `myMaterials`) by the *oriented* shape
//!   `theS.Oriented(TopAbs_FORWARD)`. The port keys both maps by
//!   [`ShapeMapKey`]; `MaterialsOnPositiveSide` / `MaterialsOnNegativeSide`
//!   re-orient the query shape the way `hxx:184-195` does.
//! * `NCollection_List::Contains` uses `IsSame` (orientation-insensitive); the
//!   port compares through [`crate::bop_occt_util::shape_key`].
//! * `BOPAlgo_Alert*` become the `errors` / `warnings` strings of the
//!   algorithm, mirroring the alert names of `hxx:67-77`.

use std::collections::HashMap;

use crate::abs::ShapeType;
use crate::algo_tools_range::dimension;
use crate::bop_builder2::BopBuilder;
use crate::bop_hist::{is_supported_type, BopHistory};
use crate::bop_make_periodic::{MakePeriodic, PeriodicityParams};
use crate::bop_occt_util::{shape_key, treat_compound};
use crate::builder::TopoBuilder;
use crate::pave_filler::GlueEnum;
use crate::shape::TopoShape;
use crate::topo_tools::{all_subshapes, ShapeMapKey};

/// Key of `myMaterials` (`BOPAlgo_MakeConnected.hxx:280-282`).
///
/// The map is declared *without* a hasher, so it keys on `TopoDS_Shape`'s own
/// `operator==` — `IsEqual`, i.e. same `TShape`, same location **and** same
/// orientation. [`crate::bop_occt_util::shape_key`] is `TopTools_ShapeMapHasher`
/// (`IsSame`) and would drop the orientation, which `MaterialsOnPositiveSide` /
/// `MaterialsOnNegativeSide` (`hxx:184-195`) depend on.
fn oriented_key(s: &TopoShape) -> (usize, occt_core::toploc::LocationKey, u8) {
    (
        std::sync::Arc::as_ptr(&s.tshape) as usize,
        s.location().key(),
        s.orientation() as u8,
    )
}

/// `BOPAlgo_MakeConnected` — glue the arguments, associate the materials and
/// drive the periodicity tool.
#[derive(Debug, Clone, Default)]
pub struct MakeConnected {
    /// `myArguments` (`hxx:273`).
    arguments: Vec<TopoShape>,
    /// `myAllInputsMap` (`hxx:274-275`) — every BRep sub-element of the inputs,
    /// in `TopExp::MapShapes` order.
    all_inputs_map: Vec<TopoShape>,
    /// `myPeriodicityMaker` (`hxx:277`).
    periodicity_maker: MakePeriodic,
    /// `myMaterials` (`hxx:280-282`) — border element → materials. Keyed by
    /// [`oriented_key`] (`IsEqual`, orientation included).
    materials: HashMap<(usize, occt_core::toploc::LocationKey, u8), Vec<TopoShape>>,
    /// `myOrigins` (`hxx:283-286`) — result shape → input shapes.
    origins: HashMap<ShapeMapKey, Vec<TopoShape>>,
    /// `myGlueHistory` (`hxx:288`).
    glue_history: Option<BopHistory>,
    /// `myHistory` (`hxx:289-291`).
    history: Option<BopHistory>,
    /// `myGlued` (`hxx:293`).
    glued: Option<TopoShape>,
    /// `myShape` (`hxx:294`).
    shape: Option<TopoShape>,
    /// Fatal alerts.
    errors: Vec<String>,
    /// Non-fatal alerts.
    warnings: Vec<String>,
}

impl MakeConnected {
    /// Empty constructor (`hxx:138-140`).
    pub fn new() -> Self {
        Self::default()
    }

    /// `SetArguments(theArgs)` (`hxx:144`).
    pub fn set_arguments(&mut self, args: &[TopoShape]) {
        self.arguments = args.to_vec();
    }

    /// `AddArgument(theS)` (`hxx:149`).
    pub fn add_argument(&mut self, s: TopoShape) {
        self.arguments.push(s);
    }

    /// `Arguments()` (`hxx:152`).
    pub fn arguments(&self) -> &[TopoShape] {
        &self.arguments
    }

    /// `HasErrors()`.
    pub fn has_errors(&self) -> bool {
        !self.errors.is_empty()
    }

    /// `HasWarnings()`.
    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }

    /// The error alerts of the last run.
    pub fn errors(&self) -> &[String] {
        &self.errors
    }

    /// The warning alerts of the last run.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// `Shape()` (`hxx:219`) — the resulting connected (glued) shape.
    pub fn shape(&self) -> Option<&TopoShape> {
        self.glued.as_ref()
    }

    /// `PeriodicShape()` (`hxx:222`) — the periodic & repeated shape.
    pub fn periodic_shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `History()` (`hxx:200`).
    pub fn history(&self) -> Option<&BopHistory> {
        self.history.as_ref()
    }

    /// `PeriodicityTool()` (`hxx:177`).
    pub fn periodicity_tool(&self) -> &MakePeriodic {
        &self.periodicity_maker
    }

    /// `GetModified(theS)` (`hxx:205-208`).
    pub fn get_modified(&self, s: &TopoShape) -> &[TopoShape] {
        self.history
            .as_ref()
            .and_then(|h| h.modified(s))
            .unwrap_or(&[])
    }

    /// `GetOrigins(theS)` (`hxx:211-215`) — the input shapes from which `s` was
    /// created.
    pub fn get_origins(&self, s: &TopoShape) -> &[TopoShape] {
        self.origins.get(&shape_key(s)).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// `MaterialsOnPositiveSide(theS)` (`hxx:184-188`): the original shapes
    /// whose images contain `s` with `TopAbs_FORWARD` orientation.
    pub fn materials_on_positive_side(&self, s: &TopoShape) -> &[TopoShape] {
        let q = s.oriented(crate::abs::Orientation::Forward);
        self.materials.get(&oriented_key(&q)).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// `MaterialsOnNegativeSide(theS)` (`hxx:191-195`): the original shapes
    /// whose images contain `s` with `TopAbs_REVERSED` orientation.
    pub fn materials_on_negative_side(&self, s: &TopoShape) -> &[TopoShape] {
        let q = s.oriented(crate::abs::Orientation::Reversed);
        self.materials.get(&oriented_key(&q)).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// `Clear()` (`hxx:227-241`).
    pub fn clear(&mut self) {
        self.arguments.clear();
        self.all_inputs_map.clear();
        self.periodicity_maker.clear();
        self.origins.clear();
        self.materials.clear();
        if let Some(h) = self.glue_history.as_mut() {
            h.clear();
        }
        if let Some(h) = self.history.as_mut() {
            h.clear();
        }
        self.glued = None;
        self.shape = None;
        self.errors.clear();
        self.warnings.clear();
    }

    /// `Perform()` (`cxx:30-56`).
    pub fn perform(&mut self) {
        // `CheckData(); if (HasErrors()) return;` (`cxx:32-37`).
        self.check_data();
        if self.has_errors() {
            return;
        }
        // `if (myHistory.IsNull()) myHistory = new BRepTools_History;`
        // (`cxx:39-42`).
        if self.history.is_none() {
            self.history = Some(BopHistory::new());
        }
        // `MakeConnected(); if (HasErrors()) return;` (`cxx:45-49`).
        self.make_connected();
        if self.has_errors() {
            return;
        }
        // `AssociateMaterials(); if (HasErrors()) return;` (`cxx:52-55`).
        self.associate_materials();
    }

    /// `CheckData()` (`cxx:64-106`).
    fn check_data(&mut self) {
        // `if (myArguments.IsEmpty()) { AddError(new
        // BOPAlgo_AlertTooFewArguments()); return; }` (`cxx:67-71`).
        if self.arguments.is_empty() {
            self.errors.push("BOPAlgo_AlertTooFewArguments".into());
            return;
        }
        // `BOPTools_AlgoTools::TreatCompound(itLA.Value(), aLA, &aMFence);`
        // (`cxx:80-83`).
        let mut a_la: Vec<TopoShape> = Vec::new();
        let mut a_m_fence: std::collections::HashSet<ShapeMapKey> =
            std::collections::HashSet::new();
        for a in &self.arguments {
            treat_compound(a, &mut a_la, &mut a_m_fence);
        }
        // `if (aLA.IsEmpty()) { AddError(new BOPAlgo_AlertTooFewArguments());
        // return; }` (`cxx:86-91`).
        if a_la.is_empty() {
            self.errors.push("BOPAlgo_AlertTooFewArguments".into());
            return;
        }
        // `int iDim = BOPTools_AlgoTools::Dimension(itLA.Value()); for
        // (itLA.Next(); itLA.More(); itLA.Next()) { if (iDim !=
        // BOPTools_AlgoTools::Dimension(itLA.Value())) { AddError(new
        // BOPAlgo_AlertMultiDimensionalArguments()); return; } }`
        // (`cxx:94-105`).
        //
        // `aLA` comes out of `TreatCompound`, so every entry is a
        // non-compound shape ("Check dimensions of the extracted non-compound
        // shapes", `cxx:92`) and `Dimension` takes its elementary branch
        // (`BOPTools_AlgoTools_2.cxx:467-472`). That is
        // [`crate::algo_tools_range::dimension`]; the `AlgoTools::dimension`
        // overload reports the *maximum* child dimension of a compound and is a
        // different function.
        let i_dim = dimension(&a_la[0]);
        for s in a_la.iter().skip(1) {
            if i_dim != dimension(s) {
                self.errors.push("BOPAlgo_AlertMultiDimensionalArguments".into());
                return;
            }
        }
    }

    /// `MakeConnected()` (`cxx:110-154`).
    fn make_connected(&mut self) {
        // `if (myGlueHistory.IsNull()) myGlueHistory = new BRepTools_History;`
        // (`cxx:112-115`).
        if self.glue_history.is_none() {
            self.glue_history = Some(BopHistory::new());
        }
        if self.arguments.len() == 1 {
            // `if (myArguments.Extent() == 1) { myShape = myArguments.First();
            // }` (`cxx:117-121`).
            self.shape = Some(self.arguments[0].clone());
        } else {
            // `BOPAlgo_Builder aGluer; aGluer.SetArguments(myArguments);
            // aGluer.SetGlue(BOPAlgo_GlueShift);
            // aGluer.SetRunParallel(myRunParallel);
            // aGluer.SetNonDestructive(true); aGluer.Perform();` (`cxx:123-130`).
            let mut gluer = BopBuilder::new();
            gluer.set_arguments(&self.arguments);
            gluer.set_glue(GlueEnum::Shift);
            gluer.set_non_destructive(true);
            let glued = match gluer.perform() {
                Ok(s) => s,
                Err(_) => {
                    // `if (aGluer.HasErrors()) { ... AddError(new
                    // BOPAlgo_AlertUnableToGlue(aCW)); return; }`
                    // (`cxx:131-142`).
                    self.add_unable_to_glue();
                    return;
                }
            };
            if gluer.has_errors() {
                self.add_unable_to_glue();
                return;
            }
            // `myShape = aGluer.Shape();` (`cxx:143`).
            self.shape = Some(glued);
            // `myGlueHistory->Merge(aGluer.Arguments(), aGluer);
            // myHistory->Merge(myGlueHistory);` (`cxx:145-146`).
            let args = gluer.arguments().to_vec();
            let gluer_history = gluer.history().clone();
            if let Some(gh) = self.glue_history.as_mut() {
                gh.merge_algorithm(&args, &gluer_history);
            }
            if let (Some(gh), Some(h)) = (self.glue_history.as_ref(), self.history.as_mut()) {
                h.merge(gh);
            }
        }
        // `myGlued = myShape;` (`cxx:150`).
        self.glued = self.shape.clone();
        // `FillOrigins();` (`cxx:153`).
        self.fill_origins();
    }

    /// `AddError(new BOPAlgo_AlertUnableToGlue(aCW))` (`cxx:133-141`): the
    /// argument shapes are re-collected into a compound for the alert payload.
    fn add_unable_to_glue(&mut self) {
        let c = TopoBuilder::new().make_compound_of(&self.arguments).0;
        self.errors.push(format!(
            "BOPAlgo_AlertUnableToGlue({c:?})"
        ));
    }

    /// `FillOrigins()` (`cxx:158-202`).
    fn fill_origins(&mut self) {
        // `myOrigins.Clear();` (`cxx:160`).
        self.origins.clear();
        // `if (myAllInputsMap.IsEmpty()) { ... TopExp::MapShapes(itLA.Value(),
        // myAllInputsMap); }` (`cxx:163-169`).
        //
        // `myAllInputsMap` is an `NCollection_IndexedMap` with
        // `TopTools_ShapeMapHasher`, i.e. one entry per `IsSame` occurrence in
        // first-visit order. [`all_subshapes`] is that walk (root included).
        if self.all_inputs_map.is_empty() {
            let mut seen: std::collections::HashSet<ShapeMapKey> =
                std::collections::HashSet::new();
            for a in &self.arguments {
                for s in all_subshapes(a) {
                    if seen.insert(shape_key(&s)) {
                        self.all_inputs_map.push(s);
                    }
                }
            }
        }
        // `const int aNbS = myAllInputsMap.Extent(); for (int i = 1; i <= aNbS;
        // ++i) { const TopoDS_Shape& aS = myAllInputsMap(i); if
        // (!BRepTools_History::IsSupportedType(aS)) continue; ... }`
        // (`cxx:171-180`).
        let history = match self.history.as_ref() {
            Some(h) => h,
            None => return,
        };
        for a_s in &self.all_inputs_map {
            if !is_supported_type(a_s) {
                continue;
            }
            // `for (int j = 0; j < 2; ++j) { const NCollection_List<TopoDS_Shape>&
            // aLH = !j ? myHistory->Modified(aS) : myHistory->Generated(aS); ... }`
            // (`cxx:182-201`).
            for j in 0..2 {
                let a_lh: &[TopoShape] = if j == 0 {
                    history.modified(a_s).unwrap_or(&[])
                } else {
                    history.generated(a_s).unwrap_or(&[])
                };
                for a_hs in a_lh {
                    // `NCollection_List<TopoDS_Shape>* pLOr =
                    // myOrigins.ChangeSeek(aHS); if (!pLOr) pLOr =
                    // myOrigins.Bound(aHS, NCollection_List<TopoDS_Shape>());`
                    // (`cxx:190-194`).
                    let key = shape_key(a_hs);
                    // `if (!pLOr->Contains(aS)) pLOr->Append(aS);` (`cxx:195-198`).
                    let p_l_or = self.origins.entry(key).or_default();
                    if !p_l_or.iter().any(|e| shape_key(e) == shape_key(a_s)) {
                        p_l_or.push(a_s.clone());
                    }
                }
            }
        }
    }

    /// `AssociateMaterials()` (`cxx:208-262`).
    fn associate_materials(&mut self) {
        // `myMaterials.Clear();` (`cxx:210`).
        self.materials.clear();
        let my_shape = match self.shape.as_ref() {
            Some(s) => s.clone(),
            None => return,
        };
        // `BOPTools_AlgoTools::TreatCompound(myShape, aLShapes, &aMFence);`
        // (`cxx:214`).
        let mut a_l_shapes: Vec<TopoShape> = Vec::new();
        let mut a_m_fence: std::collections::HashSet<ShapeMapKey> =
            std::collections::HashSet::new();
        treat_compound(&my_shape, &mut a_l_shapes, &mut a_m_fence);
        // `if (aLShapes.IsEmpty()) return;` (`cxx:217-220`).
        if a_l_shapes.is_empty() {
            return;
        }
        // `const TopAbs_ShapeEnum aMaterialType = aLShapes.First().ShapeType();`
        // (`cxx:224`) with the element-type selection of `cxx:225-241`.
        let a_material_type = a_l_shapes[0].shape_type();
        let an_elem_type = match a_material_type {
            ShapeType::Solid | ShapeType::CompSolid => ShapeType::Face,
            ShapeType::Face | ShapeType::Shell => ShapeType::Edge,
            ShapeType::Edge | ShapeType::Wire => ShapeType::Vertex,
            // `else { return; }` (`cxx:238-240`).
            _ => return,
        };
        // `for (; itLS.More(); itLS.Next()) { const TopoDS_Shape& aS =
        // itLS.Value(); const NCollection_List<TopoDS_Shape>& aLOr =
        // GetOrigins(aS); const TopoDS_Shape& aSOr = aLOr.IsEmpty() ? aS :
        // aLOr.First(); TopExp_Explorer anExp(aS, anElemType); ... }`
        // (`cxx:243-261`).
        for a_s in &a_l_shapes {
            let a_s_or = {
                let a_l_or = self.get_origins(a_s);
                if a_l_or.is_empty() {
                    a_s.clone()
                } else {
                    a_l_or[0].clone()
                }
            };
            // `TopExp_Explorer anExp(aS, anElemType);` (`cxx:249`). The explorer
            // has no visited set and yields every occurrence — a seam edge
            // stored twice (Forward and Reversed) is visited twice, which is
            // what fills both the positive- and the negative-side material
            // lists. [`crate::bop_occt_util::explore`] goes through
            // `TopExp::MapShapes` and would collapse them.
            for an_element in crate::topo_tools::explorer_shapes(a_s, an_elem_type) {
                // `NCollection_List<TopoDS_Shape>* pLM =
                // myMaterials.ChangeSeek(anElement); if (!pLM) pLM =
                // myMaterials.Bound(anElement, NCollection_List<TopoDS_Shape>());
                // pLM->Append(aSOr);` (`cxx:252-259`).
                //
                // `myMaterials` is declared *without* a hasher
                // (`BOPAlgo_MakeConnected.hxx:280-282`), so it keys on
                // `TopoDS_Shape`'s own `operator==` — `IsEqual`, which also
                // compares the orientation — unlike `myOrigins`, which passes
                // `TopTools_ShapeMapHasher` (`hxx:283-286`, `IsSame`). The key
                // therefore keeps the element's orientation.
                self.materials
                    .entry(oriented_key(&an_element))
                    .or_default()
                    .push(a_s_or.clone());
            }
        }
    }

    /// `Update()` (`cxx:268-286`).
    fn update(&mut self) {
        // `myHistory->Clear(); if (!myGlueHistory.IsNull())
        // myHistory->Merge(myGlueHistory); if
        // (!myPeriodicityMaker.History().IsNull())
        // myHistory->Merge(myPeriodicityMaker.History());` (`cxx:270-279`).
        if let Some(h) = self.history.as_mut() {
            h.clear();
            if let Some(gh) = self.glue_history.as_ref() {
                h.merge(gh);
            }
            h.merge(self.periodicity_maker.history());
        }
        // `FillOrigins();` (`cxx:282`).
        self.fill_origins();
        // `AssociateMaterials();` (`cxx:285`).
        self.associate_materials();
    }

    /// `MakePeriodic(theParams)` (`cxx:292-316`).
    pub fn make_periodic(&mut self, params: &PeriodicityParams) {
        // `if (HasErrors()) return;` (`cxx:294-297`).
        if self.has_errors() {
            return;
        }
        // `myPeriodicityMaker.Clear(); myPeriodicityMaker.SetShape(myGlued);
        // myPeriodicityMaker.SetPeriodicityParameters(theParams);
        // myPeriodicityMaker.SetRunParallel(myRunParallel);
        // myPeriodicityMaker.Perform();` (`cxx:300-304`).
        let glued = match self.glued.clone() {
            Some(g) => g,
            None => return,
        };
        self.periodicity_maker.clear();
        self.periodicity_maker.set_shape(glued);
        self.periodicity_maker.set_periodicity_parameters(params.clone());
        self.periodicity_maker.perform();
        // `if (myPeriodicityMaker.HasErrors()) { AddWarning(new
        // BOPAlgo_AlertUnableToMakePeriodic(myShape)); return; }`
        // (`cxx:305-311`).
        if self.periodicity_maker.has_errors() {
            self.warnings
                .push(format!("BOPAlgo_AlertUnableToMakePeriodic({:?})", self.shape));
            return;
        }
        // `myShape = myPeriodicityMaker.Shape();` (`cxx:313`).
        self.shape = self.periodicity_maker.shape().cloned();
        // `Update();` (`cxx:316`).
        self.update();
    }

    /// `RepeatShape(theDirectionID, theTimes)` (`cxx:322-344`).
    pub fn repeat_shape(&mut self, direction_id: i32, times: i32) {
        // `if (HasErrors()) return;` (`cxx:324-327`).
        if self.has_errors() {
            return;
        }
        // `if (myPeriodicityMaker.Shape().IsNull() ||
        // myPeriodicityMaker.HasErrors()) { AddWarning(new
        // BOPAlgo_AlertShapeIsNotPeriodic(myShape)); return; }`
        // (`cxx:329-335`).
        if self.periodicity_maker.shape().is_none() || self.periodicity_maker.has_errors() {
            self.warnings
                .push(format!("BOPAlgo_AlertShapeIsNotPeriodic({:?})", self.shape));
            return;
        }
        // `myShape = myPeriodicityMaker.RepeatShape(theDirectionID, theTimes);`
        // (`cxx:337-338`).
        self.shape = Some(self.periodicity_maker.repeat_shape(direction_id, times).clone());
        // `Update();` (`cxx:341`).
        self.update();
    }

    /// `ClearRepetitions()` (`cxx:350-369`).
    pub fn clear_repetitions(&mut self) {
        // `if (HasErrors()) return;` (`cxx:352-355`).
        if self.has_errors() {
            return;
        }
        // `if (myPeriodicityMaker.Shape().IsNull() ||
        // myPeriodicityMaker.HasErrors()) { AddWarning(new
        // BOPAlgo_AlertShapeIsNotPeriodic(myShape)); return; }`
        // (`cxx:357-363`).
        if self.periodicity_maker.shape().is_none() || self.periodicity_maker.has_errors() {
            self.warnings
                .push(format!("BOPAlgo_AlertShapeIsNotPeriodic({:?})", self.shape));
            return;
        }
        // `myPeriodicityMaker.ClearRepetitions(); myShape =
        // myPeriodicityMaker.Shape();` (`cxx:365-366`).
        self.periodicity_maker.clear_repetitions();
        self.shape = self.periodicity_maker.shape().cloned();
        // `Update();` (`cxx:369`).
        self.update();
    }
}
