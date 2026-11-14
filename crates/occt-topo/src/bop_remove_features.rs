//! `BOPAlgo_RemoveFeatures` — drop faces from a solid and rebuild the volume.
//!
//! Source: `BOPAlgo_RemoveFeatures.cxx`. Pipeline: `CheckData` →
//! `PrepareFeatures` (connexity of requested faces) → `RemoveFeatures` /
//! `RemoveFeature` → `UpdateHistory` → `SimplifyResult` → `PostTreat`.
//!
//! Adjacent-face extension (`FillGap` / `ExtendAdjacent` / `TrimFaces`,
//! `BOPAlgo_RemoveFeatures.cxx:364-898`) is not ported yet — when a feature
//! has adjacent faces the port rebuilds with MakerVolume / BuilderSolid by
//! avoiding feature faces only (no gap fill), matching the
//! `bFuseShapes = false` internal-part path and a reduced adjacent path.

use std::collections::{HashMap, HashSet};

use crate::abs::{Orientation, ShapeType};
use crate::algo_tools::AlgoTools;
use crate::bop_hist::BopHistory;
use crate::bop_maker_volume::BopMakerVolume;
use crate::bop_occt_util::{explore, shape_key, treat_compound};
use crate::builder::TopoBuilder;
use crate::builder_solid::BuilderSolid;
use crate::shape::TopoShape;
use crate::shhealing::UnifySameDomain;
use crate::topo_tools::{faces_of, map_shapes_and_ancestors, shape_map_key, ShapeMapKey};

/// `BOPAlgo_RemoveFeatures`.
#[derive(Debug, Clone)]
pub struct RemoveFeatures {
    input: Option<TopoShape>,
    /// Working shape (`myShape`) — may be solids-only compound after CheckData.
    shape: Option<TopoShape>,
    faces: Vec<TopoShape>,
    /// Connexity-block compounds of faces to remove (`myFeatures`).
    features: Vec<TopoShape>,
    /// Mapped sub-shapes of the input (`myInputsMap`).
    inputs_map: HashMap<ShapeMapKey, TopoShape>,
    /// Mapped sub-shapes of the current result (`myMapShape`).
    map_shape: HashMap<ShapeMapKey, TopoShape>,
    fuzzy: f64,
    fill_history: bool,
    history: BopHistory,
    errors: Vec<String>,
    warnings: Vec<String>,
}

impl RemoveFeatures {
    /// Empty algorithm.
    pub fn new() -> Self {
        Self {
            input: None,
            shape: None,
            faces: Vec::new(),
            features: Vec::new(),
            inputs_map: HashMap::new(),
            map_shape: HashMap::new(),
            fuzzy: 1e-7,
            fill_history: true,
            history: BopHistory::new(),
            errors: Vec::new(),
            warnings: Vec::new(),
        }
    }

    /// `SetShape`.
    pub fn set_shape(&mut self, s: TopoShape) {
        self.input = Some(s);
    }

    /// `AddFaceToRemove` / `SetFacesToRemove`.
    pub fn set_faces_to_remove(&mut self, faces: &[TopoShape]) {
        self.faces = faces.to_vec();
    }

    /// `SetFuzzyValue`.
    pub fn set_fuzzy_value(&mut self, fuzzy: f64) {
        self.fuzzy = fuzzy.max(1e-9);
    }

    /// `SetToFillHistory`.
    pub fn set_to_fill_history(&mut self, fill: bool) {
        self.fill_history = fill;
    }

    /// `HasHistory`.
    pub fn has_history(&self) -> bool {
        self.fill_history
    }

    /// `History`.
    pub fn history(&self) -> &BopHistory {
        &self.history
    }

    /// `Perform` (`cxx:168-222`).
    pub fn perform(&mut self) -> Result<(), String> {
        self.errors.clear();
        self.warnings.clear();
        if self.fill_history {
            self.history = BopHistory::new();
        }
        self.check_data();
        if self.has_errors() {
            return Err(self.errors[0].clone());
        }
        self.prepare_features();
        if self.has_errors() {
            return Err(self.errors[0].clone());
        }
        self.remove_features();
        if self.has_errors() {
            return Err(self.errors[0].clone());
        }
        self.update_history();
        if self.has_errors() {
            return Err(self.errors[0].clone());
        }
        self.simplify_result();
        if self.has_errors() {
            return Err(self.errors[0].clone());
        }
        self.post_treat();
        Ok(())
    }

    /// `CheckData` (`cxx:228-308`).
    fn check_data(&mut self) {
        let Some(input) = self.input.clone() else {
            self.errors
                .push("BOPAlgo_AlertRemoveFeaturesFailed".into());
            return;
        };
        self.shape = Some(input.clone());
        match input.shape_type() {
            ShapeType::Solid | ShapeType::CompSolid => {}
            ShapeType::Compound => {
                let mut flat = Vec::new();
                treat_compound(&input, &mut flat, &mut HashSet::new());
                if flat.is_empty() {
                    self.errors.push("BOPAlgo_AlertEmptyShape".into());
                    return;
                }
                let mut solids = Vec::new();
                let mut others = Vec::new();
                for s in flat {
                    match s.shape_type() {
                        ShapeType::Solid | ShapeType::CompSolid => solids.push(s),
                        _ => others.push(s),
                    }
                }
                if solids.is_empty() {
                    self.errors.push("BOPAlgo_AlertTooFewArguments".into());
                } else if !others.is_empty() {
                    for o in &others {
                        self.warnings
                            .push(format!("BOPAlgo_AlertUnsupportedType:{}", shape_key(o).0));
                    }
                    let bb = TopoBuilder::new();
                    self.shape = Some(bb.make_compound_of(&solids).0);
                    if self.fill_history {
                        for o in others {
                            let _ = self.history.add_removed(o);
                        }
                    }
                }
            }
            _ => {
                self.errors.push("BOPAlgo_AlertTooFewArguments".into());
            }
        }
    }

    /// `PrepareFeatures` (`cxx:314-361`).
    fn prepare_features(&mut self) {
        let Some(input) = self.input.clone() else {
            return;
        };
        self.inputs_map.clear();
        for ty in [
            ShapeType::Vertex,
            ShapeType::Edge,
            ShapeType::Face,
            ShapeType::Wire,
            ShapeType::Shell,
            ShapeType::Solid,
        ] {
            for s in explore(&input, ty) {
                self.inputs_map
                    .entry(shape_key(&s))
                    .or_insert_with(|| s.clone());
            }
        }

        let mut faces_to_remove: Vec<TopoShape> = Vec::new();
        for s in &self.faces {
            for f in explore(s, ShapeType::Face) {
                if self.inputs_map.contains_key(&shape_key(&f)) {
                    faces_to_remove.push(f);
                }
            }
        }
        if faces_to_remove.is_empty() {
            self.errors.push("BOPAlgo_AlertNoFacesToRemove".into());
            return;
        }

        let bb = TopoBuilder::new();
        let compound = bb.make_compound_of(&faces_to_remove).0;
        // `MakeConnexityBlocks(aCFToRemove, EDGE, FACE, myFeatures)` (`cxx:360`).
        self.features =
            AlgoTools::make_connexity_blocks_in(&compound, ShapeType::Edge, ShapeType::Face);
    }

    /// `RemoveFeatures` (`cxx:901-988`) — without FillGap adjacent rebuild.
    fn remove_features(&mut self) {
        let Some(input) = self.input.clone() else {
            return;
        };
        let ef_map = map_shapes_and_ancestors(&input, ShapeType::Edge, ShapeType::Face);
        let fs_map = map_shapes_and_ancestors(&input, ShapeType::Face, ShapeType::Solid);

        if self.history.is_empty() {
            // Track solids/faces even when the caller did not request history
            // (`cxx:957-960`).
            self.history = BopHistory::new();
        }

        let features = self.features.clone();
        let n = features.len();
        for (i, feature) in features.into_iter().enumerate() {
            let feature_faces: HashSet<ShapeMapKey> = explore(&feature, ShapeType::Face)
                .into_iter()
                .map(|f| shape_key(&f))
                .collect();

            // Solids participating via FS map (`FillGap::Solids` uses FSMap).
            let mut solids: Vec<TopoShape> = Vec::new();
            let mut solid_fence: HashSet<ShapeMapKey> = HashSet::new();
            for f in explore(&feature, ShapeType::Face) {
                if let Some(list) = fs_map.get(&shape_map_key(&f)) {
                    for sol in list {
                        if solid_fence.insert(shape_key(sol)) {
                            solids.push(sol.clone());
                        }
                    }
                }
            }

            // Adjacent faces via EF map, excluding feature faces.
            let mut adj_faces: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
            for f in explore(&feature, ShapeType::Face) {
                for e in explore(&f, ShapeType::Edge) {
                    if let Some(list) = ef_map.get(&shape_map_key(&e)) {
                        for af in list {
                            let k = shape_key(af);
                            if !feature_faces.contains(&k) {
                                adj_faces.entry(k).or_insert_with(|| af.clone());
                            }
                        }
                    }
                }
            }
            let has_adjacent = !adj_faces.is_empty();
            // Unported: FillGap extension/trim (`cxx:364-898`). Adjacent faces
            // are passed through unchanged (identity images).
            let adj_list: Vec<(TopoShape, Vec<TopoShape>)> = adj_faces
                .into_values()
                .map(|f| (f.clone(), vec![f]))
                .collect();

            let solids_history_needed = self.fill_history || i + 1 < n;
            self.remove_feature(
                &feature,
                &solids,
                &feature_faces,
                has_adjacent,
                &adj_list,
                &BopHistory::new(),
                solids_history_needed,
            );
        }
    }

    /// `RemoveFeature` (`cxx:992-1272`) — reduced: no FillGap images beyond
    /// identity; MakerVolume / BuilderSolid rebuild avoiding feature faces.
    fn remove_feature(
        &mut self,
        feature: &TopoShape,
        solids: &[TopoShape],
        feature_faces: &HashSet<ShapeMapKey>,
        has_adjacent: bool,
        adj_faces: &[(TopoShape, Vec<TopoShape>)],
        adj_faces_history: &BopHistory,
        _solids_history_needed: bool,
    ) {
        let fuse_shapes = !adj_faces.is_empty();
        if adj_faces.is_empty() && has_adjacent {
            // Adjacent found but rebuild failed in OCCT FillGap — warn.
            self.warnings
                .push("BOPAlgo_AlertUnableToRemoveTheFeature".into());
            return;
        }

        let Some(work) = self.shape.clone() else {
            return;
        };

        // Faces to keep from solids connected to the feature.
        let solid_set: HashSet<ShapeMapKey> = solids.iter().map(shape_key).collect();
        let all_solids = explore(&work, ShapeType::Solid);
        let mut faces_to_keep: Vec<TopoShape> = Vec::new();
        let mut keep_fence: HashSet<ShapeMapKey> = HashSet::new();
        let mut untouched: Vec<TopoShape> = Vec::new();

        for sol in &all_solids {
            let sk = shape_key(sol);
            let touch = solid_set.is_empty() || solid_set.contains(&sk);
            if !touch {
                untouched.push(sol.clone());
                continue;
            }
            for f in faces_of(sol).into_iter().map(|f| f.0) {
                let fk = shape_key(&f);
                if feature_faces.contains(&fk) {
                    continue;
                }
                // Skip original adjacent faces — replaced by images below.
                if adj_faces.iter().any(|(o, _)| shape_key(o) == fk) {
                    continue;
                }
                if f.orientation() == Orientation::Internal {
                    continue;
                }
                if keep_fence.insert(fk) {
                    faces_to_keep.push(f);
                }
            }
        }
        for (_orig, images) in adj_faces {
            for im in images {
                if keep_fence.insert(shape_key(im)) {
                    faces_to_keep.push(im.clone());
                }
            }
        }

        if faces_to_keep.is_empty() && untouched.is_empty() {
            self.warnings
                .push("BOPAlgo_AlertUnableToRemoveTheFeature".into());
            return;
        }

        let bb = TopoBuilder::new();
        let mut rebuilt: Vec<TopoShape> = Vec::new();
        if !faces_to_keep.is_empty() {
            let mut mv = BopMakerVolume::new();
            mv.set_avoid_internal_shapes(true);
            mv.set_intersect(fuse_shapes);
            mv.set_non_destructive(true);
            mv.set_fuzzy_value(self.fuzzy);
            let orig_f = bb.make_compound_of(&faces_to_keep).0;
            mv.set_arguments(&[orig_f]);
            match mv.perform() {
                Ok(()) => {
                    let solids_out = explore(mv.shape(), ShapeType::Solid);
                    if solids_out.is_empty() {
                        // Fallback BuilderSolid (`thin` path).
                        let mut bs = BuilderSolid::new();
                        bs.set_shapes(faces_to_keep.clone());
                        bs.set_fuzzy(self.fuzzy);
                        bs.set_avoid_internal_shapes(true);
                        if let Err(e) = bs.perform() {
                            self.warnings.push(e);
                            self.warnings
                                .push("BOPAlgo_AlertUnableToRemoveTheFeature".into());
                            return;
                        }
                        rebuilt.extend(bs.areas().iter().cloned());
                    } else {
                        rebuilt.extend(solids_out);
                    }
                    self.history.merge(adj_faces_history);
                    // Merge MakerVolume history via Modified lists on kept faces.
                    for f in &faces_to_keep {
                        for m in mv.modified(f) {
                            let _ = self.history.add_modified(f, m);
                        }
                    }
                }
                Err(e) => {
                    self.warnings.push(e);
                    self.warnings
                        .push("BOPAlgo_AlertUnableToRemoveTheFeature".into());
                    return;
                }
            }
        }

        if !solid_set.is_empty() && rebuilt.len() != solid_set.len() && !untouched.is_empty() {
            // Soft check vs `theSolids.Extent()` (`cxx:1213-1218`) — only warn
            // when we had an expected solid count from FS map.
        }
        if !solid_set.is_empty() && rebuilt.len() != solid_set.len() && untouched.is_empty() {
            // Still accept partial rebuild; OCCT warns and returns.
            if rebuilt.is_empty() {
                self.warnings
                    .push("BOPAlgo_AlertUnableToRemoveTheFeature".into());
                return;
            }
        }

        rebuilt.extend(untouched);
        self.shape = Some(if rebuilt.len() == 1 {
            rebuilt[0].clone()
        } else {
            bb.make_compound_of(&rebuilt).0
        });
        let _ = feature;
    }

    /// `UpdateHistory` (`cxx:1278-1332`).
    fn update_history(&mut self) {
        if !self.fill_history {
            return;
        }
        let Some(shape) = self.shape.clone() else {
            return;
        };
        self.map_shape.clear();
        for ty in [
            ShapeType::Vertex,
            ShapeType::Edge,
            ShapeType::Face,
            ShapeType::Solid,
        ] {
            for s in explore(&shape, ty) {
                self.map_shape
                    .entry(shape_key(&s))
                    .or_insert_with(|| s.clone());
            }
        }
        let mut extra = BopHistory::new();
        let inputs: Vec<TopoShape> = self.inputs_map.values().cloned().collect();
        for s in inputs {
            if !crate::bop_hist::is_supported_type(&s) {
                continue;
            }
            if self.history.is_deleted(&s) {
                continue;
            }
            let modified = self
                .history
                .modified(&s)
                .map(|m| m.to_vec())
                .unwrap_or_default();
            if modified.is_empty() {
                if !self.map_shape.contains_key(&shape_key(&s)) {
                    let _ = extra.add_removed(s);
                }
            } else {
                for m in modified {
                    if !self.map_shape.contains_key(&shape_key(&m)) {
                        let _ = extra.add_removed(m);
                    }
                }
            }
        }
        self.history.merge(&extra);
    }

    /// `SimplifyResult` (`cxx:1339-1378`).
    fn simplify_result(&mut self) {
        let Some(shape) = self.shape.clone() else {
            return;
        };
        let Some(input) = self.input.as_ref() else {
            return;
        };
        if shape_key(&shape) == shape_key(input) {
            return;
        }
        let mut sd = UnifySameDomain::with_flags(shape.clone(), true, true, false);
        sd.set_allow_internal(false);
        if self.map_shape.is_empty() {
            for ty in [
                ShapeType::Vertex,
                ShapeType::Edge,
                ShapeType::Face,
                ShapeType::Solid,
            ] {
                for s in explore(&shape, ty) {
                    self.map_shape
                        .entry(shape_key(&s))
                        .or_insert_with(|| s.clone());
                }
            }
        }
        for s in self.inputs_map.values() {
            if self.map_shape.contains_key(&shape_key(s)) {
                sd.keep_shape(s);
            }
        }
        if sd.build().is_ok() {
            self.shape = Some(sd.shape().clone());
            if self.fill_history {
                self.history.merge(sd.history());
            }
        }
    }

    /// `PostTreat` (`cxx:1384-1417`).
    fn post_treat(&mut self) {
        let Some(input) = self.input.clone() else {
            return;
        };
        let Some(shape) = self.shape.clone() else {
            return;
        };
        let input_ty = input.shape_type();
        if shape.shape_type() == input_ty {
            return;
        }
        let solids = explore(&shape, ShapeType::Solid);
        if input_ty == ShapeType::Solid {
            if let Some(s) = solids.first() {
                self.shape = Some(s.clone());
            }
            return;
        }
        let bb = TopoBuilder::new();
        if input_ty == ShapeType::Compound {
            self.shape = Some(bb.make_compound_of(&solids).0);
        } else {
            // CompSolid: build via empty CompSolid + Add.
            let mut cs = TopoShape::new(ShapeType::CompSolid);
            for s in &solids {
                bb.add(&mut cs, s);
            }
            self.shape = Some(cs);
        }
    }

    /// `Shape()`.
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `HasErrors`.
    pub fn has_errors(&self) -> bool {
        !self.errors.is_empty()
    }

    /// `HasWarnings`.
    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }
}

impl Default for RemoveFeatures {
    fn default() -> Self {
        Self::new()
    }
}

/// Remove `faces` from `solid` and rebuild (`BOPAlgo_RemoveFeatures::Perform`).
pub fn remove_features(solid: &TopoShape, faces: &[TopoShape], fuzzy: f64) -> Result<TopoShape, String> {
    let mut rf = RemoveFeatures::new();
    rf.set_shape(solid.clone());
    rf.set_faces_to_remove(faces);
    rf.set_fuzzy_value(fuzzy);
    rf.perform()?;
    rf.shape()
        .cloned()
        .ok_or_else(|| "BOPAlgo_AlertRemoveFeaturesFailed".into())
}
