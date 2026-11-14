//! `BOPAlgo_MakePeriodic` — make a shape periodic in XYZ and optionally repeat it.
//!
//! Source: `BOPAlgo_MakePeriodic.cxx` / `.hxx`. Control flow follows
//! `Perform` → `CheckData` → `Trim` → `MakeIdentical`
//! (`SplitNegative` / `SplitPositive` / `SplitShape`) and `RepeatShape` /
//! `UpdateTwins`.

use std::collections::{HashMap, HashSet};

use occt_core::bnd::BndBox;
use occt_core::gp::dir::DirAxis;
use occt_core::gp::{GpDir, GpPnt, GpTrsf, GpVec};
use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::bop_builder2::BopBuilder;
use crate::bop_hist::{is_supported_type, BopHistory};
use crate::bop_occt_util::{explore, shape_key};
use crate::brep_algo_api::common;
use crate::brep_bnd_lib::add as bnd_add;
use crate::builder::TopoBuilder;
use crate::pave_filler::{GlueEnum, PaveFiller};
use crate::primitives::BRepPrimBox;
use crate::shape::TopoShape;
use crate::shape_ops::transformed_copy;
use crate::topo_tools::ShapeMapKey;

/// Periodic directions: X=0, Y=1, Z=2 (`MY_DIRECTIONS` in cxx).
fn direction(id: usize) -> GpDir {
    match id % 3 {
        0 => GpDir::from_axis(DirAxis::X),
        1 => GpDir::from_axis(DirAxis::Y),
        _ => GpDir::from_axis(DirAxis::Z),
    }
}

fn period_vec(id: usize, period: f64, sign: f64) -> GpVec {
    let d = direction(id);
    GpVec::new(sign * period * d.x(), sign * period * d.y(), sign * period * d.z())
}

fn set_coord(p: &mut GpPnt, id: usize, v: f64) {
    match id % 3 {
        0 => p.set_x(v),
        1 => p.set_y(v),
        _ => p.set_z(v),
    }
}

/// `BOPAlgo_MakePeriodic::PeriodicityParams` (`hxx`).
#[derive(Debug, Clone)]
pub struct PeriodicityParams {
    pub periodic: [bool; 3],
    pub period: [f64; 3],
    pub is_trimmed: [bool; 3],
    pub period_first: [f64; 3],
}

impl Default for PeriodicityParams {
    fn default() -> Self {
        Self {
            periodic: [false; 3],
            period: [0.0; 3],
            is_trimmed: [true; 3],
            period_first: [0.0; 3],
        }
    }
}

impl PeriodicityParams {
    /// `PeriodicityParams::Clear`.
    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

/// `BOPAlgo_MakePeriodic`.
#[derive(Debug, Clone)]
pub struct MakePeriodic {
    input_shape: Option<TopoShape>,
    params: PeriodicityParams,
    shape: Option<TopoShape>,
    repeated_shape: Option<TopoShape>,
    repeat_period: [f64; 3],
    twins: HashMap<ShapeMapKey, Vec<TopoShape>>,
    twin_keys: HashMap<ShapeMapKey, TopoShape>,
    repeated_twins: HashMap<ShapeMapKey, Vec<TopoShape>>,
    repeated_twin_keys: HashMap<ShapeMapKey, TopoShape>,
    split_history: BopHistory,
    history: BopHistory,
    errors: Vec<String>,
    warnings: Vec<String>,
}

impl Default for MakePeriodic {
    fn default() -> Self {
        Self::new()
    }
}

impl MakePeriodic {
    /// Empty constructor (`hxx`: repeat periods zero).
    pub fn new() -> Self {
        Self {
            input_shape: None,
            params: PeriodicityParams::default(),
            shape: None,
            repeated_shape: None,
            repeat_period: [0.0; 3],
            twins: HashMap::new(),
            twin_keys: HashMap::new(),
            repeated_twins: HashMap::new(),
            repeated_twin_keys: HashMap::new(),
            split_history: BopHistory::new(),
            history: BopHistory::new(),
            errors: Vec::new(),
            warnings: Vec::new(),
        }
    }

    /// `SetShape`.
    pub fn set_shape(&mut self, shape: TopoShape) {
        self.input_shape = Some(shape);
    }

    /// `SetPeriodicityParameters`.
    pub fn set_periodicity_parameters(&mut self, params: PeriodicityParams) {
        self.params = params;
    }

    /// `PeriodicityParameters`.
    pub fn periodicity_parameters(&self) -> &PeriodicityParams {
        &self.params
    }

    /// `ToDirectionID`.
    pub fn to_direction_id(direction_id: i32) -> usize {
        direction_id.unsigned_abs() as usize % 3
    }

    /// `MakePeriodic`.
    pub fn make_periodic(&mut self, direction_id: i32, is_periodic: bool, period: f64) {
        let id = Self::to_direction_id(direction_id);
        self.params.periodic[id] = is_periodic;
        self.params.period[id] = if is_periodic { period } else { 0.0 };
    }

    /// `MakeXPeriodic` / `MakeYPeriodic` / `MakeZPeriodic`.
    pub fn make_x_periodic(&mut self, is_periodic: bool, period: f64) {
        self.make_periodic(0, is_periodic, period);
    }
    pub fn make_y_periodic(&mut self, is_periodic: bool, period: f64) {
        self.make_periodic(1, is_periodic, period);
    }
    pub fn make_z_periodic(&mut self, is_periodic: bool, period: f64) {
        self.make_periodic(2, is_periodic, period);
    }

    /// `IsPeriodic`.
    pub fn is_periodic(&self, direction_id: i32) -> bool {
        self.params.periodic[Self::to_direction_id(direction_id)]
    }

    /// `Period`.
    pub fn period(&self, direction_id: i32) -> f64 {
        let id = Self::to_direction_id(direction_id);
        if self.params.periodic[id] {
            self.params.period[id]
        } else {
            0.0
        }
    }

    /// `SetTrimmed`.
    pub fn set_trimmed(&mut self, direction_id: i32, is_trimmed: bool, first: f64) {
        let id = Self::to_direction_id(direction_id);
        if self.is_periodic(id as i32) {
            self.params.is_trimmed[id] = is_trimmed;
            self.params.period_first[id] = if !is_trimmed { first } else { 0.0 };
        }
    }

    /// `IsInputTrimmed`.
    pub fn is_input_trimmed(&self, direction_id: i32) -> bool {
        self.params.is_trimmed[Self::to_direction_id(direction_id)]
    }

    /// `PeriodFirst`.
    pub fn period_first(&self, direction_id: i32) -> f64 {
        let id = Self::to_direction_id(direction_id);
        if !self.params.is_trimmed[id] {
            self.params.period_first[id]
        } else {
            0.0
        }
    }

    /// `HasErrors` / `HasWarnings`.
    pub fn has_errors(&self) -> bool {
        !self.errors.is_empty()
    }
    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }
    pub fn errors(&self) -> &[String] {
        &self.errors
    }
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// `Shape`.
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `RepeatedShape`.
    pub fn repeated_shape(&self) -> Option<&TopoShape> {
        self.repeated_shape.as_ref()
    }

    /// `History`.
    pub fn history(&self) -> &BopHistory {
        &self.history
    }

    /// `GetTwins`.
    pub fn get_twins(&self, s: &TopoShape) -> &[TopoShape] {
        let key = shape_key(s);
        let map = if self.repeated_twins.is_empty() {
            &self.twins
        } else {
            &self.repeated_twins
        };
        map.get(&key).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// `ClearRepetitions`.
    pub fn clear_repetitions(&mut self) {
        self.repeat_period = [0.0; 3];
        self.repeated_shape = None;
        self.repeated_twins.clear();
        self.repeated_twin_keys.clear();
        self.history.clear();
        self.history.merge(&self.split_history);
    }

    /// `Clear`.
    pub fn clear(&mut self) {
        self.params.clear();
        self.shape = None;
        self.split_history.clear();
        self.history.clear();
        self.errors.clear();
        self.warnings.clear();
        self.twins.clear();
        self.twin_keys.clear();
        self.clear_repetitions();
    }

    /// `Perform` (`cxx:49-73`).
    pub fn perform(&mut self) {
        self.errors.clear();
        self.warnings.clear();
        self.check_data();
        if self.has_errors() {
            return;
        }
        self.trim();
        if self.has_errors() {
            return;
        }
        self.make_identical();
    }

    /// `CheckData` (`cxx:79-91`).
    fn check_data(&mut self) {
        let ok = (0..3).any(|i| self.is_periodic(i) && self.period(i) >= CONFUSION);
        if !ok {
            self.errors
                .push("BOPAlgo_AlertNoPeriodicityRequired".into());
        }
    }

    /// `Trim` (`cxx:123-190`).
    fn trim(&mut self) {
        if self.is_input_trimmed(0) && self.is_input_trimmed(1) && self.is_input_trimmed(2) {
            return;
        }
        let Some(input) = self.input_shape.clone() else {
            self.errors.push("BOPAlgo_AlertUnableToTrim".into());
            return;
        };
        let mut bbox = BndBox::new();
        bnd_add(&input, &mut bbox, false);
        bbox.enlarge(0.1 * bbox.square_extent().sqrt());
        let mut p_min = bbox.corner_min();
        let mut p_max = bbox.corner_max();
        for i in 0..3usize {
            if self.is_input_trimmed(i as i32) {
                continue;
            }
            let first = self.period_first(i as i32);
            set_coord(&mut p_min, i, first);
            set_coord(&mut p_max, i, first + self.period(i as i32));
        }
        let trim_box = BRepPrimBox::make_box_corner(&p_min, &p_max)
            .solid
            .0
            .clone();
        match common(&input, &trim_box) {
            Ok(s) => {
                self.shape = Some(s);
                self.split_history = BopHistory::new();
                // History for the object only (`cxx:188-189`).
                // Full `Merge(anObj, aCommon)` needs Boolean history wiring —
                // mark: `BRepTools_History::Merge(anObj, aCommon)` not fully
                // ported for `BRepAlgoAPI_Common` here; split history starts empty.
            }
            Err(e) => {
                self.errors.push(e);
                self.errors.push("BOPAlgo_AlertUnableToTrim".into());
            }
        }
    }

    /// `MakeIdentical` (`cxx:197-225`).
    fn make_identical(&mut self) {
        if self.shape.is_none() {
            self.shape = self.input_shape.clone();
        }
        self.split_negative();
        if self.has_errors() {
            return;
        }
        self.split_positive();
        self.history = BopHistory::new();
        self.history.merge(&self.split_history);
    }

    /// `SplitNegative` (`cxx:232-256`).
    fn split_negative(&mut self) {
        for i in 0..3 {
            if !self.is_periodic(i) {
                continue;
            }
            let Some(shape) = self.shape.clone() else {
                return;
            };
            let mut trsf = GpTrsf::identity();
            trsf.set_translation_vec(&period_vec(i as usize, self.period(i), -1.0));
            let Ok(neg) = transformed_copy(&shape, &trsf) else {
                self.errors
                    .push("BOPAlgo_AlertUnableToMakeIdentical".into());
                return;
            };
            self.split_shape(&[neg], Some(()), None);
            if self.has_errors() {
                return;
            }
        }
    }

    /// `AddTwin` (`cxx:262-289`).
    fn add_twin(
        twins: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        twin_keys: &mut HashMap<ShapeMapKey, TopoShape>,
        s: &TopoShape,
        twin: &TopoShape,
    ) {
        let k = shape_key(s);
        twin_keys.entry(k.clone()).or_insert_with(|| s.clone());
        let list = twins.entry(k).or_default();
        if list.iter().any(|t| shape_key(t) == shape_key(twin)) {
            return;
        }
        list.push(twin.clone());
    }

    /// `SplitPositive` (`cxx:296-390`).
    fn split_positive(&mut self) {
        let Some(shape) = self.shape.clone() else {
            return;
        };
        let mut sub_shapes: Vec<TopoShape> = Vec::new();
        let mut fence: HashSet<ShapeMapKey> = HashSet::new();
        for ty in [
            ShapeType::Vertex,
            ShapeType::Edge,
            ShapeType::Face,
            ShapeType::Solid,
        ] {
            for s in explore(&shape, ty) {
                if fence.insert(shape_key(&s)) {
                    sub_shapes.push(s);
                }
            }
        }

        let mut tools: Vec<TopoShape> = Vec::new();
        let mut translation_hist: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
        let mut translation_keys: HashMap<ShapeMapKey, TopoShape> = HashMap::new();

        for i in 0..3 {
            if !self.is_periodic(i) {
                continue;
            }
            let mut trsf = GpTrsf::identity();
            trsf.set_translation_vec(&period_vec(i as usize, self.period(i), 1.0));
            let Ok(pos) = transformed_copy(&shape, &trsf) else {
                self.errors
                    .push("BOPAlgo_AlertUnableToMakeIdentical".into());
                return;
            };
            tools.push(pos.clone());

            // Fill translation history: Modified(S) → first image under Transform.
            // `BRepBuilderAPI_Transform` with copy=false maps each supported
            // sub-shape; `transformed_copy` rebuilds the tree, so walk both trees
            // in parallel by type order is not 1:1. Record by exploring both.
            let mut pos_fence: HashSet<ShapeMapKey> = HashSet::new();
            let mut pos_list: Vec<TopoShape> = Vec::new();
            for ty in [
                ShapeType::Vertex,
                ShapeType::Edge,
                ShapeType::Face,
                ShapeType::Solid,
            ] {
                for s in explore(&pos, ty) {
                    if pos_fence.insert(shape_key(&s)) {
                        pos_list.push(s);
                    }
                }
            }
            // Associate by parallel explorer order within each type (`cxx:327-339`
            // uses Modified from Transform). Best-effort: same typed order.
            for ty in [
                ShapeType::Vertex,
                ShapeType::Edge,
                ShapeType::Face,
                ShapeType::Solid,
            ] {
                let src: Vec<_> = sub_shapes
                    .iter()
                    .filter(|s| s.shape_type() == ty && is_supported_type(s))
                    .cloned()
                    .collect();
                let dst: Vec<_> = pos_list
                    .iter()
                    .filter(|s| s.shape_type() == ty)
                    .cloned()
                    .collect();
                for (a, b) in src.into_iter().zip(dst.into_iter()) {
                    let k = shape_key(&a);
                    translation_keys.entry(k.clone()).or_insert_with(|| a.clone());
                    translation_hist.entry(k).or_default().push(b);
                }
            }
        }

        let mut split_shape_hist = BopHistory::new();
        let mut split_tools_hist = BopHistory::new();
        self.split_shape_with_hist(&tools, Some(&mut split_shape_hist), Some(&mut split_tools_hist));
        if self.has_errors() {
            return;
        }
        self.split_history.merge(&split_shape_hist);

        for (k, translated) in &translation_hist {
            let Some(s0) = translation_keys.get(k) else {
                continue;
            };
            let mut p_s = s0.clone();
            if let Some(im) = split_shape_hist.modified(&p_s) {
                if im.len() == 1 {
                    p_s = im[0].clone();
                } else if im.len() > 1 {
                    continue;
                }
            }
            for t in translated {
                let splits = split_tools_hist
                    .modified(t)
                    .map(|s| s.to_vec())
                    .unwrap_or_default();
                for sp in &splits {
                    Self::add_twin(&mut self.twins, &mut self.twin_keys, &p_s, sp);
                    Self::add_twin(&mut self.twins, &mut self.twin_keys, sp, &p_s);
                }
            }
        }
    }

    /// `SplitShape` (`cxx:396-470`) — merge into `split_history` when requested.
    fn split_shape(
        &mut self,
        tools: &[TopoShape],
        merge_shape_hist: Option<()>,
        _merge_tools_hist: Option<()>,
    ) {
        let mut shape_hist = BopHistory::new();
        self.split_shape_with_hist(tools, Some(&mut shape_hist), None);
        if merge_shape_hist.is_some() && !self.has_errors() {
            self.split_history.merge(&shape_hist);
        }
    }

    fn split_shape_with_hist(
        &mut self,
        tools: &[TopoShape],
        split_shape_hist: Option<&mut BopHistory>,
        split_tools_hist: Option<&mut BopHistory>,
    ) {
        let Some(shape) = self.shape.clone() else {
            self.errors
                .push("BOPAlgo_AlertUnableToMakeIdentical".into());
            return;
        };
        // Intersector arguments: tools first, then shape (`cxx:406-409`).
        let mut filler_args = tools.to_vec();
        filler_args.push(shape.clone());
        let mut filler = PaveFiller::new();
        filler.set_arguments(&filler_args);
        filler.set_glue(GlueEnum::Shift);
        filler.set_non_destructive(true);
        if let Err(e) = filler.perform() {
            self.errors.push(e);
            self.errors
                .push("BOPAlgo_AlertUnableToMakeIdentical".into());
            return;
        }
        if filler.has_errors() {
            for m in filler.errors() {
                self.errors.push(m.clone());
            }
            self.errors
                .push("BOPAlgo_AlertUnableToMakeIdentical".into());
            return;
        }

        // Splitter: object = myShape; BuildResult from object only (`cxx:433-460`).
        let mut builder = BopBuilder::new();
        builder.set_arguments(&[shape.clone()]);
        builder.set_glue(GlueEnum::Shift);
        builder.set_non_destructive(true);
        builder.set_filler(filler);
        match builder.perform_with_filler() {
            Ok(s) => {
                self.shape = Some(s);
                if let Some(h) = split_shape_hist {
                    h.merge_algorithm(&[shape], builder.history());
                }
                if let Some(h) = split_tools_hist {
                    h.merge_algorithm(tools, builder.history());
                }
            }
            Err(e) => {
                self.errors.push(e);
                self.errors
                    .push("BOPAlgo_AlertUnableToMakeIdentical".into());
            }
        }
    }

    /// `XRepeat` / `YRepeat` / `ZRepeat`.
    pub fn x_repeat(&mut self, times: i32) -> &TopoShape {
        self.repeat_shape(0, times)
    }
    pub fn y_repeat(&mut self, times: i32) -> &TopoShape {
        self.repeat_shape(1, times)
    }
    pub fn z_repeat(&mut self, times: i32) -> &TopoShape {
        self.repeat_shape(2, times)
    }

    /// `RepeatShape` (`cxx:476-581`).
    pub fn repeat_shape(&mut self, direction_id: i32, times: i32) -> &TopoShape {
        if self.repeated_shape.is_none() {
            self.repeated_shape = self.shape.clone().or_else(|| {
                Some(TopoBuilder::new().make_compound_of(&[]).0)
            });
        }
        if !self.is_periodic(direction_id) || times == 0 {
            return self.repeated_shape.as_ref().expect("repeated_shape");
        }
        let id = Self::to_direction_id(direction_id);
        if self.repeat_period[id] < CONFUSION {
            self.repeat_period[id] = self.period(id as i32);
        }
        let period = self.repeat_period[id];
        let i_dir = if times > 0 { 1.0 } else { -1.0 };
        let base = self.repeated_shape.clone().expect("repeated_shape");

        let mut translation_history = BopHistory::new();
        let mut sub_shapes: Vec<TopoShape> = Vec::new();
        let mut fence: HashSet<ShapeMapKey> = HashSet::new();
        for ty in [
            ShapeType::Vertex,
            ShapeType::Edge,
            ShapeType::Face,
            ShapeType::Solid,
        ] {
            for s in explore(&base, ty) {
                if fence.insert(shape_key(&s)) {
                    sub_shapes.push(s);
                }
            }
        }
        let mut shapes = vec![base.clone()];
        for s in &sub_shapes {
            if is_supported_type(s) {
                let _ = translation_history.add_generated(s, s.clone());
            }
        }

        let n = times.unsigned_abs() as i32;
        for i in 1..=n {
            let mut trsf = GpTrsf::identity();
            trsf.set_translation_vec(&period_vec(id, period * i as f64, i_dir));
            let Ok(copy) = transformed_copy(&base, &trsf) else {
                self.warnings
                    .push("BOPAlgo_AlertUnableToRepeat".into());
                return self.repeated_shape.as_ref().expect("repeated_shape");
            };
            shapes.push(copy.clone());
            // Generated associations by typed parallel walk (`cxx:535-542`).
            for ty in [
                ShapeType::Vertex,
                ShapeType::Edge,
                ShapeType::Face,
                ShapeType::Solid,
            ] {
                let src: Vec<_> = sub_shapes
                    .iter()
                    .filter(|s| s.shape_type() == ty && is_supported_type(s))
                    .cloned()
                    .collect();
                let dst: Vec<_> = explore(&copy, ty);
                for (a, b) in src.into_iter().zip(dst.into_iter()) {
                    let _ = translation_history.add_generated(&a, b);
                }
            }
        }

        self.history.merge(&translation_history);

        let mut gluer = BopBuilder::new();
        gluer.set_arguments(&shapes);
        gluer.set_glue(GlueEnum::Full);
        match gluer.perform() {
            Ok(s) => {
                self.repeated_shape = Some(s);
                let mut gluing_history = BopHistory::new();
                gluing_history.merge_algorithm(&shapes, gluer.history());
                self.history.merge(&gluing_history);
                self.repeat_period[id] += (times.unsigned_abs() as f64) * self.repeat_period[id];
                self.update_twins(&translation_history, &gluing_history);
            }
            Err(_) => {
                self.warnings
                    .push("BOPAlgo_AlertUnableToRepeat".into());
            }
        }
        self.repeated_shape.as_ref().expect("repeated_shape")
    }

    /// `UpdateTwins` (`cxx:587-687`).
    fn update_twins(&mut self, translation_history: &BopHistory, gluing_history: &BopHistory) {
        if self.twins.is_empty() {
            return;
        }
        if self.repeated_twins.is_empty() {
            self.repeated_twins = self.twins.clone();
            self.repeated_twin_keys = self.twin_keys.clone();
        }

        let mut new_twins: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
        let mut new_keys: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        let mut twins_done: HashSet<ShapeMapKey> = HashSet::new();

        let entries: Vec<(ShapeMapKey, Vec<TopoShape>)> = self
            .repeated_twins
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();

        for (k, list) in entries {
            let Some(s) = self.repeated_twin_keys.get(&k).cloned() else {
                continue;
            };
            twins_done.insert(k.clone());
            if list.iter().any(|t| twins_done.contains(&shape_key(t))) {
                continue;
            }

            let mut new_group: Vec<TopoShape> = Vec::new();
            let mut group_fence: HashSet<ShapeMapKey> = HashSet::new();
            let mut sources = vec![s.clone()];
            sources.extend(list.iter().cloned());

            for twin in &sources {
                let generated = translation_history
                    .generated(twin)
                    .map(|g| g.to_vec())
                    .unwrap_or_default();
                for g in generated {
                    let modified = gluing_history
                        .modified(&g)
                        .map(|m| m.to_vec())
                        .unwrap_or_default();
                    if modified.is_empty() {
                        if group_fence.insert(shape_key(&g)) {
                            new_group.push(g);
                        }
                    } else {
                        for m in modified {
                            if group_fence.insert(shape_key(&m)) {
                                new_group.push(m);
                            }
                        }
                    }
                }
            }

            let n = new_group.len();
            for i in 0..n {
                let ki = shape_key(&new_group[i]);
                new_keys
                    .entry(ki.clone())
                    .or_insert_with(|| new_group[i].clone());
                let slot = new_twins.entry(ki).or_default();
                for (j, other) in new_group.iter().enumerate() {
                    if i != j {
                        slot.push(other.clone());
                    }
                }
            }
            for t in &list {
                twins_done.insert(shape_key(t));
            }
        }

        self.repeated_twins = new_twins;
        self.repeated_twin_keys = new_keys;
    }
}
