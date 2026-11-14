//! `BOPAlgo_CellsBuilder` — take / avoid split parts of a General Fuse.
//!
//! Source: `BOPAlgo_CellsBuilder.cxx`. After GF, every split part is indexed
//! to the original arguments that contain it. [`CellsBuilder::add_to_result`]
//! keeps parts that belong to every shape in `take` and to none in `avoid`.
//! Also ports `IndexParts` multi-dim sub-shape wiring, `RemoveInternalBoundaries`,
//! and `MakeContainers`.

use std::collections::{HashMap, HashSet};

use crate::abs::{Orientation, ShapeType};
use crate::algo_tools::AlgoTools;
use crate::algo_tools_range::dimension;
use crate::bop_bop::type_to_explore;
use crate::bop_builder2::BopBuilder;
use crate::bop_occt_util::{explore, iter_children, same_shape, shape_key, treat_compound};
use crate::builder::TopoBuilder;
use crate::builder_solid::BuilderSolid;
use crate::shape::TopoShape;
use crate::shhealing::UnifySameDomain;
use crate::topo_tools::{map_shapes_and_ancestors, shape_map_key, ShapeMapKey};

/// `BOPAlgo_CellsBuilder`.
#[derive(Debug, Clone)]
pub struct CellsBuilder {
    inner: BopBuilder,
    /// `myIndex`: split part TShape key → original arguments that contain it.
    index: HashMap<ShapeMapKey, Vec<TopoShape>>,
    /// `myAllParts` compound.
    all_parts: TopoShape,
    /// `myShapeMaterial`: part key → material id.
    shape_material: HashMap<ShapeMapKey, i32>,
    /// `myMaterials`: material id → parts.
    materials: HashMap<i32, Vec<TopoShape>>,
    /// `myMapModified`: local unification map (part → unified).
    map_modified: HashMap<ShapeMapKey, TopoShape>,
    warnings: Vec<String>,
}

impl CellsBuilder {
    /// Empty builder.
    pub fn new() -> Self {
        Self {
            inner: BopBuilder::new(),
            index: HashMap::new(),
            all_parts: TopoBuilder::new().make_compound_of(&[]).0,
            shape_material: HashMap::new(),
            materials: HashMap::new(),
            map_modified: HashMap::new(),
            warnings: Vec::new(),
        }
    }

    /// `Clear` (`cxx:68-75`).
    pub fn clear(&mut self) {
        self.inner.clear();
        self.index.clear();
        self.materials.clear();
        self.shape_material.clear();
        self.map_modified.clear();
        self.all_parts = TopoBuilder::new().make_compound_of(&[]).0;
        self.warnings.clear();
    }

    /// `SetArguments`.
    pub fn set_arguments(&mut self, shapes: &[TopoShape]) {
        self.inner.set_arguments(shapes);
    }

    /// `SetFuzzyValue`.
    pub fn set_fuzzy_value(&mut self, fuzzy: f64) {
        self.inner.set_fuzzy_value(fuzzy);
    }

    /// GF split + [`index_parts`] + empty result (`PerformInternal1`).
    pub fn perform(&mut self) -> Result<(), String> {
        self.inner.perform()?;
        self.index_parts();
        self.remove_all_from_result();
        Ok(())
    }

    /// `GetAllParts`.
    pub fn all_parts(&self) -> &TopoShape {
        &self.all_parts
    }

    /// Current result compound (`Shape()`).
    pub fn shape(&self) -> &TopoShape {
        self.inner.result()
    }

    /// `RemoveAllFromResult` (`cxx:449-461`).
    pub fn remove_all_from_result(&mut self) {
        self.inner
            .set_result_shape(TopoBuilder::new().make_compound_of(&[]).0);
        self.materials.clear();
        self.shape_material.clear();
        self.map_modified.clear();
    }

    /// `AddAllToResult` (`cxx:318-348`).
    pub fn add_all_to_result(&mut self, material: i32) {
        self.add_all_to_result_update(material, false);
    }

    /// `AddAllToResult` with `theUpdate`.
    pub fn add_all_to_result_update(&mut self, material: i32, update: bool) {
        self.shape_material.clear();
        self.materials.clear();
        self.map_modified.clear();
        self.inner.set_result_shape(self.all_parts.clone());
        if material != 0 {
            let mut list = Vec::new();
            for p in iter_children(&self.all_parts) {
                self.shape_material.insert(shape_key(&p), material);
                list.push(p);
            }
            self.materials.insert(material, list);
        }
        if update {
            self.remove_internal_boundaries();
        }
    }

    /// `AddToResult` (`cxx:242-314`).
    pub fn add_to_result(&mut self, take: &[TopoShape], avoid: &[TopoShape], material: i32) {
        self.add_to_result_update(take, avoid, material, false);
    }

    /// `AddToResult` with `theUpdate`.
    pub fn add_to_result_update(
        &mut self,
        take: &[TopoShape],
        avoid: &[TopoShape],
        material: i32,
        update: bool,
    ) {
        let parts = self.find_parts(take, avoid);
        if parts.is_empty() {
            return;
        }
        let bb = TopoBuilder::new();
        let mut kept: Vec<TopoShape> = iter_children(self.inner.result());
        let mut fence: HashSet<ShapeMapKey> = kept.iter().map(shape_key).collect();
        let mut changed = false;
        let mut added_for_material: Vec<TopoShape> = Vec::new();
        for p in &parts {
            let k = shape_key(p);
            if fence.insert(k.clone()) && !self.shape_material.contains_key(&k) {
                kept.push(p.clone());
                changed = true;
            }
            if material != 0 && !self.shape_material.contains_key(&k) {
                self.shape_material.insert(k, material);
                added_for_material.push(p.clone());
            }
        }
        if material != 0 && !added_for_material.is_empty() {
            self.materials
                .entry(material)
                .or_default()
                .extend(added_for_material);
        }
        self.inner.set_result_shape(bb.make_compound_of(&kept).0);
        if update {
            self.remove_internal_boundaries();
        } else if changed {
            // PrepareHistory is internal to BopBuilder; GF history already set.
        }
    }

    /// `RemoveFromResult` (`cxx:352-445`).
    pub fn remove_from_result(&mut self, take: &[TopoShape], avoid: &[TopoShape]) {
        let drop_parts = self.find_parts(take, avoid);
        if drop_parts.is_empty() {
            return;
        }
        let drop: HashSet<ShapeMapKey> = drop_parts.iter().map(shape_key).collect();
        for p in &drop_parts {
            if let Some(mat) = self.shape_material.remove(&shape_key(p)) {
                if let Some(list) = self.materials.get_mut(&mat) {
                    list.retain(|s| !same_shape(s, p));
                }
            }
        }
        let bb = TopoBuilder::new();
        let mut result_parts: Vec<TopoShape> = Vec::new();
        let mut changed = false;
        for s in iter_children(self.inner.result()) {
            let ty = s.shape_type();
            if !matches!(
                ty,
                ShapeType::Wire | ShapeType::Shell | ShapeType::CompSolid
            ) {
                if drop.contains(&shape_key(&s)) {
                    changed = true;
                    continue;
                }
                result_parts.push(s);
            } else {
                let mut sc: Vec<TopoShape> = Vec::new();
                for ss in iter_children(&s) {
                    if drop.contains(&shape_key(&ss)) {
                        changed = true;
                        continue;
                    }
                    sc.push(ss);
                }
                if !sc.is_empty() {
                    let compound = bb.make_compound_of(&sc).0;
                    make_typed_containers(&compound, &mut result_parts);
                }
            }
        }
        if changed {
            self.inner
                .set_result_shape(bb.make_compound_of(&result_parts).0);
        }
    }

    /// `FindParts` (`cxx:645-760`).
    pub fn find_parts(&self, take: &[TopoShape], avoid: &[TopoShape]) -> Vec<TopoShape> {
        if take.is_empty() {
            return Vec::new();
        }
        let avoid_k: HashSet<ShapeMapKey> = avoid.iter().map(shape_key).collect();
        let take_k: HashSet<ShapeMapKey> = take.iter().map(shape_key).collect();
        let n_take = take_k.len();
        let mut dim_min = 10;
        let mut s_min: Option<&TopoShape> = None;
        for s in take {
            let d = dimension(s);
            if d >= 0 && d < dim_min {
                dim_min = d;
                s_min = Some(s);
            }
        }
        let Some(s_min) = s_min else {
            return Vec::new();
        };
        let Some(ty) = type_to_explore(dim_min) else {
            return Vec::new();
        };
        let mut parts: Vec<TopoShape> = Vec::new();
        let mut fence: HashSet<ShapeMapKey> = HashSet::new();
        for st in explore(s_min, ty) {
            let imgs = match self.inner.history().image(&st) {
                Some(list) if !list.is_empty() => list.to_vec(),
                _ => vec![st],
            };
            for part in imgs {
                let Some(origins) = self.index.get(&shape_key(&part)) else {
                    continue;
                };
                if origins.len() < n_take {
                    continue;
                }
                if origins.iter().any(|o| avoid_k.contains(&shape_key(o))) {
                    continue;
                }
                let found = origins
                    .iter()
                    .filter(|o| take_k.contains(&shape_key(o)))
                    .count();
                if found == n_take && fence.insert(shape_key(&part)) {
                    parts.push(part);
                }
            }
        }
        parts
    }

    /// `IndexParts` (`cxx:113-238`).
    fn index_parts(&mut self) {
        self.index.clear();
        let mut fence: HashSet<ShapeMapKey> = HashSet::new();
        let mut all: Vec<TopoShape> = Vec::new();
        let mut dims: HashSet<i32> = HashSet::new();
        let args = self.inner.arguments().to_vec();
        for a in &args {
            let mut flat = Vec::new();
            treat_compound(a, &mut flat, &mut HashSet::new());
            for ss in flat {
                let d = dimension(&ss);
                dims.insert(d);
                let Some(ty) = type_to_explore(d) else {
                    continue;
                };
                for st in explore(&ss, ty) {
                    let imgs = match self.inner.history().image(&st) {
                        Some(list) if !list.is_empty() => list.to_vec(),
                        _ => vec![st.clone()],
                    };
                    for part in imgs {
                        let k = shape_key(&part);
                        // `myIndex(...)->Append(aS)` — no uniqueness check
                        // (`BOPAlgo_CellsBuilder.cxx:143-171`).
                        self.index.entry(k.clone()).or_default().push(a.clone());
                        if fence.insert(k) {
                            all.push(part);
                        }
                    }
                }
            }
        }
        self.all_parts = TopoBuilder::new().make_compound_of(&all).0;

        if dims.len() <= 1 {
            return;
        }

        // Multi-dimensional: add sub-shapes of splits into `myIndex` (`cxx:186-237`).
        let keys: Vec<(ShapeMapKey, Vec<TopoShape>)> = self
            .index
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        // Resolve part shapes from all_parts / keys.
        let part_by_key: HashMap<ShapeMapKey, TopoShape> = all
            .iter()
            .map(|p| (shape_key(p), p.clone()))
            .collect();

        for (k, origins) in keys {
            let Some(sp) = part_by_key.get(&k) else {
                continue;
            };
            let i_type = dimension(sp);
            for &k_dim in &dims {
                if k_dim >= i_type {
                    continue;
                }
                let Some(sub_ty) = type_to_explore(k_dim) else {
                    continue;
                };
                for ss in explore(sp, sub_ty) {
                    let sk = shape_key(&ss);
                    let slot = self.index.entry(sk).or_default();
                    for o in &origins {
                        if !slot.iter().any(|x| same_shape(x, o)) {
                            slot.push(o.clone());
                        }
                    }
                }
            }
        }
    }

    /// `MakeContainers` (`cxx:764-806`).
    pub fn make_containers(&mut self) {
        let bb = TopoBuilder::new();
        let mut result: Vec<TopoShape> = Vec::new();
        let mut by_dim: [Vec<TopoShape>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for s in iter_children(self.inner.result()) {
            let d = dimension(&s);
            if d <= 0 {
                result.push(s);
                continue;
            }
            if (1..=3).contains(&d) {
                by_dim[(d - 1) as usize].push(s);
            }
        }
        for list in &by_dim {
            if list.is_empty() {
                continue;
            }
            let compound = bb.make_compound_of(list).0;
            make_typed_containers(&compound, &mut result);
        }
        self.inner
            .set_result_shape(bb.make_compound_of(&result).0);
    }

    /// `RemoveInternalBoundaries` (`cxx:465-641`).
    pub fn remove_internal_boundaries(&mut self) {
        if self.materials.is_empty() {
            return;
        }
        let bb = TopoBuilder::new();
        let mut result: Vec<TopoShape> = Vec::new();
        let mut changed = false;
        let mut ls_unify: [Vec<TopoShape>; 2] = [Vec::new(), Vec::new()];
        let mut keep_map: [HashSet<ShapeMapKey>; 2] = [HashSet::new(), HashSet::new()];

        let materials: Vec<(i32, Vec<TopoShape>)> = self
            .materials
            .iter()
            .map(|(k, v)| (*k, v.clone()))
            .collect();

        for (i_material, mut ls) in materials {
            if ls.is_empty() {
                continue;
            }
            if ls.len() == 1 {
                let ty = ls[0].shape_type();
                if !matches!(
                    ty,
                    ShapeType::Wire | ShapeType::Shell | ShapeType::CompSolid
                ) {
                    result.push(ls[0].clone());
                    continue;
                }
            }
            let ty0 = ls[0].shape_type();
            let multi = ls.iter().any(|s| s.shape_type() != ty0);
            if multi {
                self.warnings
                    .push("BOPAlgo_AlertRemovalOfIBForMDimShapes".into());
            } else if matches!(ty0, ShapeType::Edge | ShapeType::Face) {
                let i_type = if ty0 == ShapeType::Edge { 0 } else { 1 };
                collect_material_boundaries(&ls, &mut keep_map[i_type]);
                ls_unify[i_type].append(&mut ls);
                continue;
            } else {
                // Solid: remove internals now.
                let mut ls_new = Vec::new();
                if self.remove_internals(&ls, &mut ls_new, &HashSet::new()) {
                    changed = true;
                    for s in &ls_new {
                        self.shape_material.insert(shape_key(s), i_material);
                    }
                    ls = ls_new;
                    self.materials.insert(i_material, ls.clone());
                }
            }
            result.extend(ls);
        }

        for i_type in 0..2 {
            if ls_unify[i_type].is_empty() {
                continue;
            }
            let mut ls_n = Vec::new();
            if self.remove_internals(&ls_unify[i_type], &mut ls_n, &keep_map[i_type]) {
                changed = true;
            }
            result.extend(ls_n);
        }

        if changed {
            for s in iter_children(self.inner.result()) {
                if self.shape_material.contains_key(&shape_key(&s)) {
                    continue;
                }
                let ty = s.shape_type();
                if !matches!(
                    ty,
                    ShapeType::Wire | ShapeType::Shell | ShapeType::CompSolid
                ) {
                    result.push(s);
                } else {
                    let mut sc: Vec<TopoShape> = Vec::new();
                    let mut sc_changed = false;
                    for ss in iter_children(&s) {
                        if self.shape_material.contains_key(&shape_key(&ss)) {
                            sc_changed = true;
                        } else {
                            sc.push(ss);
                        }
                    }
                    if sc.is_empty() {
                        continue;
                    }
                    if sc_changed {
                        let compound = bb.make_compound_of(&sc).0;
                        make_typed_containers(&compound, &mut result);
                    } else {
                        result.push(s);
                    }
                }
            }
            self.inner.set_result_shape(bb.make_compound_of(&result).0);
        }
    }

    /// `RemoveInternals` (`cxx:810-1036`).
    fn remove_internals(
        &mut self,
        ls: &[TopoShape],
        ls_new: &mut Vec<TopoShape>,
        keep_bnd: &HashSet<ShapeMapKey>,
    ) -> bool {
        let mut removed = false;
        if ls.len() < 2 {
            ls_new.extend(ls.iter().cloned());
            return removed;
        }
        let ty = ls[0].shape_type();
        let bb = TopoBuilder::new();
        if matches!(ty, ShapeType::Edge | ShapeType::Face) {
            let container_ty = if ty == ShapeType::Face {
                ShapeType::Shell
            } else {
                ShapeType::Wire
            };
            let mut container = TopoShape::new(container_ty);
            for s in ls {
                bb.add(&mut container, s);
            }
            let unify_faces = ty == ShapeType::Face;
            let unify_edges = ty == ShapeType::Edge;
            let mut unify =
                UnifySameDomain::with_flags(container.clone(), unify_edges, unify_faces, false);
            for k in keep_bnd {
                // KeepShapes: Edge/Vertex only in the port's keep_shape.
                if let Some(s) = ls
                    .iter()
                    .flat_map(|p| explore(p, ShapeType::Edge).into_iter().chain(explore(p, ShapeType::Vertex)))
                    .find(|s| shape_key(s) == *k)
                {
                    unify.keep_shape(&s);
                }
            }
            if unify.build().is_err() {
                ls_new.extend(ls.iter().cloned());
                return false;
            }
            let s_new = unify.shape().clone();
            let found: Vec<_> = explore(&s_new, ty);
            if found.is_empty() {
                if unify_faces {
                    self.warnings
                        .push("BOPAlgo_AlertRemovalOfIBForFacesFailed".into());
                } else {
                    self.warnings
                        .push("BOPAlgo_AlertRemovalOfIBForEdgesFailed".into());
                }
                ls_new.extend(ls.iter().cloned());
                return false;
            }
            ls_new.extend(found);
            for s in explore(&container, ShapeType::Vertex)
                .into_iter()
                .chain(explore(&container, ShapeType::Edge))
                .chain(explore(&container, ShapeType::Face))
            {
                let mat = self.shape_material.get(&shape_key(&s)).copied();
                if let Some(mods) = unify.history().modified(&s) {
                    for m in mods {
                        self.map_modified.insert(shape_key(&s), m.clone());
                        removed = true;
                        if let Some(mat) = mat {
                            self.shape_material
                                .entry(shape_key(m))
                                .or_insert(mat);
                        }
                    }
                }
            }
        } else if ty == ShapeType::Solid {
            let solids_c = bb.make_compound_of(ls).0;
            let blocks =
                AlgoTools::make_connexity_blocks_in(&solids_c, ShapeType::Face, ShapeType::Solid);
            for cb in blocks {
                let mut dmfs: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
                let mut face_keys: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
                let mut internals: Vec<TopoShape> = Vec::new();
                for sol in iter_children(&cb) {
                    for si in iter_children(&sol) {
                        if si.orientation() == Orientation::Internal {
                            internals.push(si);
                        } else {
                            for f in iter_children(&si) {
                                let fk = shape_key(&f);
                                face_keys.entry(fk.clone()).or_insert_with(|| f.clone());
                                dmfs.entry(fk).or_default().push(sol.clone());
                            }
                        }
                    }
                }
                let unique: Vec<TopoShape> = dmfs
                    .iter()
                    .filter(|(_, sols)| sols.len() == 1)
                    .filter_map(|(k, _)| face_keys.get(k).cloned())
                    .collect();
                if dmfs.len() == unique.len() {
                    for sol in iter_children(&cb) {
                        ls_new.push(sol);
                    }
                    continue;
                }
                let mut bs = BuilderSolid::new();
                bs.set_shapes(unique.clone());
                bs.set_avoid_internal_shapes(true);
                if bs.perform().is_err() || bs.areas().len() != 1 {
                    self.warnings
                        .push("BOPAlgo_AlertRemovalOfIBForSolidsFailed".into());
                    for sol in iter_children(&cb) {
                        ls_new.push(sol);
                    }
                    continue;
                }
                let mut s_new = bs.areas()[0].clone();
                s_new.set_free(true);
                for int_s in &internals {
                    bb.add(&mut s_new, int_s);
                }
                s_new.set_free(false);
                ls_new.push(s_new.clone());
                removed = true;
                for sol in iter_children(&cb) {
                    self.map_modified.insert(shape_key(&sol), s_new.clone());
                }
            }
        }
        removed
    }

    /// Collected warnings from boundary-removal alerts.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

impl Default for CellsBuilder {
    fn default() -> Self {
        Self::new()
    }
}

/// `MakeTypedContainers` (`cxx:1089-1147`).
fn make_typed_containers(sc: &TopoShape, result: &mut Vec<TopoShape>) {
    let part_type = match type_to_explore(dimension(sc)) {
        Some(t) => t,
        None => return,
    };
    let (container_type, connexity_type) = match part_type {
        ShapeType::Edge => (ShapeType::Wire, ShapeType::Vertex),
        ShapeType::Face => (ShapeType::Shell, ShapeType::Edge),
        ShapeType::Solid => (ShapeType::CompSolid, ShapeType::Face),
        _ => return,
    };
    let blocks = AlgoTools::make_connexity_blocks_in(sc, connexity_type, part_type);
    if blocks.is_empty() {
        return;
    }
    let bb = TopoBuilder::new();
    for cb in blocks {
        let mut container = TopoShape::new(container_type);
        for part in explore(&cb, part_type) {
            bb.add(&mut container, &part);
        }
        if container_type == ShapeType::Shell {
            AlgoTools::orient_faces_on_shell(&mut container);
        }
        result.push(container);
    }
}

/// `CollectMaterialBoundaries` (`cxx:1153-1176`).
fn collect_material_boundaries(ls: &[TopoShape], keep: &mut HashSet<ShapeMapKey>) {
    if ls.is_empty() {
        return;
    }
    let ty = ls[0].shape_type();
    let sub_ty = if ty == ShapeType::Face {
        ShapeType::Edge
    } else {
        ShapeType::Vertex
    };
    let mut map: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
    let mut key_shape: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
    for s in ls {
        let anc = map_shapes_and_ancestors(s, sub_ty, ty);
        for (k, ancs) in anc {
            key_shape.entry(k.clone()).or_insert_with(|| {
                explore(s, sub_ty)
                    .into_iter()
                    .find(|x| shape_map_key(x) == k)
                    .unwrap_or_else(|| ancs[0].clone())
            });
            map.entry(k).or_default().extend(ancs);
        }
    }
    for (k, ancs) in map {
        if ancs.len() == 1 {
            keep.insert(k);
        }
    }
}
