//! `ShapeFix_FixSmallSolid` (`ShapeFix_FixSmallSolid.cxx`, ~537 lines).

use std::collections::{HashMap, HashSet};

use occt_core::precision::INFINITE;

use crate::abs::ShapeType;
use crate::brep_gprop_full::{surface_properties, volume_properties};
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Shell, TopoShape};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::{explorer_shapes, faces_of, is_same, shape_map_key, ShapeMapKey};

/// `ShapeFix_FixSmallSolid` (`ShapeFix_FixSmallSolid.hxx`).
pub struct ShapeFixFixSmallSolid {
    fix_mode: i32,
    volume_threshold: f64,
    width_factor_threshold: f64,
}

impl Default for ShapeFixFixSmallSolid {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixFixSmallSolid {
    /// `ShapeFix_FixSmallSolid()` (`cxx:35-40`).
    pub fn new() -> Self {
        Self {
            fix_mode: 0,
            volume_threshold: INFINITE,
            width_factor_threshold: INFINITE,
        }
    }

    /// `SetFixMode` (`cxx:46-49`).
    pub fn set_fix_mode(&mut self, mode: i32) {
        self.fix_mode = if !(0..=2).contains(&mode) { 0 } else { mode };
    }

    /// `SetVolumeThreshold` (`cxx:55-58`).
    pub fn set_volume_threshold(&mut self, threshold: f64) {
        self.volume_threshold = if threshold >= 0.0 {
            threshold
        } else {
            INFINITE
        };
    }

    /// `SetWidthFactorThreshold` (`cxx:64-67`).
    pub fn set_width_factor_threshold(&mut self, threshold: f64) {
        self.width_factor_threshold = if threshold >= 0.0 {
            threshold
        } else {
            INFINITE
        };
    }

    /// `Remove` (`cxx:94-117`).
    pub fn remove(&self, shape: &TopoShape, context: &mut SharedReShape) -> TopoShape {
        if !self.is_thresholds_set() || !is_valid_input(shape) {
            return shape.clone();
        }
        for solid in explorer_shapes(shape, ShapeType::Solid) {
            if self.is_small(&solid) {
                context.remove(&solid);
                // UNPORTED: SendWarning(Message_Msg("ShapeFix.FixSmallSolid.MSG0")).
            }
        }
        context.apply(shape)
    }

    /// `Merge` (`cxx:437-553`).
    pub fn merge(&self, shape: &TopoShape, context: &mut SharedReShape) -> TopoShape {
        if !self.is_thresholds_set() || !is_valid_input(shape) {
            return shape.clone();
        }
        let mut a_small_solids: Vec<TopoShape> = Vec::new();
        let mut a_map_faces_to_shells: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        for solid in explorer_shapes(shape, ShapeType::Solid) {
            if self.is_small(&solid) {
                a_small_solids.push(solid);
            } else {
                map_faces_to_shells(&solid, &mut a_map_faces_to_shells);
            }
        }
        let mut a_new_map: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        let mut use_new = false;
        while !a_small_solids.is_empty() {
            let map_ptr: &HashMap<ShapeMapKey, TopoShape> = if use_new {
                &a_new_map
            } else {
                &a_map_faces_to_shells
            };
            let mut a_shells_to_merge: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
            let mut a_shells_to_add: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
            let mut remain = Vec::new();
            for a_small in a_small_solids.drain(..) {
                if let Some((non_small, adjacent, not_adj)) =
                    find_most_shared_shell(&a_small, map_ptr)
                {
                    let key = shape_map_key(&non_small);
                    a_shells_to_merge.entry(key.clone()).or_default().push(adjacent);
                    a_shells_to_add.entry(key).or_default().extend(not_adj);
                    context.remove(&a_small);
                    // UNPORTED: SendWarning MSG1.
                } else {
                    remain.push(a_small);
                }
            }
            a_small_solids = remain;
            if a_shells_to_merge.is_empty() {
                break;
            }
            let mut next_new: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
            for (base_key, mut to_merge) in a_shells_to_merge {
                let Some(base_shell) = map_ptr.get(&base_key).cloned() else {
                    // Key was from non_small shell itself in FindMostSharedShell.
                    // Rebuild from to_merge context: the key is the outer shell.
                    continue;
                };
                let mut to_add = a_shells_to_add.remove(&base_key).unwrap_or_default();
                let mut a_new_shell =
                    merge_shells(&base_shell, &mut to_merge, map_ptr, &mut next_new);
                if !to_add.is_empty() {
                    a_new_shell = add_shells(&a_new_shell, &mut to_add).0;
                }
                context.replace(&base_shell, &a_new_shell);
            }
            if use_new {
                a_new_map.clear();
                a_map_faces_to_shells = next_new;
                use_new = false;
            } else {
                a_map_faces_to_shells.clear();
                a_new_map = next_new;
                use_new = true;
            }
        }
        context.apply(shape)
    }

    /// `IsThresholdsSet` (`cxx:559-563`).
    pub fn is_thresholds_set(&self) -> bool {
        (self.is_used_volume_threshold() && self.volume_threshold < INFINITE)
            || (self.is_used_width_factor_threshold() && self.width_factor_threshold < INFINITE)
    }

    /// `IsSmall` (`cxx:569-593`).
    pub fn is_small(&self, solid: &TopoShape) -> bool {
        let a_volume = shape_volume(solid);
        if self.is_used_volume_threshold() && a_volume > self.volume_threshold {
            return false;
        }
        if self.is_used_width_factor_threshold() && self.width_factor_threshold < INFINITE {
            let an_area = shape_area(solid);
            if a_volume > self.width_factor_threshold * an_area * 0.5 {
                return false;
            }
        }
        true
    }

    /// `IsUsedWidthFactorThreshold` (`cxx:599-602`).
    pub fn is_used_width_factor_threshold(&self) -> bool {
        self.fix_mode == 0 || self.fix_mode == 1
    }

    /// `IsUsedVolumeThreshold` (`cxx:608-611`).
    pub fn is_used_volume_threshold(&self) -> bool {
        self.fix_mode == 0 || self.fix_mode == 2
    }
}

fn is_valid_input(shape: &TopoShape) -> bool {
    matches!(
        shape.shape_type(),
        ShapeType::Compound | ShapeType::CompSolid | ShapeType::Solid
    )
}

fn shape_area(shape: &TopoShape) -> f64 {
    surface_properties(shape).map(|(_, a)| a).unwrap_or(0.0)
}

fn shape_volume(shape: &TopoShape) -> f64 {
    volume_properties(shape).map(|p| p.dim).unwrap_or(0.0)
}

fn map_faces_to_shells(solid: &TopoShape, map: &mut HashMap<ShapeMapKey, TopoShape>) {
    for shell in explorer_shapes(solid, ShapeType::Shell) {
        for face in faces_of(&shell) {
            let key = shape_map_key(&face.0);
            if map.insert(key.clone(), shell.clone()).is_some() {
                map.remove(&key);
            }
        }
    }
}

fn find_most_shared_shell(
    solid: &TopoShape,
    map_faces_to_outer: &HashMap<ShapeMapKey, TopoShape>,
) -> Option<(TopoShape, TopoShape, Vec<TopoShape>)> {
    let mut shared_areas: HashMap<ShapeMapKey, f64> = HashMap::new();
    let mut max_shared = 0.0;
    let mut most_outer: Option<TopoShape> = None;
    let mut most_solid_shell: Option<TopoShape> = None;
    let mut other_shells: Vec<TopoShape> = Vec::new();
    for solid_shell in explorer_shapes(solid, ShapeType::Shell) {
        other_shells.push(solid_shell.clone());
        for face in faces_of(&solid_shell) {
            let Some(outer) = map_faces_to_outer.get(&shape_map_key(&face.0)) else {
                continue;
            };
            let an_area = shape_area(&face.0);
            let entry = shared_areas.entry(shape_map_key(outer)).or_insert(0.0);
            *entry += an_area;
            let an_area = *entry;
            if max_shared < an_area {
                max_shared = an_area;
                most_outer = Some(outer.clone());
                most_solid_shell = Some(solid_shell.clone());
            }
        }
    }
    let most_outer = most_outer?;
    let most_solid_shell = most_solid_shell?;
    other_shells.retain(|s| !is_same(s, &most_solid_shell));
    Some((most_outer, most_solid_shell, other_shells))
}

fn merge_shells(
    base: &TopoShape,
    shells_to_merge: &mut Vec<TopoShape>,
    map_faces_to_outer: &HashMap<ShapeMapKey, TopoShape>,
    map_new_free: &mut HashMap<ShapeMapKey, TopoShape>,
) -> TopoShape {
    let builder = TopoBuilder::new();
    let mut a_new = base.empty_copied();
    let mut remove_faces: HashSet<ShapeMapKey> = HashSet::new();
    let mut new_free: HashSet<ShapeMapKey> = HashSet::new();
    let mut new_free_shapes: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
    for shell in shells_to_merge.drain(..) {
        for child in explorer_shapes(&shell, ShapeType::Shape) {
            if child.shape_type() != ShapeType::Face {
                if child.shape_type() != ShapeType::Shell {
                    // non-face element: add when iterating shell children below
                }
                continue;
            }
        }
        // Iterate direct children of the shell.
        for face in faces_of(&shell) {
            if let Some(outer) = map_faces_to_outer.get(&shape_map_key(&face.0)) {
                if is_same(outer, base) {
                    remove_faces.insert(shape_map_key(&face.0));
                } else if let Some(sh) = Shell::wrap(a_new.clone()) {
                    let mut sh = sh;
                    builder.add_face(&mut sh, &face);
                    a_new = sh.0;
                }
            } else {
                let key = shape_map_key(&face.0);
                if new_free.contains(&key) {
                    new_free.remove(&key);
                    new_free_shapes.remove(&key);
                } else {
                    new_free.insert(key.clone());
                    new_free_shapes.insert(key, face.0.clone());
                }
            }
        }
        // Non-face children of a shell.
        for child in crate::topo_tools::explorer_shapes(&shell, ShapeType::Wire) {
            let _ = child;
        }
    }
    if let Some(mut sh) = Shell::wrap(a_new.clone()) {
        for (_k, face_shape) in &new_free_shapes {
            if let Some(face) = crate::shape::Face::wrap(face_shape.clone()) {
                builder.add_face(&mut sh, &face);
                map_new_free.insert(shape_map_key(face_shape), sh.0.clone());
            }
        }
        for face in faces_of(base) {
            if !remove_faces.contains(&shape_map_key(&face.0)) {
                builder.add_face(&mut sh, &face);
            }
        }
        a_new = sh.0;
    }
    a_new
}

fn add_shells(base: &TopoShape, shells: &mut Vec<TopoShape>) -> Compound {
    let builder = TopoBuilder::new();
    let mut compound = Compound::new();
    if base.shape_type() != ShapeType::Shape {
        builder.add_compound(&mut compound, base);
    }
    for s in shells.drain(..) {
        builder.add_compound(&mut compound, &s);
    }
    compound
}
