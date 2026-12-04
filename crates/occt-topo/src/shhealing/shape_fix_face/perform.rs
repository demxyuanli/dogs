//! `ShapeFix_Face::Perform` (`ShapeFix_Face.cxx:345-736`).

use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use occt_core::precision::CONFUSION;

use super::prelude::*;
use super::ShapeFixFace;
use crate::shape_fix_compose_shell::ReShape;
use crate::shhealing::face_geom_helpers::empty_copied_face;
use crate::shhealing::{
    fix_loop_wire, least_edge_size, perform_wire_first_round, perform_wire_second_round,
    split_face_after_removed_segment, stored_manifold_edges,
};
use crate::topo_tools::is_same;
use super::wire_from_wire_data;

const DONE1: i32 = 0x0001;
const DONE2: i32 = 0x0002;
const DONE3: i32 = 0x0004;
const DONE4: i32 = 0x0008;
const DONE5: i32 = 0x0010;
const DONE6: i32 = 0x0020;
const DONE7: i32 = 0x0040;
const DONE8: i32 = 0x0080;

// Diagnostic only (DOGS_FIX_TIME): ShapeFix_Face stage totals on the read path.
static FIX_N: AtomicU64 = AtomicU64::new(0);
static FIX_INIT: AtomicU64 = AtomicU64::new(0);
static FIX_FIRST: AtomicU64 = AtomicU64::new(0);
static FIX_PERIODIC: AtomicU64 = AtomicU64::new(0);
static FIX_SEAM: AtomicU64 = AtomicU64::new(0);
static FIX_SECOND: AtomicU64 = AtomicU64::new(0);
static FIX_TAIL: AtomicU64 = AtomicU64::new(0);
static FIX_TOTAL: AtomicU64 = AtomicU64::new(0);

fn fix_time_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("DOGS_FIX_TIME").is_some())
}

fn shape_key(shape: &TopoShape) -> usize {
    Arc::as_ptr(&shape.tshape) as usize
}

fn edge_counts(wire: &Wire) -> (usize, usize) {
    // `ShapeFix_Wire::NbEdges` / `WireData()->NbNonManifoldEdges`.
    let manifold = stored_manifold_edges(wire).len();
    let non_manifold = edges_of_wire(wire)
        .iter()
        .filter(|edge| {
            let o = edge.0.orientation();
            o != Orientation::Forward && o != Orientation::Reversed
        })
        .count();
    (manifold, non_manifold)
}

/// `ShapeExtend_WireData::Wire()` after in-place mutation (`ShapeFix_Face.cxx:445`).
fn wire_after_fix(wire: &Wire) -> Wire {
    let data = stored_manifold_edges(wire);
    let non_manifold: Vec<Edge> = edges_of_wire(wire)
        .into_iter()
        .filter(|e| {
            let o = e.0.orientation();
            o != Orientation::Forward && o != Orientation::Reversed
        })
        .collect();
    wire_from_wire_data(&data, &non_manifold)
}

fn stored_faces(shape: &TopoShape) -> Vec<Face> {
    if shape.shape_type() == ShapeType::Face {
        vec![Face(shape.clone())]
    } else {
        crate::topo_tools::faces_of(shape)
    }
}

fn stored_children(face: &Face) -> Vec<TopoShape> {
    face.0
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone()
}

fn apply_face(face: &Face, context: &mut crate::shape_fix_compose_shell::SharedReShape) -> Face {
    let applied = context.apply(&face.0);
    if applied.is_face() {
        Face(applied)
    } else {
        face.clone()
    }
}

impl ShapeFixFace {
    /// Runs the complete OCCT 8.0.0 `ShapeFix_Face::Perform` control flow.
    ///
    /// The returned value is true when a `ShapeExtend_DONE*` status was set.
    /// The resulting face, shell, or compound is available in [`Self::result`].
    pub fn perform(&mut self) -> bool {
        self.status = 0;
        self.map_wires.clear();

        let Some(initial_face) = self.face.clone() else {
            self.result = None;
            return false;
        };
        // `cxx:356-363`: skip when Context already removed / replaced this face.
        {
            let applied = self.context.apply(&initial_face.0);
            if applied.is_null() || applied.shape_type() != ShapeType::Face {
                self.result = Some(applied);
                return false;
            }
        }
        let ft = fix_time_on();
        let t_all = std::time::Instant::now();
        let t_init = std::time::Instant::now();
        let a_init_face = initial_face.0.clone();
        self.dump_pcurves("before-apply");
        let mut face = apply_face(&initial_face, &mut self.context);
        self.face = Some(face.clone());
        self.dump_pcurves("entry");
        let d_init = t_init.elapsed().as_secs_f64();

        let saved_precision = self.precision;
        let builder = TopoBuilder::new();
        // `aMapReorderedWires` (`cxx:373`, OCC21771): reorder-only wire replaces.
        let mut map_reordered_wires: HashMap<usize, TopoShape> = HashMap::new();
        let mut is_replaced = false;
        let mut reorder_done5 = false;

        let t_first = std::time::Instant::now();
        let _bs_first =
            occt_geom2d::bspline_curve::bs_time::enter(occt_geom2d::bspline_curve::bs_time::FIX_FIRST);
        if self.modes.need_fix_wire() {
            // `cxx:388-395`: Apply then EmptyCopied tmpFace FORWARD.
            let mut s = face.0.clone();
            s = self.context.apply(&s);
            let s_face = if s.is_face() {
                Face(s.clone())
            } else {
                face.clone()
            };
            let mut tmp_face = empty_copied_face(&s_face);
            tmp_face.0.set_orientation(Orientation::Forward);

            // `cxx:398-408`: AutoCorrectPrecisionMode.
            let wire_precision =
                if self.modes.auto_correct_precision() {
                    let size = least_edge_size(&s);
                    let mut newpreci = saved_precision.min(size / 2.0);
                    newpreci *= 1.00001;
                    if saved_precision > newpreci && newpreci > CONFUSION {
                        self.precision = newpreci;
                        newpreci
                    } else {
                        saved_precision
                    }
                } else {
                    saved_precision
                };

            let first_modes = self.wire_modes.first_wire_round();
            let mut fixed = false;
            let mut is_fix_reorder = false;
            // `ShapeFix_Face::Perform` reuses ONE `theAdvFixWire` for every wire
            // of the face (`cxx:349`, `:378`) with the same `mySurf` handle, so
            // `ShapeFix_Edge::myProjector` and its `myCache`
            // (`ShapeConstruct_ProjectCurveOnSurface.cxx:66`, cleared only by
            // `SetSurface` at `cxx:676-683`) carry the previous wire's pcurve
            // endpoints into the next wire's projection. The `2*PI` branch of a
            // pcurve on a periodic surface is chosen from those anchors
            // (`fixPeriodicityTroubles`, `cxx:946-1013`), so a fresh cache per
            // wire puts one wire of a torus face half a period away from the
            // rest of the face.
            let mut wire_cache = crate::pcurve_full::ProjectorCache::new();

            for child in stored_children(&s_face) {
                if child.shape_type() != ShapeType::Wire {
                    builder.add(&mut tmp_face.0, &child);
                    continue;
                }
                let mut wire = Wire(child.clone());
                let (manifold, non_manifold) = edge_counts(&wire);
                if manifold == 0 {
                    if non_manifold != 0 {
                        builder.add_wire(&mut tmp_face, &wire);
                    } else {
                        fixed = true;
                        self.status |= DONE5;
                    }
                    continue;
                }
                let before_key = shape_key(&wire.0);
                let round = perform_wire_first_round(
                    &mut wire,
                    &s_face,
                    wire_precision,
                    &mut self.context,
                    &first_modes,
                    &mut wire_cache,
                );
                is_fix_reorder |= round.reorder_done;
                reorder_done5 |= round.reorder_done5;
                let wire_fixed = round.fixed;
                fixed |= wire_fixed;
                // `cxx:445-463`: after `Perform` returns true, always take
                // `theAdvFixWire->Wire()` (FORWARD rebuild from WireData) and
                // `B.Add(tmpFace, wire)`. A REVERSED child kept in place leaves
                // FixLacking in the second round on the dual WireData mapping.
                let w = wire_after_fix(&wire);
                if wire_fixed {
                    self.context.replace(&child, &w.0);
                    let (m, nm) = edge_counts(&w);
                    if m == 0 && nm == 0 {
                        self.status |= DONE5;
                        continue;
                    }
                } else if !is_same(&child, &w.0) {
                    // `cxx:458-460`: reorder-only Bind.
                    map_reordered_wires.insert(before_key, w.0.clone());
                }
                builder.add_wire(&mut tmp_face, &w);
            }

            if !self.fwd {
                tmp_face.0.set_orientation(Orientation::Reversed);
            }
            if fixed {
                self.context.replace(&s, &tmp_face.0);
                is_replaced = true;
            }
            if fixed || is_fix_reorder {
                face = tmp_face;
                self.face = Some(face.clone());
                // `cxx:486-489`: DONE1 unless StatusReorder(DONE5).
                if !reorder_done5 {
                    self.status |= DONE1;
                }
            }
        }

        let d_first = t_first.elapsed().as_secs_f64();
        drop(_bs_first);
        self.dump_pcurves("after-wires");
        // `cxx:493-494`.
        self.result = Some(face.0.clone());
        let sav_shape = face.0.clone();
        let t_periodic = std::time::Instant::now();
        if self.modes.need_fix_periodic_degenerated() {
            self.fix_periodic_degenerated();
        }
        let d_periodic = t_periodic.elapsed().as_secs_f64();
        let t_seam = std::time::Instant::now();
        let _bs_seam =
            occt_geom2d::bspline_curve::bs_time::enter(occt_geom2d::bspline_curve::bs_time::FIX_SEAM);
        if self.modes.need_fix_missing_seam() && self.fix_missing_seam() {
            self.status |= DONE3;
        }
        drop(_bs_seam);
        let d_seam = t_seam.elapsed().as_secs_f64();

        let t_second = std::time::Instant::now();
        let _bs_second = occt_geom2d::bspline_curve::bs_time::enter(
            occt_geom2d::bspline_curve::bs_time::FIX_SECOND,
        );
        let root = self.result.clone().unwrap_or_else(|| face.0.clone());
        let second_modes = self.wire_modes.second_wire_round();
        let wire_precision = self.precision;
        for source_face in stored_faces(&root) {
            // `cxx:516`: `myFace = TopoDS::Face(exp.Current())` then Apply.
            face = apply_face(&source_face, &mut self.context);
            self.face = Some(face.clone());
            // `cxx:517`: `NeedCheckSplitWire`.
            let mut need_check_split_wire = false;

            // `cxx:520-637`: second wire round EmptyCopied rebuild.
            if self.modes.need_fix_wire() {
                let mut s = face.0.clone();
                s = self.context.apply(&s);
                let s_face = if s.is_face() {
                    Face(s.clone())
                } else {
                    face.clone()
                };
                let mut tmp_face = empty_copied_face(&s_face);
                tmp_face.0.set_orientation(Orientation::Forward);
                let mut fixed = false;

                for child in stored_children(&s_face) {
                    if child.shape_type() != ShapeType::Wire {
                        // `cxx:544-547`.
                        builder.add(&mut tmp_face.0, &child);
                        continue;
                    }
                    let mut wire = Wire(child.clone());
                    let (manifold, non_manifold) = edge_counts(&wire);
                    // `cxx:552-563`: NbEdges()==0.
                    if manifold == 0 {
                        if non_manifold != 0 {
                            builder.add_wire(&mut tmp_face, &wire);
                        } else {
                            fixed = true;
                            self.status |= DONE5;
                        }
                        continue;
                    }
                    let before_key = shape_key(&wire.0);
                    let round = perform_wire_second_round(
                        &mut wire,
                        &s_face,
                        wire_precision,
                        &mut self.context,
                        &second_modes,
                    );
                    need_check_split_wire |= round.removed_segment;
                    // `cxx:572`: always `theAdvFixWire->Wire()`.
                    let w = wire_after_fix(&wire);
                    let wire_fixed = round.fixed;
                    if wire_fixed {
                        // `cxx:573-578`.
                        self.context.replace(&child, &w.0);
                        fixed = true;
                    } else if !is_same(&child, &w.0) {
                        // `cxx:580-583`: reorder-only Bind.
                        map_reordered_wires.insert(before_key, w.0.clone());
                    }
                    // `cxx:592-613`: FixLoopWire inside the per-wire loop.
                    if self.modes.need_fix_loop_wires() {
                        if let Some(loop_wires) = fix_loop_wire(&w, &s_face) {
                            self.status |= DONE7;
                            fixed = true;
                            for lw in &loop_wires {
                                builder.add_wire(&mut tmp_face, lw);
                            }
                            continue;
                        }
                    }
                    builder.add_wire(&mut tmp_face, &w);
                }

                // `cxx:621-637`: Replace only when fixed.
                if fixed {
                    if !self.fwd {
                        tmp_face.0.set_orientation(Orientation::Reversed);
                    }
                    if !is_replaced && !is_same(&a_init_face, &sav_shape) {
                        self.context.replace(&a_init_face, &sav_shape);
                    }
                    self.context.replace(&s, &tmp_face.0);
                    is_replaced = true;
                    face = tmp_face;
                    self.face = Some(face.clone());
                    self.status |= DONE1;
                }
            }

            // `cxx:640-683`: NeedCheckSplitWire EmptyCopied.
            if need_check_split_wire
                && split_face_after_removed_segment(&face, &mut self.context)
            {
                self.status |= DONE8;
                face = apply_face(&face, &mut self.context);
                self.face = Some(face.clone());
            }
            if self.fix_wires_two_coinc_edges() {
                self.status |= DONE7;
            }            if self.modes.need_fix_intersecting_wires() && self.fix_intersecting_wires() {
                self.status |= DONE6;
            }
            if self.modes.need_fix_orientation() && self.fix_orientation() {
                self.status |= DONE2;
            }

            let mut need_split = true;
            let mut natural = false;
            if self.fix_add_natural_bound() {
                need_split = false;
                natural = true;
                self.status |= DONE5;
            }
            let mut split = false;
            if self.modes.need_fix_split_face()
                && need_split
                && self.map_wires.len() > 1
                && self.fix_split_face()
            {
                split = true;
                self.status |= DONE8;
            }
            if crate::debug_flags::record_phase() && self.map_wires.len() > 1 {
                let b = crate::brep_bnd_lib::shape_bnd_box(&a_init_face);
                eprintln!(
                    "PHASE face-multiwire wires={} natural={} split={} bbox={b:?}",
                    self.map_wires.len(),
                    natural as u8,
                    split as u8
                );
            }
        }

        let d_second = t_second.elapsed().as_secs_f64();
        drop(_bs_second);
        self.precision = saved_precision;

        let t_tail = std::time::Instant::now();
        // `cxx:752-774`: reorder-only Replace chain then Apply(aInitFace).
        if self.status != 0 && !is_replaced && !is_same(&a_init_face, &sav_shape) {
            if !map_reordered_wires.is_empty() {
                for child in stored_children(&Face(a_init_face.clone())) {
                    let mut cur = child;
                    let mut guard = 0;
                    while guard < 64 {
                        let key = shape_key(&cur);
                        let Some(next) = map_reordered_wires.get(&key).cloned() else {
                            break;
                        };
                        self.context.replace(&cur, &next);
                        cur = next;
                        guard += 1;
                    }
                }
            }
            self.context.replace(&a_init_face, &sav_shape);
        }
        let final_root = self.context.apply(&a_init_face);
        self.result = Some(final_root.clone());
        if crate::debug_flags::record_phase() {
            let n = crate::topo_tools::explorer_shapes(&final_root, crate::abs::ShapeType::Face)
                .len();
            if n != 1 {
                let b = crate::brep_bnd_lib::shape_bnd_box(&a_init_face);
                eprintln!("PHASE face-split faces={n} bbox={b:?}");
            }
        }

        if self.modes.need_fix_small_area_wire() {
            for small_face in stored_faces(&final_root) {
                self.face = Some(small_face);
                if self.fix_small_area_wire(self.modes.is_remove_small_face()) {
                    self.status |= DONE4;
                }
            }
            self.result = Some(self.context.apply(&final_root));
        }
        let d_tail = t_tail.elapsed().as_secs_f64();

        if ft {
            let total = t_all.elapsed().as_secs_f64();
            FIX_N.fetch_add(1, Ordering::Relaxed);
            FIX_INIT.fetch_add((d_init * 1e9) as u64, Ordering::Relaxed);
            FIX_FIRST.fetch_add((d_first * 1e9) as u64, Ordering::Relaxed);
            FIX_PERIODIC.fetch_add((d_periodic * 1e9) as u64, Ordering::Relaxed);
            FIX_SEAM.fetch_add((d_seam * 1e9) as u64, Ordering::Relaxed);
            FIX_SECOND.fetch_add((d_second * 1e9) as u64, Ordering::Relaxed);
            FIX_TAIL.fetch_add((d_tail * 1e9) as u64, Ordering::Relaxed);
            FIX_TOTAL.fetch_add((total * 1e9) as u64, Ordering::Relaxed);
            let n = FIX_N.load(Ordering::Relaxed);
            let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
            if n % 250 == 0 {
                eprintln!(
                    "DOGS_FIX faces={} init={:.2}s first={:.2}s periodic={:.2}s seam={:.2}s second={:.2}s tail={:.2}s total={:.2}s",
                    n,
                    secs(&FIX_INIT),
                    secs(&FIX_FIRST),
                    secs(&FIX_PERIODIC),
                    secs(&FIX_SEAM),
                    secs(&FIX_SECOND),
                    secs(&FIX_TAIL),
                    secs(&FIX_TOTAL)
                );
            }
        }

        self.status != 0
    }
}
