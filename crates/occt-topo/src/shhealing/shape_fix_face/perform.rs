//! `ShapeFix_Face::Perform` (`ShapeFix_Face.cxx:345-736`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::CONFUSION;

use super::prelude::*;
use super::ShapeFixFace;
use crate::shape_fix_compose_shell::ReShape;
use crate::shhealing::face_geom_helpers::empty_copied_face;
use crate::shhealing::{
    fix_loop_wire, least_edge_size, perform_wire_first_round, perform_wire_second_round,
    split_face_after_removed_segment,
};
use crate::topo_tools::is_same;

const DONE1: i32 = 0x0001;
const DONE2: i32 = 0x0002;
const DONE3: i32 = 0x0004;
const DONE4: i32 = 0x0008;
const DONE5: i32 = 0x0010;
const DONE6: i32 = 0x0020;
const DONE7: i32 = 0x0040;
const DONE8: i32 = 0x0080;

fn shape_key(shape: &TopoShape) -> usize {
    Arc::as_ptr(&shape.tshape) as usize
}

fn wire_state(wire: &Wire) -> Vec<(usize, Orientation)> {
    wire.0
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .iter()
        .map(|shape| (shape_key(shape), shape.orientation()))
        .collect()
}

fn edge_counts(wire: &Wire) -> (usize, usize) {
    edges_of_wire(wire).iter().fold((0, 0), |mut counts, edge| {
        match edge.0.orientation() {
            Orientation::Forward | Orientation::Reversed => counts.0 += 1,
            Orientation::Internal | Orientation::External => counts.1 += 1,
        }
        counts
    })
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
        let a_init_face = initial_face.0.clone();
        let mut face = apply_face(&initial_face, &mut self.context);
        self.face = Some(face.clone());

        let saved_precision = self.precision;
        let builder = TopoBuilder::new();
        // `aMapReorderedWires` (`cxx:373`, OCC21771): reorder-only wire replaces.
        let mut map_reordered_wires: HashMap<usize, TopoShape> = HashMap::new();
        let mut is_replaced = false;
        let mut reorder_done5 = false;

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
                let before_state = wire_state(&wire);
                let round = perform_wire_first_round(
                    &mut wire,
                    &s_face,
                    wire_precision,
                    &mut self.context,
                    &first_modes,
                );
                is_fix_reorder |= round.reorder_done;
                reorder_done5 |= round.reorder_done5;
                let wire_fixed = round.fixed;
                fixed |= wire_fixed;
                // `cxx:445`: `TopoDS_Wire w = theAdvFixWire->Wire()`.
                // In-place mutation keeps the same TShape; rebuild a fresh wire
                // when the edge sequence changed so Replace / Bind see a new
                // shape the way `ShapeExtend_WireData::Wire()` does.
                let w = if before_state != wire_state(&wire) {
                    let edges = edges_of_wire(&wire);
                    TopoBuilder::new().make_wire(&edges)
                } else {
                    wire.clone()
                };
                if wire_fixed {
                    self.context.replace(&child, &w.0);
                    if edge_counts(&w).0 == 0 && edge_counts(&w).1 == 0 {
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

        // `cxx:493-494`.
        self.result = Some(face.0.clone());
        let sav_shape = face.0.clone();
        if self.modes.need_fix_periodic_degenerated() {
            self.fix_periodic_degenerated();
        }
        if self.modes.need_fix_missing_seam() && self.fix_missing_seam() {
            self.status |= DONE3;
        }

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
                    let before_state = wire_state(&wire);
                    let round = perform_wire_second_round(
                        &mut wire,
                        &s_face,
                        wire_precision,
                        &second_modes,
                    );
                    need_check_split_wire |= round.removed_segment;
                    // `cxx:572`: `TopoDS_Wire w = theAdvFixWire->Wire()`.
                    let w = if before_state != wire_state(&wire) {
                        let edges = edges_of_wire(&wire);
                        TopoBuilder::new().make_wire(&edges)
                    } else {
                        wire.clone()
                    };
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
            }
            if self.modes.need_fix_intersecting_wires() && self.fix_intersecting_wires() {
                self.status |= DONE6;
            }
            if self.modes.need_fix_orientation() && self.fix_orientation() {
                self.status |= DONE2;
            }

            let mut need_split = true;
            if self.fix_add_natural_bound() {
                need_split = false;
                self.status |= DONE5;
            }
            if self.modes.need_fix_split_face()
                && need_split
                && self.map_wires.len() > 1
                && self.fix_split_face()
            {
                self.status |= DONE8;
            }
        }

        self.precision = saved_precision;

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

        if self.modes.need_fix_small_area_wire() {
            for small_face in stored_faces(&final_root) {
                self.face = Some(small_face);
                if self.fix_small_area_wire(self.modes.is_remove_small_face()) {
                    self.status |= DONE4;
                }
            }
            self.result = Some(self.context.apply(&final_root));
        }

        self.status != 0
    }
}
