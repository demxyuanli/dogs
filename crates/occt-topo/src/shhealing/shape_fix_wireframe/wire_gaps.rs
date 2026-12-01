use super::prelude::*;
use super::ShapeFixWireframe;

impl ShapeFixWireframe {
    pub fn fix_wire_gaps(&mut self) -> bool {
        self.status_wire_gaps = SHAPEEXTEND_OK;
        let Some(mut shape) = self.shape.clone() else {
            return false;
        };
        // Context is always present in this port; still Apply like the else arm.
        {
            let applied = self.context.apply(&shape);
            self.shape = Some(applied.clone());
            shape = applied;
        }

        let prec = if self.precision > 0.0 {
            self.precision
        } else {
            CONFUSION
        };

        if shape.shape_type() == ShapeType::Compound {
            return self.fix_wire_gaps_compound(&shape, prec);
        }

        let modes = WireFixModes::naked();

        for face_s in explorer_shapes(&shape, ShapeType::Face) {
            let tmp_f = self.context.apply(&face_s);
            let Some(mut face) = Face::wrap(tmp_f) else {
                continue;
            };
            if face.0.orientation() == Orientation::Reversed {
                face.0.set_orientation(Orientation::Forward);
            }
            for child in cumulated_children(&face.0) {
                if child.shape_type() != ShapeType::Wire {
                    continue;
                }
                let tmp_w = self.context.apply(&child);
                let Some(mut wire) = Wire::wrap(tmp_w) else {
                    continue;
                };
                let _ = fix_reorder_wire_3d(&wire);
                let st3 = fix_gaps3d(&mut wire, &mut self.context, prec, &modes);
                if st3.done() {
                    self.status_wire_gaps |= SHAPEEXTEND_DONE1;
                }
                if st3.fail() {
                    self.status_wire_gaps |= SHAPEEXTEND_FAIL1;
                }
                let st2 = fix_gaps2d(
                    &mut wire,
                    Some(&face),
                    &mut self.context,
                    prec,
                    &modes,
                );
                if st2.done() {
                    self.status_wire_gaps |= SHAPEEXTEND_DONE2;
                }
                if st2.fail() {
                    self.status_wire_gaps |= SHAPEEXTEND_FAIL2;
                }
                // SendWarning omitted (Message_Msg).
                let _ = (st3, st2);
            }
        }

        // Free wires not on a face (enk Part 1).
        for wire_s in explorer_shapes_avoiding(&shape, ShapeType::Wire, ShapeType::Face) {
            let tmp_w = self.context.apply(&wire_s);
            let Some(mut wire) = Wire::wrap(tmp_w) else {
                continue;
            };
            let _ = fix_reorder_wire_3d(&wire);
            let st3 = fix_gaps3d(&mut wire, &mut self.context, prec, &modes);
            if st3.done() {
                self.status_wire_gaps |= SHAPEEXTEND_DONE1;
            }
            if st3.fail() {
                self.status_wire_gaps |= SHAPEEXTEND_FAIL1;
            }
        }

        if !self.status_wire_gaps(SHAPEEXTEND_DONE) {
            return false;
        }

        let applied = self.context.apply(&shape);
        self.shape = Some(applied.clone());
        shape_fix_same_parameter(&applied, false, 0.0);

        for face_s in explorer_shapes(&applied, ShapeType::Face) {
            let Some(mut face) = Face::wrap(face_s.clone()) else {
                continue;
            };
            if face.0.orientation() == Orientation::Reversed {
                face.0.set_orientation(Orientation::Forward);
            }
            for child in cumulated_children(&face.0) {
                if child.shape_type() != ShapeType::Wire {
                    continue;
                }
                let Some(mut wire) = Wire::wrap(child.clone()) else {
                    continue;
                };
                let _ = fix_reorder_wire_3d(&wire);
                let _ = fix_self_intersection(
                    &mut wire,
                    &face,
                    prec,
                    need_fix(modes.fix_intersecting_edges_mode, true),
                    modes.topo_mode,
                    None,
                );
                for e in edges_of(&wire.0) {
                    fix_vertex_tolerance_edge(&e);
                }
            }
        }
        for wire_s in explorer_shapes_avoiding(&applied, ShapeType::Wire, ShapeType::Face) {
            let Some(mut wire) = Wire::wrap(wire_s.clone()) else {
                continue;
            };
            let _ = fix_reorder_wire_3d(&wire);
            // UNPORTED free-wire FixSelfIntersection without face: OCCT
            // `ShapeFix_Wire::FixSelfIntersection` returns false when
            // `!IsReady()` (`ShapeFix_Wire.cxx:1086-1089`), and
            // `ShapeAnalysis_Wire::IsReady` requires `!myFace.IsNull()`
            // (`ShapeAnalysis_Wire.lxx:27-30`). No no-face control flow to mirror.
            let _ = &modes;
            for e in edges_of(&wire.0) {
                fix_vertex_tolerance_edge(&e);
            }
        }
        true
    }

    fn fix_wire_gaps_compound(&mut self, sav_shape: &TopoShape, _prec: f64) -> bool {
        let mut loc_modified = false;
        let mut parts: Vec<TopoShape> = Vec::new();
        let mut cont: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        for child in cumulated_children(sav_shape) {
            let loc = child.location().clone();
            let shape1 = child.located(&TopLocLocation::identity());
            let key = shape_map_key(&shape1);
            let res = if let Some(bound) = cont.get(&key) {
                bound.oriented(shape1.orientation())
            } else {
                self.shape = Some(shape1.clone());
                let _ = self.fix_wire_gaps();
                let res = self.shape.clone().unwrap_or(shape1.clone());
                cont.insert(shape_map_key(&shape1), res.clone());
                res
            };
            if !is_same(&res, &shape1) {
                loc_modified = true;
            }
            let mut located = res;
            located.set_location(&loc);
            parts.push(located);
            let _ = shape1;
        }
        if loc_modified {
            let c = TopoBuilder::new().make_compound_of(&parts);
            let mut c_s = c.0;
            c_s.set_orientation(sav_shape.orientation());
            self.context.replace(sav_shape, &c_s);
        }
        self.shape = Some(self.context.apply(sav_shape));
        self.status_wire_gaps(SHAPEEXTEND_DONE)
    }
}
