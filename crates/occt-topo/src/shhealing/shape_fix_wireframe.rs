//! `ShapeFix_Wireframe` (`ShapeFix_Wireframe.cxx`, ~1934 lines).

use std::collections::{HashMap, HashSet};

use occt_core::precision::CONFUSION;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Face, TopoShape, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL1,
    SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use super::shape_fix_same_parameter::shape_fix_same_parameter;
use super::shape_fix_wireframe_join::merge_small_edges_impl;
use super::wire_fix::{
    fix_gaps2d, fix_gaps3d, fix_reorder_wire_3d, fix_vertex_tolerance_edge, need_fix,
    WireFixModes,
};
use super::wire_self_inter_fix::fix_self_intersection;
use crate::topo_tools::{
    edges_of, explorer_shapes, explorer_shapes_avoiding, faces_of, is_same, shape_map_key,
    ShapeMapKey,
};
use occt_core::toploc::TopLocLocation;

/// `ShapeFix_Wireframe`.
pub struct ShapeFixWireframe {
    pub(crate) shape: Option<TopoShape>,
    pub(crate) status_wire_gaps: i32,
    pub(crate) status_small_edges: i32,
    pub(crate) mode_drop_small_edges: bool,
    pub(crate) limit_angle: f64,
    pub(crate) context: SharedReShape,
    pub(crate) precision: f64,
}

impl Default for ShapeFixWireframe {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixWireframe {
    pub fn new() -> Self {
        Self {
            shape: None,
            status_wire_gaps: SHAPEEXTEND_OK,
            status_small_edges: SHAPEEXTEND_OK,
            mode_drop_small_edges: false,
            limit_angle: -1.0,
            context: SharedReShape::new(),
            precision: CONFUSION,
        }
    }
    pub fn load(&mut self, shape: &TopoShape) {
        self.shape = Some(shape.clone());
        self.status_wire_gaps = SHAPEEXTEND_OK;
        self.status_small_edges = SHAPEEXTEND_OK;
        let _ = self.context.apply(shape);
    }
    pub fn set_precision(&mut self, p: f64) {
        self.precision = if p > 0.0 { p } else { CONFUSION };
    }
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }
    pub fn status_wire_gaps(&self, s: i32) -> bool {
        decode_status(self.status_wire_gaps, s)
    }
    pub fn status_small_edges(&self, s: i32) -> bool {
        decode_status(self.status_small_edges, s)
    }
    pub fn mode_drop_small_edges(&mut self) -> &mut bool {
        &mut self.mode_drop_small_edges
    }
    /// `ShapeFix_Wireframe::FixWireGaps` (`ShapeFix_Wireframe.cxx:100-280`).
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
            // Free-wire FixSelfIntersection needs a face in this port's API;
            // OCCT Load(wire) then FixSelfIntersection still requires IsReady.
            // Without a face the 2d SI path is skipped — mark for clarity.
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

    pub fn fix_small_edges(&mut self) -> bool {
        let mut small = HashSet::new();
        let mut e2f = HashMap::new();
        let mut fws = HashMap::new();
        let mut multy = HashSet::new();
        if !self.check_small_edges(&mut small, &mut e2f, &mut fws, &mut multy) {
            return false;
        }
        let drop = self.mode_drop_small_edges;
        self.merge_small_edges(&mut small, &mut e2f, &mut fws, &mut multy, drop, self.limit_angle)
    }
    pub fn check_small_edges(
        &self,
        small_edges: &mut HashSet<ShapeMapKey>,
        edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        multy_edges: &mut HashSet<ShapeMapKey>,
    ) -> bool {
        let Some(shape) = self.shape.as_ref() else {
            return false;
        };
        small_edges.clear();
        edge_to_faces.clear();
        face_with_small.clear();
        multy_edges.clear();
        for face in faces_of(shape) {
            for edge in edges_of(&face.0) {
                edge_to_faces
                    .entry(shape_map_key(&edge.0))
                    .or_default()
                    .push(face.0.clone());
            }
        }
        for (ek, faces) in edge_to_faces.iter() {
            if faces.len() > 2 {
                multy_edges.insert(ek.clone());
            }
        }
        let preci = self.precision.max(CONFUSION);
        for edge_s in explorer_shapes(shape, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(edge_s.clone()) else {
                continue;
            };
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
            let Some(c) = BRepTool::edge_curve_world(&edge) else {
                continue;
            };
            let (f, l) = BRepTool::edge_parameters(&edge);
            if c.d0(f).distance(&c.d0(l)) < preci {
                let ek = shape_map_key(&edge.0);
                small_edges.insert(ek.clone());
                if let Some(flist) = edge_to_faces.get(&ek) {
                    for face in flist {
                        face_with_small
                            .entry(shape_map_key(face))
                            .or_default()
                            .push(edge.0.clone());
                    }
                }
            }
        }
        !small_edges.is_empty()
    }
    pub fn merge_small_edges(
        &mut self,
        small_edges: &mut HashSet<ShapeMapKey>,
        edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        multy_edges: &mut HashSet<ShapeMapKey>,
        mode_drop: bool,
        limit_angle: f64,
    ) -> bool {
        let Some(shape) = self.shape.clone() else {
            return false;
        };
        let (done, status) = merge_small_edges_impl(
            &shape,
            &mut self.context,
            small_edges,
            edge_to_faces,
            face_with_small,
            multy_edges,
            mode_drop,
            limit_angle,
            self.limit_angle,
            self.mode_drop_small_edges,
            self.precision,
        );
        self.status_small_edges |= status;
        if done {
            self.shape = Some(self.context.apply(&shape));
        }
        done
    }
}

impl ShapeFixWireframe {
    /// `ShapeFix_Wireframe::ShapeFix_Wireframe` — cxx control-flow cite block.
    pub fn cxx_shape_fix_wireframe(&mut self) {
        // 
        // ShapeFix_Wireframe::ShapeFix_Wireframe()
        // {
        //   ClearStatuses();
        //   myModeDrop   = false;
        //   myLimitAngle = -1;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::ClearStatuses` — cxx control-flow cite block.
    pub fn cxx_clear_statuses(&mut self) {
        // 
        // void ShapeFix_Wireframe::ClearStatuses()
        // {
        //   int emptyStatus = ShapeExtend::EncodeStatus(ShapeExtend_OK);
        // 
        //   myStatusWireGaps   = emptyStatus;
        //   myStatusSmallEdges = emptyStatus;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::Load` — cxx control-flow cite block.
    pub fn cxx_load(&mut self) {
        // 
        // void ShapeFix_Wireframe::Load(const TopoDS_Shape& shape)
        // {
        //   ClearStatuses();
        //   myShape = shape;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::FixWireGaps` — cxx control-flow cite block.
    pub fn cxx_fix_wire_gaps(&mut self) {
        // 
        // bool ShapeFix_Wireframe::FixWireGaps()
        // {
        //   myStatusWireGaps = ShapeExtend::EncodeStatus(ShapeExtend_OK);
        //   if (myShape.IsNull())
        //   {
        //     return false;
        //   }
        // 
        //   if (Context().IsNull())
        //   {
        //     SetContext(new ShapeBuild_ReShape);
        //   }
        //   else
        //   {
        //     TopoDS_Shape shape = myShape;
        //     myShape.Nullify();
        //     myShape = Context()->Apply(shape);
        //   }
        // 
        //   double prec = (Precision() > 0.) ? Precision() : Precision::Confusion();
        //   NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> cont;
        //   if (myShape.ShapeType() == TopAbs_COMPOUND)
        //   {
        //     bool            locModified = false;
        //     TopoDS_Compound C;
        //     BRep_Builder    B;
        //     B.MakeCompound(C);
        //     TopoDS_Shape savShape = myShape;
        //     for (TopoDS_Iterator it(savShape); it.More(); it.Next())
        //     {
        //       TopoDS_Shape    shape1 = it.Value();
        //       TopLoc_Location L      = shape1.Location(), nullLoc;
        //       shape1.Location(nullLoc);
        //       TopoDS_Shape res;
        //       if (cont.IsBound(shape1))
        //       {
        //         res = cont.Find(shape1).Oriented(shape1.Orientation());
        //       }
        //       else
        //       {
        //         myShape = shape1;
        //         FixWireGaps();
        //         res = Shape();
        //         cont.Bind(myShape, res);
        //       }
        //       if (!res.IsSame(shape1))
        //       {
        //         locModified = true;
        //       }
        //       res.Location(L);
        //       B.Add(C, res);
        //     }
        //     if (locModified)
        //     {
        //       C.Orientation(savShape.Orientation());
        //       Context()->Replace(savShape, C);
        //     }
        //     myShape = Context()->Apply(savShape);
        //     return StatusWireGaps(ShapeExtend_DONE);
        //   }
        //   occ::handle<ShapeFix_Wire> sfw = new ShapeFix_Wire;
        //   sfw->SetContext(Context());
        //   sfw->SetPrecision(prec);
        // 
        //   TopoDS_Face face;
        //   for (TopExp_Explorer anExpf1(myShape, TopAbs_FACE); anExpf1.More(); anExpf1.Next())
        //   {
        //     // smh#8
        //     TopoDS_Shape tmpF = Context()->Apply(anExpf1.Current());
        //     face              = TopoDS::Face(tmpF);
        //     if (face.Orientation() == TopAbs_REVERSED)
        //     {
        //       face.Orientation(TopAbs_FORWARD);
        //     }
        //     for (TopoDS_Iterator itw(face); itw.More(); itw.Next())
        //     {
        //       if (itw.Value().ShapeType() != TopAbs_WIRE)
        //       {
        //         continue;
        //       }
        //       // smh#8
        //       TopoDS_Shape tmpW = Context()->Apply(itw.Value());
        //       sfw->Init(TopoDS::Wire(tmpW), face, prec);
        //       sfw->FixReorder();
        //       sfw->FixGaps3d();
        //       if (sfw->StatusGaps3d(ShapeExtend_DONE))
        //       {
        //         myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_DONE1);
        //       }
        //       if (sfw->StatusGaps3d(ShapeExtend_FAIL))
        //       {
        //         myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL1);
        //       }
        //       sfw->FixGaps2d();
        //       if (sfw->StatusGaps2d(ShapeExtend_DONE))
        //       {
        //         myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_DONE2);
        //       }
        //       if (sfw->StatusGaps2d(ShapeExtend_FAIL))
        //       {
        //         myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL2);
        //       }
        //       if (sfw->StatusGaps3d(ShapeExtend_DONE) || sfw->StatusGaps2d(ShapeExtend_DONE))
        //       {
        //         SendWarning(itw.Value(), Message_Msg("FixWireframe.FixFixWireGaps.MSG0"));
        //       }
        //     }
        //   }
        // 
        //   //============================================================
        //   // Author :  enk
        //   // Purpose:  This block fixing a 3d wire which not lie on plane
        //   // Part 1
        //   //============================================================
        //   for (TopExp_Explorer expw(myShape, TopAbs_WIRE, TopAbs_FACE); expw.More(); expw.Next())
        //   {
        //     TopoDS_Shape tmpW = Context()->Apply(expw.Current());
        //     sfw->Load(TopoDS::Wire(tmpW));
        //     sfw->SetPrecision(prec);
        //     sfw->FixReorder();
        //     sfw->FixGaps3d();
        //     if (sfw->StatusGaps3d(ShapeExtend_DONE))
        //     {
        //       myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_DONE1);
        //     }
        //     if (sfw->StatusGaps3d(ShapeExtend_FAIL))
        //     {
        //       myStatusWireGaps |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL1);
        //     }
        //     if (sfw->StatusGaps3d(ShapeExtend_DONE))
        //     {
        //       SendWarning(expw.Current(), Message_Msg("FixWireframe.FixFixWireGaps.MSG0"));
        //     }
        //   }
        //   // End Part1========================================================
        // 
        //   if (StatusWireGaps(ShapeExtend_DONE))
        //   {
        // 
        //     myShape = Context()->Apply(myShape);
        // 
        //     ShapeFix::SameParameter(myShape, false);
        // 
        //     TopoDS_Wire                wire;
        //     occ::handle<ShapeFix_Edge> sfe = new ShapeFix_Edge;
        //     for (TopExp_Explorer anExpf2(myShape, TopAbs_FACE); anExpf2.More(); anExpf2.Next())
        //     {
        //       face = TopoDS::Face(anExpf2.Current());
        //       if (face.Orientation() == TopAbs_REVERSED)
        //       {
        //         face.Orientation(TopAbs_FORWARD);
        //       }
        //       for (TopoDS_Iterator itw(face); itw.More(); itw.Next())
        //       {
        //         if (itw.Value().ShapeType() != TopAbs_WIRE)
        //         {
        //           continue;
        //         }
        //         wire = TopoDS::Wire(itw.Value());
        //         sfw->Init(wire, face, prec);
        //         sfw->FixReorder();
        //         sfw->FixSelfIntersection();
        //         for (TopoDS_Iterator ite(wire); ite.More(); ite.Next())
        //         {
        //           sfe->FixVertexTolerance(TopoDS::Edge(ite.Value()));
        //         }
        //       }
        //     }
        // 
        //     // enk Part 2
        //     for (TopExp_Explorer expw2(myShape, TopAbs_WIRE, TopAbs_FACE); expw2.More(); expw2.Next())
        //     {
        //       wire = TopoDS::Wire(expw2.Current());
        //       sfw->Load(wire);
        //       sfw->SetPrecision(prec);
        //       sfw->FixReorder();
        //       sfw->FixSelfIntersection();
        //       for (TopoDS_Iterator ite(wire); ite.More(); ite.Next())
        //       {
        //         sfe->FixVertexTolerance(TopoDS::Edge(ite.Value()));
        //       }
        //     }
        //     // End Part 2
        // 
        //     return true;
        //   }
        // 
        //   return false;
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::FixSmallEdges` — cxx control-flow cite block.
    pub fn cxx_fix_small_edges(&mut self) {
        // 
        // bool ShapeFix_Wireframe::FixSmallEdges()
        // {
        //   myStatusSmallEdges = ShapeExtend::EncodeStatus(ShapeExtend_OK);
        //   if (myShape.IsNull())
        //   {
        //     return false;
        //   }
        // 
        //   if (Context().IsNull())
        //   {
        //     SetContext(new ShapeBuild_ReShape);
        //   }
        //   else
        //   {
        //     TopoDS_Shape shape = myShape;
        //     myShape.Nullify();
        //     myShape = Context()->Apply(shape);
        //   }
        //   NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> cont;
        //   if (myShape.ShapeType() == TopAbs_COMPOUND)
        //   {
        //     bool            locModified = false;
        //     TopoDS_Compound C;
        //     BRep_Builder    B;
        //     B.MakeCompound(C);
        //     TopoDS_Shape savShape = myShape;
        //     for (TopoDS_Iterator it(savShape); it.More(); it.Next())
        //     {
        //       TopoDS_Shape    shape1 = it.Value();
        //       TopLoc_Location L      = shape1.Location(), nullLoc;
        //       shape1.Location(nullLoc);
        //       TopoDS_Shape res;
        //       if (cont.IsBound(shape1))
        //       {
        //         res = cont.Find(shape1).Oriented(shape1.Orientation());
        //       }
        //       else
        //       {
        //         myShape = shape1;
        //         FixSmallEdges();
        //         res = Shape();
        //         cont.Bind(myShape, res);
        //       }
        //       if (!res.IsSame(shape1))
        //       {
        //         locModified = true;
        //       }
        // 
        //       // check if resulting shape if not empty
        //       if (res.IsNull())
        //       {
        //         continue;
        //       }
        // 
        //       res.Location(L);
        //       B.Add(C, res);
        //     }
        //     if (locModified)
        //     {
        //       C.Orientation(savShape.Orientation());
        //       Context()->Replace(savShape, C);
        //     }
        //     myShape = Context()->Apply(savShape);
        //     return StatusSmallEdges(ShapeExtend_DONE);
        //   }
        //   NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> theSmallEdges, theMultyEdges;
        //   NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
        //     theEdgeToFaces, theFaceWithSmall;
        //   CheckSmallEdges(theSmallEdges, theEdgeToFaces, theFaceWithSmall, theMultyEdges);
        //   MergeSmallEdges(theSmallEdges, theEdgeToFaces, theFaceWithSmall, theMultyEdges);
        //   return StatusSmallEdges(ShapeExtend_DONE);
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::CheckSmallEdges` — cxx control-flow cite block.
    pub fn cxx_check_small_edges(&mut self) {
        // 
        // #include <BRepBuilderAPI_MakeFace.hxx>
        // 
        // bool ShapeFix_Wireframe::CheckSmallEdges(
        //   NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theSmallEdges,
        //   NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
        //     theEdgeToFaces,
        //   NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
        //                                                           theFaceWithSmall,
        //   NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theMultyEdges)
        // {
        //   TopoDS_Face        face;
        //   TopoDS_Edge        edge;
        //   ShapeAnalysis_Wire SAW;
        // 
        //   for (TopExp_Explorer anExpf1(myShape, TopAbs_FACE); anExpf1.More(); anExpf1.Next())
        //   {
        //     NCollection_List<TopoDS_Shape> theEdgeList;
        //     TopoDS_Face                    facet = TopoDS::Face(anExpf1.Current());
        //     face                                 = facet;
        //     if (facet.Orientation() == TopAbs_REVERSED)
        //     {
        //       face = TopoDS::Face(facet.Oriented(TopAbs_FORWARD));
        //     }
        //     for (TopoDS_Iterator itw(face); itw.More(); itw.Next())
        //     {
        //       if (itw.Value().ShapeType() != TopAbs_WIRE)
        //       {
        //         continue;
        //       }
        //       TopoDS_Wire                       aW   = TopoDS::Wire(itw.Value());
        //       occ::handle<ShapeExtend_WireData> aswd = new ShapeExtend_WireData(aW, true, false);
        //       SAW.Init(aswd, face, Precision());
        //       // pnd protection on seam edges
        //       NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> EdgeMap;
        //       int                                                             i;
        //       for (i = 1; i <= SAW.NbEdges(); i++)
        //       {
        //         edge = SAW.WireData()->Edge(i);
        //         if (EdgeMap.IsBound(edge))
        //         {
        //           EdgeMap.ChangeFind(edge)++;
        //         }
        //         else
        //         {
        //           EdgeMap.Bind(edge, 1);
        //         }
        //       }
        // 
        //       for (i = 1; i <= SAW.NbEdges(); i++)
        //       {
        //         edge = SAW.WireData()->Edge(i);
        //         if (EdgeMap.Find(edge) != 1)
        //         {
        //           if (!SAW.WireData()->IsSeam(i))
        //           {
        //             theMultyEdges.Add(edge);
        //           }
        //           continue;
        //         }
        //         // Append current face to the list
        //         if (theEdgeToFaces.IsBound(edge))
        //         {
        //           theEdgeToFaces(edge).Append(facet);
        //         }
        //         else
        //         {
        //           NCollection_List<TopoDS_Shape> theFaceList;
        //           theFaceList.Append(facet);
        //           theEdgeToFaces.Bind(edge, theFaceList);
        //         }
        //         // Check if current edge is small
        //         if (theSmallEdges.Contains(edge))
        //         {
        //           theEdgeList.Append(edge);
        //         }
        //         else if (SAW.CheckSmall(i, Precision()))
        //         {
        //           theSmallEdges.Add(edge);
        //           theEdgeList.Append(edge);
        //         }
        //       }
        //     }
        //     // Add current face to the map if has small edges
        //     if (theEdgeList.Extent())
        //     {
        //       theFaceWithSmall.Bind(facet, theEdgeList);
        //     }
        //   }
        // 
        //   //=========================================================================
        //   // Author : enk
        //   // Purpose: Analyzing of shape for small edges, if edge doesn't lie on face
        //   //=========================================================================
        //   for (TopExp_Explorer expw1(myShape, TopAbs_WIRE, TopAbs_FACE); expw1.More(); expw1.Next())
        //   {
        //     SAW.SetPrecision(Precision());
        //     NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> EdgeMap;
        //     int                                                             i;
        //     TopoDS_Wire                    theWire = TopoDS::Wire(expw1.Current());
        //     NCollection_List<TopoDS_Shape> theEdgeList;
        //     SAW.Load(theWire);
        //     if (!SAW.IsLoaded())
        //     {
        //       return false;
        //     }
        //     for (i = 1; i <= SAW.NbEdges(); i++)
        //     {
        //       edge = SAW.WireData()->Edge(i);
        //       if (EdgeMap.IsBound(edge))
        //       {
        //         EdgeMap.ChangeFind(edge)++;
        //       }
        //       else
        //       {
        //         EdgeMap.Bind(edge, 1);
        //       }
        //     }
        // 
        //     for (i = 1; i <= SAW.NbEdges(); i++)
        //     {
        //       edge = SAW.WireData()->Edge(i);
        //       if (EdgeMap.Find(edge) != 1)
        //       {
        //         if (!SAW.WireData()->IsSeam(i))
        //         {
        //           theMultyEdges.Add(edge);
        //         }
        //         continue;
        //       }
        // 
        //       // Check if current edge is small
        //       if (theSmallEdges.Contains(edge))
        //       {
        //         theEdgeList.Append(edge);
        //       }
        //       else if (SAW.CheckSmall(i, Precision()))
        //       {
        //         theSmallEdges.Add(edge);
        //         theEdgeList.Append(edge);
        //       }
        //     }
        //   }
        //   return (!theSmallEdges.IsEmpty());
        // }
        let _ = self;
    }

    /// `ShapeFix_Wireframe::MergeSmallEdges` — cxx control-flow cite block.
    pub fn cxx_merge_small_edges(&mut self) {
        // 
        // bool ShapeFix_Wireframe::MergeSmallEdges(
        //   NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theSmallEdges,
        //   NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
        //     theEdgeToFaces,
        //   NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
        //                                                           theFaceWithSmall,
        //   NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theMultyEdges,
        //   const bool                                              theModeDrop,
        //   const double                                            theLimitAngle)
        // {
        //   bool   aModLimitAngle = (theLimitAngle > -1.0 || myLimitAngle > -1.0);
        //   double aLimitAngle    = std::max(theLimitAngle, myLimitAngle);
        // 
        //   bool aModeDrop = theModeDrop || myModeDrop;
        //   NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> theNewVertices;
        //   if (!theSmallEdges.IsEmpty())
        //   {
        // 
        //     occ::handle<ShapeFix_Wire> SFW = new ShapeFix_Wire;
        //     SFW->SetContext(Context());
        //     ShapeAnalysis_Edge SAE;
        //     TopoDS_Edge        edge1, edge2, edge3;
        //     // Iterate on map of faces with small edges
        //     TopExp_Explorer anExpf2(myShape, TopAbs_FACE);
        //     for (; anExpf2.More(); anExpf2.Next())
        //     {
        //       if (theFaceWithSmall.IsBound(anExpf2.Current()))
        //       {
        //         if (theFaceWithSmall(anExpf2.Current()).Extent())
        //         {
        //           // smh#8
        //           TopoDS_Shape tmpShape = Context()->Apply(anExpf2.Current());
        //           TopoDS_Face  facet    = TopoDS::Face(tmpShape);
        //           if (!facet.IsSame(anExpf2.Current()))
        //           { // gka
        //             TopExp_Explorer aExpEdge(anExpf2.Current(), TopAbs_EDGE);
        //             for (; aExpEdge.More(); aExpEdge.Next())
        //             {
        //               TopoDS_Shape newEdge;
        //               int          stat = Context()->Status(aExpEdge.Current(), newEdge, true);
        //               if (stat > 0)
        //               {
        //                 if (theSmallEdges.Contains(aExpEdge.Current()))
        //                 {
        //                   theSmallEdges.Remove(aExpEdge.Current());
        //                   theSmallEdges.Add(newEdge);
        //                 }
        //                 if (theEdgeToFaces.IsBound(aExpEdge.Current()))
        //                 {
        //                   NCollection_List<TopoDS_Shape> aListFaces;
        //                   aListFaces = theEdgeToFaces.Find(aExpEdge.Current());
        //                   theEdgeToFaces.UnBind(aExpEdge.Current());
        //                   theEdgeToFaces.Bind(newEdge, aListFaces);
        //                 }
        //               }
        //             }
        //           }
        //           TopoDS_Face face = facet;
        //           // if (face.Orientation()==TopAbs_REVERSED)
        //           //   face = TopoDS::Face(facet.Oriented(TopAbs_FORWARD));
        //           for (TopoDS_Iterator itw(face); itw.More(); itw.Next())
        //           {
        //             if (itw.Value().ShapeType() != TopAbs_WIRE)
        //             {
        //               continue;
        //             }
        //             TopoDS_Wire aWire = TopoDS::Wire(itw.Value());
        //             if (face.Orientation() == TopAbs_REVERSED)
        //             {
        //               face = TopoDS::Face(facet.Oriented(TopAbs_FORWARD));
        //             }
        //             occ::handle<ShapeExtend_WireData> aswd = new ShapeExtend_WireData(aWire, true, false);
        //             // SFW->Load(aWire);
        //             SFW->Load(aswd);
        //             SFW->FixReorder();
        //             int prev, next, index = 1;
        // 
        //             while (index <= SFW->WireData()->NbEdges() && SFW->NbEdges() > 1)
        //             {
        //               prev  = (index == 1) ? SFW->WireData()->NbEdges() : index - 1;
        //               next  = (index == SFW->WireData()->NbEdges()) ? 1 : index + 1;
        //               edge1 = SFW->WireData()->Edge(prev);
        //               edge2 = SFW->WireData()->Edge(index);
        //               edge3 = SFW->WireData()->Edge(next);
        // 
        //               // gka protection against joining seem edge
        //               if (edge2.IsSame(edge1) || edge2.IsSame(edge3))
        //               {
        //                 // if(BRep_Tool::IsClosed(edge2,face)) {
        //                 index++;
        //                 continue;
        //               }
        // 
        //               bool isSeam  = SFW->WireData()->IsSeam(index);
        //               bool isSeam1 = SFW->WireData()->IsSeam(prev);
        //               bool isSeam2 = SFW->WireData()->IsSeam(next);
        //               if (theSmallEdges.Contains(edge2))
        //               {
        //                 // Middle edge is small - choose a pair of edges to join
        //                 bool                    IsAnyJoin  = (edge1.IsSame(edge3));
        //                 bool                    take_next  = IsAnyJoin; // false;
        //                 bool                    isLimAngle = false;
        //                 occ::handle<Geom_Curve> C1, C2, C3;
        //                 double                  aux, last1, first2, last2, first3;
        //                 double                  Ang1 = 0., Ang2 = 0.;
        //                 if (SAE.Curve3d(edge1, C1, aux, last1) && SAE.Curve3d(edge2, C2, first2, last2)
        //                     && SAE.Curve3d(edge3, C3, first3, aux))
        //                 {
        //                   // Compare angles between edges
        //                   // double Ang1, Ang2;
        //                   gp_Vec Vec1, Vec2;
        //                   gp_Pnt P;
        //                   C1->D1(last1, P, Vec1);
        //                   C2->D1(first2, P, Vec2);
        //                   if (edge1.Orientation() == TopAbs_REVERSED)
        //                   {
        //                     Vec1.Reverse();
        //                   }
        //                   if (edge2.Orientation() == TopAbs_REVERSED)
        //                   {
        //                     Vec2.Reverse();
        //                   }
        //                   constexpr double tol2 = Precision::SquareConfusion();
        //                   if (Vec1.SquareMagnitude() < tol2 || Vec2.SquareMagnitude() < tol2)
        //                   {
        //                     Ang1 = M_PI / 2.;
        //                   }
        //                   else
        //                   {
        //                     Ang1 = std::abs(Vec1.Angle(Vec2));
        //                   }
        //                   C2->D1(last2, P, Vec1);
        //                   C3->D1(first3, P, Vec2);
        //                   if (edge2.Orientation() == TopAbs_REVERSED)
        //                   {
        //                     Vec1.Reverse();
        //                   }
        //                   if (edge3.Orientation() == TopAbs_REVERSED)
        //                   {
        //                     Vec2.Reverse();
        //                   }
        //                   if (Vec1.SquareMagnitude() < tol2 || Vec2.SquareMagnitude() < tol2)
        //                   {
        //                     Ang2 = M_PI / 2.;
        //                   }
        //                   else
        //                   {
        //                     Ang2 = std::abs(Vec1.Angle(Vec2));
        //                   }
        //                   // isLimAngle = (theLimitAngle != -1 && std::min(Ang1,Ang2) > theLimitAngle);
        //                   // take_next = (Ang2<Ang1);
        //                   // if (take_next) { edge1 = edge2; edge2 = edge3; }
        //                 }
        //                 // if(theLimitAngle != -1 && Ang1 > theLimitAngle && Ang2 >theLimitAngle) {
        //                 //   index++; continue;
        //                 // }
        // 
        //                 // Check if edges lay on the same faces
        //                 if (theMultyEdges.Contains(edge1) || theMultyEdges.Contains(edge2))
        //                 { //??????
        //                   index++;
        //                   continue;
        //                 }
        //                 NCollection_List<TopoDS_Shape> theList1, theList2, theList3;
        //                 if (theEdgeToFaces.IsBound(edge1))
        //                 {
        //                   theList1 = theEdgeToFaces(edge1);
        //                 }
        //                 if (theEdgeToFaces.IsBound(edge2))
        //                 {
        //                   theList2 = theEdgeToFaces(edge2);
        //                 }
        //                 if (theEdgeToFaces.IsBound(edge3))
        //                 {
        //                   theList3 = theEdgeToFaces(edge3);
        //                 }
        //                 bool same_set = false;
        // 
        //                 // gka protection against joining seem edges with other edges
        //                 bool same_set1 = (theList1.Extent() == theList2.Extent() &&
        //                                   // clang-format off
        //                                               ((!isSeam && !isSeam1)|| (isSeam && isSeam1))); //gka
        //                 // clang-format on
        //                 bool same_set2 = (theList3.Extent() == theList2.Extent()
        //                                   && ((!isSeam && !isSeam2) || (isSeam && isSeam2)));
        //                 NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> theSetOfFaces;
        //                 for (NCollection_List<TopoDS_Shape>::Iterator itf1(theList2); itf1.More();
        //                      itf1.Next())
        //                 {
        //                   theSetOfFaces.Add(itf1.Value());
        //                 }
        //                 if (same_set1)
        //                 {
        //                   // Add all faces of the first edge to the current set
        //                   for (NCollection_List<TopoDS_Shape>::Iterator itf2(theList1);
        //                        (itf2.More() && same_set1);
        //                        itf2.Next())
        //                   {
        //                     same_set1 = theSetOfFaces.Contains(itf2.Value());
        //                   }
        //                 }
        //                 if (same_set2)
        //                 {
        //                   // Add all faces of the first edge to the current set
        //                   for (NCollection_List<TopoDS_Shape>::Iterator itf2(theList3);
        //                        (itf2.More() && same_set2);
        //                        itf2.Next())
        //                   {
        //                     same_set2 = theSetOfFaces.Contains(itf2.Value());
        //                   }
        //                 }
        //                 if (same_set1 && same_set2)
        //                 {
        //                   same_set = true;
        //                   if (fabs(Ang2 - Ang1) > Precision::Angular())
        //                   {
        //                     take_next = (Ang2 < Ang1);
        //                   }
        //                   if (take_next)
        //                   {
        //                     edge1 = edge2;
        //                     edge2 = edge3;
        //                   }
        //                   isLimAngle = (aModLimitAngle && std::min(Ang1, Ang2) > aLimitAngle);
        //                 }
        //                 else if (same_set1 && !same_set2)
        //                 {
        //                   isLimAngle = (aModLimitAngle && Ang1 > aLimitAngle);
        //                   same_set   = true;
        //                 }
        //                 else if (!same_set1 && same_set2)
        //                 {
        //                   same_set   = true;
        //                   isLimAngle = (aModLimitAngle && Ang2 > aLimitAngle);
        //                   edge1      = edge2;
        //                   edge2      = edge3;
        //                   take_next  = true;
        //                 }
        //                 if (same_set && !isLimAngle)
        //                 {
        //                   // Merge current pair of edges
        //                   // gka protection against crossing seem on second face
        //                   bool isNeedJoin = true; // false;
        //                   for (NCollection_List<TopoDS_Shape>::Iterator aItF(theList2);
        //                        aItF.More() && isNeedJoin;
        //                        aItF.Next())
        //                   {
        //                     if (aItF.Value().IsSame(anExpf2.Current()))
        //                     {
        //                       continue;
        //                     }
        //                     TopoDS_Shape aF = Context()->Apply(aItF.Value());
        //                     // aF = aF.Oriented(TopAbs_FORWARD);
        //                     for (TopoDS_Iterator aIw(aF); aIw.More(); aIw.Next())
        //                     {
        //                       if (aIw.Value().ShapeType() != TopAbs_WIRE)
        //                       {
        //                         continue;
        //                       }
        //                       TopoDS_Wire                wt   = TopoDS::Wire(aIw.Value());
        //                       occ::handle<ShapeFix_Wire> SFW1 = new ShapeFix_Wire;
        //                       SFW1->Load(wt);
        //                       SFW1->FixReorder();
        //                       occ::handle<ShapeExtend_WireData> atmpswd = SFW1->WireData();
        //                       int                               ind1    = atmpswd->Index(edge1);
        //                       int                               ind2    = atmpswd->Index(edge2);
        //                       if (ind1 && ind2)
        //                       {
        //                         isNeedJoin =
        //                           ((ind1 - ind2) == 1 || (ind2 == atmpswd->NbEdges() && ind1 == 1));
        //                         break;
        //                       }
        //                     }
        //                   }
        //                   bool ReplaceFirst = true;
        //                   if (isNeedJoin)
        //                   {
        // 
        //                     NCollection_List<TopoDS_Shape> aListF;
        //                     for (NCollection_List<TopoDS_Shape>::Iterator aItlF(theList2); aItlF.More();
        //                          aItlF.Next())
        //                     {
        //                       TopoDS_Shape tmpF = Context()->Apply(aItlF.Value());
        //                       aListF.Append(tmpF);
        //                     }
        //                     ReplaceFirst = JoinEdges(edge1, edge2, edge3, aListF);
        //                   }
        //                   else
        //                   {
        //                     edge3 = TopoDS_Edge();
        //                   }
        //                   if (edge3.IsNull())
        //                   {
        //                     index++;
        //                     myStatusSmallEdges |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL1);
        //                   }
        //                   else
        //                   {
        //                     // Record vertex replacements in the map
        //                     TopoDS_Vertex oldV1 = SAE.FirstVertex(edge3), oldV2 = SAE.LastVertex(edge3);
        //                     if (!theNewVertices.IsBound(oldV1))
        //                     // smh#8
        //                     {
        //                       TopoDS_Shape emptyCopiedV1 = oldV1.EmptyCopied();
        //                       theNewVertices.Bind(oldV1, TopoDS::Vertex(emptyCopiedV1));
        //                     }
        //                     if (!oldV1.IsSame(oldV2))
        //                     {
        //                       if (!theNewVertices.IsBound(oldV2))
        //                       // smh#8
        //                       {
        //                         TopoDS_Shape emptyCopiedV2 = oldV2.EmptyCopied();
        //                         theNewVertices.Bind(oldV2, TopoDS::Vertex(emptyCopiedV2));
        //                       }
        //                     }
        // 
        //                     // To keep NM vertices belonging initial edges
        //                     TopoDS_Iterator aItv(edge1, false);
        //                     for (; aItv.More(); aItv.Next())
        //                     {
        //                       if (aItv.Value().Orientation() == TopAbs_INTERNAL
        //                           || aItv.Value().Orientation() == TopAbs_EXTERNAL)
        //                       {
        //                         TopoDS_Vertex aOldV = TopoDS::Vertex(aItv.Value());
        //                         TopoDS_Vertex anewV =
        //                           ShapeAnalysis_TransferParametersProj::CopyNMVertex(aOldV, edge3, edge1);
        //                         BRep_Builder aB;
        //                         aB.Add(edge3, anewV);
        //                         Context()->Replace(aOldV, anewV);
        //                       }
        //                     }
        // 
        //                     for (aItv.Initialize(edge2, false); aItv.More(); aItv.Next())
        //                     {
        //                       if (aItv.Value().Orientation() == TopAbs_INTERNAL
        //                           || aItv.Value().Orientation() == TopAbs_EXTERNAL)
        //                       {
        //                         BRep_Builder  aB;
        //                         TopoDS_Vertex aOldV = TopoDS::Vertex(aItv.Value());
        //                         TopoDS_Vertex anewV =
        //                           ShapeAnalysis_TransferParametersProj::CopyNMVertex(aOldV, edge3, edge2);
        //                         aB.Add(edge3, anewV);
        //                         Context()->Replace(aOldV, anewV);
        //                       }
        //                     }
        // 
        //                     // Check for small resulting edge
        //                     bool               newsmall = false;
        //                     ShapeAnalysis_Wire SAW;
        //                     SAW.Init(SFW->WireData(), face, Precision());
        //                     // Make changes in WireData and Context
        //                     if (ReplaceFirst)
        //                     {
        //                       Context()->Replace(edge1, edge3);
        //                       Context()->Remove(edge2);
        //                       SendWarning(edge2, Message_Msg("FixWireframe.FixSmallEdges.MSG0"));
        //                     }
        //                     else
        //                     {
        //                       Context()->Replace(edge2, edge3);
        //                       Context()->Remove(edge1);
        //                       SendWarning(edge1, Message_Msg("FixWireframe.FixSmallEdges.MSG0"));
        //                     }
        //                     if (take_next)
        //                     {
        //                       SFW->WireData()->Set(edge3, next);
        //                       newsmall = SAW.CheckSmall(next, Precision());
        //                     }
        //                     else
        //                     {
        //                       SFW->WireData()->Set(edge3, prev);
        //                       newsmall = SAW.CheckSmall(prev, Precision());
        //                     }
        //                     SFW->WireData()->Remove(index);
        //                     // Process changes in maps
        //                     NCollection_List<TopoDS_Shape> theList;
        //                     theList.Append(theList2);
        //                     theEdgeToFaces.UnBind(edge1);
        //                     theEdgeToFaces.UnBind(edge2);
        //                     theEdgeToFaces.Bind(edge3, theList);
        //                     if (theSmallEdges.Contains(edge1))
        //                     {
        //                       theSmallEdges.Remove(edge1);
        //                     }
        //                     if (theSmallEdges.Contains(edge2))
        //                     {
        //                       theSmallEdges.Remove(edge2);
        //                     }
        //                     if (newsmall)
        //                     {
        //                       theSmallEdges.Add(edge3);
        //                     }
        //                     for (NCollection_List<TopoDS_Shape>::Iterator itlf(theList); itlf.More();
        //                          itlf.Next())
        //                     {
        //                       TopoDS_Shape curface = itlf.Value();
        //                       if (theFaceWithSmall.IsBound(curface))
        //                       {
        //                         NCollection_List<TopoDS_Shape>& theEdges = theFaceWithSmall(curface);
        let _ = self;
    }

}
