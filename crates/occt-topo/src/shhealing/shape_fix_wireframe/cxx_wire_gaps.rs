use super::ShapeFixWireframe;

impl ShapeFixWireframe {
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
}
