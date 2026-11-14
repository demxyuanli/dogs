use super::ShapeFixWireframe;

impl ShapeFixWireframe {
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
