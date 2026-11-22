#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TEdge.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Curve.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  TopoDS_Face f = TopoDS::Face(faces.FindKey(844));
  int ei=0;
  for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next(), ++ei) {
    if (ei != 2) continue;
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    Standard_Real f3,l3; Handle(Geom_Curve) c3 = BRep_Tool::Curve(e,f3,l3);
    printf("3d range=[%.17g,%.17g] null=%d\n", f3,l3,(int)c3.IsNull());
    Handle(BRep_TEdge) TE = Handle(BRep_TEdge)::DownCast(e.TShape());
    for (auto it = TE->Curves().begin(); it != TE->Curves().end(); ++it) {
      auto& cr = *it;
      if (!cr->IsCurveOnSurface()) continue;
      Handle(Geom2d_Curve) c2 = cr->PCurve();
      // BRep_GCurve has First/Last
      // Use CurveOnSurface with face of the pcurve's surface? 
      printf("pcurve surf=%s c2null=%d c2dom=[%.17g,%.17g]\n",
        cr->Surface()->DynamicType()->Name(),
        (int)c2.IsNull(),
        c2.IsNull()?0:c2->FirstParameter(),
        c2.IsNull()?0:c2->LastParameter());
      // edge range on this representation via BRep_Tool::CurveOnSurface(e, surf, loc, f,l)
      TopLoc_Location loc;
      Standard_Real a,bb;
      Handle(Geom2d_Curve) c2b = BRep_Tool::CurveOnSurface(e, cr->Surface(), loc, a, bb);
      printf("stored range on that surf=[%.17g,%.17g] c2bnull=%d\n", a, bb, (int)c2b.IsNull());
      if (!c2.IsNull()) {
        printf("range outside domain: first_lt=%d last_gt=%d first_gt_last=%d\n",
          (int)(a < c2->FirstParameter()-1e-12),
          (int)(bb > c2->LastParameter()+1e-12),
          (int)(a > bb));
      }
    }
  }
  // OCC counterpart e2
  TopoDS_Shape occ; BRepTools::Read(occ, "D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", b);
  FaceMap of; TopExp::MapShapes(occ, TopAbs_FACE, of);
  TopoDS_Face of844 = TopoDS::Face(of.FindKey(844));
  ei=0;
  for (TopExp_Explorer ex(of844, TopAbs_EDGE); ex.More(); ex.Next(), ++ei) {
    if (ei != 2) continue;
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    Handle(BRep_TEdge) TE = Handle(BRep_TEdge)::DownCast(e.TShape());
    for (auto it = TE->Curves().begin(); it != TE->Curves().end(); ++it) {
      auto& cr = *it;
      if (!cr->IsCurveOnSurface()) continue;
      Handle(Geom2d_Curve) c2 = cr->PCurve();
      TopLoc_Location loc; Standard_Real a,bb;
      BRep_Tool::CurveOnSurface(e, cr->Surface(), loc, a, bb);
      printf("OCC e2 pcurve surf=%s range=[%.17g,%.17g] c2dom=[%.17g,%.17g]\n",
        cr->Surface()->DynamicType()->Name(), a, bb,
        c2->FirstParameter(), c2->LastParameter());
    }
  }
}
