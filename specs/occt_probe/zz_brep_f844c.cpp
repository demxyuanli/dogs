#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_ListOfCurveRepresentation.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <Geom_Surface.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static void dumpEdgeReps(const TopoDS_Edge& e, const TopoDS_Face& f, int ei) {
  printf("edge#%d\n", ei);
  Handle(BRep_TEdge) TE = Handle(BRep_TEdge)::DownCast(e.TShape());
  const BRep_ListOfCurveRepresentation& lcr = TE->Curves();
  int ri=0;
  for (BRep_ListIteratorOfListOfCurveRepresentation it(lcr); it.More(); it.Next(), ++ri) {
    const Handle(BRep_CurveRepresentation)& cr = it.Value();
    printf("  rep%d is3D=%d isPCurve=%d isReg=%d isPoly3d=%d isPolyOnTri=%d\n",
      ri, (int)cr->IsCurve3D(), (int)cr->IsCurveOnSurface(), (int)cr->IsRegularity(),
      (int)cr->IsPolygon3D(), (int)cr->IsPolygonOnTriangulation());
    if (cr->IsCurveOnSurface()) {
      try {
        Handle(Geom_Surface) s = cr->Surface();
        printf("    pcurve surf=%s\n", s.IsNull()?"null":s->DynamicType()->Name());
      } catch (...) { printf("    pcurve surf EX\n"); }
    }
  }
  Standard_Real a=0,b=0;
  try {
    Handle(Geom2d_Curve) c2 = BRep_Tool::CurveOnSurface(e, f, a, b);
    printf("  CurveOnSurface ok null=%d range=[%g,%g]\n", (int)c2.IsNull(), a, b);
  } catch (const Standard_Failure& ex) {
    printf("  CurveOnSurface EX: %s\n", ex.GetMessageString());
  } catch (...) {
    printf("  CurveOnSurface EX unknown\n");
  }
  fflush(stdout);
}

int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  TopoDS_Face f = TopoDS::Face(faces.FindKey(844));
  int ei=0;
  for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next(), ++ei)
    dumpEdgeReps(TopoDS::Edge(ex.Current()), f, ei);

  // Locate this face's Fa record-ish: bbox of vertices
  for (TopExp_Explorer ex(f, TopAbs_VERTEX); ex.More(); ex.Next()) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()));
    printf("vtx (%.6f,%.6f,%.6f)\n", p.X(), p.Y(), p.Z());
  }
  return 0;
}
