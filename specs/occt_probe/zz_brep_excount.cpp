#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  int nEx=0, nNull=0;
  for (int i=1;i<=faces.Extent();++i) {
    TopoDS_Face f = TopoDS::Face(faces.FindKey(i));
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      Standard_Real a,bb; 
      try {
        auto c2 = BRep_Tool::CurveOnSurface(e,f,a,bb);
        if (c2.IsNull()) { ++nNull; printf("null f=%d\n", i); }
      } catch (const Standard_Failure& exn) {
        ++nEx;
        printf("EX f=%d: %s\n", i, exn.GetMessageString());
      }
    }
  }
  printf("total CurveOnSurface EX=%d null=%d\n", nEx, nNull);
}
