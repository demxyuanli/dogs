#include <BRepLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <cstdio>
int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  BRepLib::SameParameter(s, 1e-7, true);
  BRepTools::Clean(s);
  BRepMesh_IncrementalMesh m(s, 1.0, false, 0.5, false);
  int with=0, tris=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc; auto& t=BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (!t.IsNull()) { ++with; tris += t->NbTriangles(); }
  }
  printf("after SameParameter only: with=%d tris=%d status=%d\n", with, tris, (int)m.GetStatusFlags());
}
