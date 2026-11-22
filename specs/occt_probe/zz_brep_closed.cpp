#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <TopoDS_Iterator.hxx>
#include <cstdio>

static int meshCount(TopoDS_Shape s, const char* tag) {
  BRepTools::Clean(s);
  BRepMesh_IncrementalMesh mesher(s, 1.0, false, 0.5, false);
  int withTri=0,noTri=0,tris=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) ++noTri; else { ++withTri; tris += tri->NbTriangles(); }
  }
  std::printf("%s with_tri=%d no_tri=%d tris=%d status=%d\n",
    tag, withTri, noTri, tris, (int)mesher.GetStatusFlags());
  return tris;
}

static void forceClosedFlags(TopoDS_Shape& s) {
  for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) {
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    TopoDS_Vertex v1, v2; TopExp::Vertices(e, v1, v2);
    if (!v1.IsNull() && !v2.IsNull() && v1.IsSame(v2)) {
      e.Closed(Standard_True);
    }
  }
  for (TopExp_Explorer ex(s, TopAbs_WIRE); ex.More(); ex.Next()) {
    TopoDS_Wire w = TopoDS::Wire(ex.Current());
    w.Closed(Standard_True);
  }
  // clear Free on solid/shell like ShapeSet does for contained shapes
  for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) {
    TopoDS_Shape so = ex.Current(); so.Free(Standard_False);
  }
}

int main() {
  TopoDS_Shape our; BRep_Builder b; BRepTools::Read(our, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  meshCount(our, "OUR-raw");

  TopoDS_Shape a = our;
  // only force edge Closed where endpoints same
  int n=0;
  for (TopExp_Explorer ex(a, TopAbs_EDGE); ex.More(); ex.Next()) {
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    TopoDS_Vertex v1, v2; TopExp::Vertices(e, v1, v2);
    if (!v1.IsNull() && !v2.IsNull() && v1.IsSame(v2) && !e.Closed()) {
      e.Closed(Standard_True); ++n;
    }
  }
  std::printf("forced edge Closed on %d edges\n", n);
  meshCount(a, "OUR-edgeClosed");

  TopoDS_Shape c = our;
  int nw=0;
  for (TopExp_Explorer ex(c, TopAbs_WIRE); ex.More(); ex.Next()) {
    TopoDS_Wire w = TopoDS::Wire(ex.Current());
    if (!w.Closed()) { w.Closed(Standard_True); ++nw; }
  }
  std::printf("forced wire Closed on %d wires\n", nw);
  meshCount(c, "OUR-wireClosed");

  TopoDS_Shape d = our;
  forceClosedFlags(d);
  meshCount(d, "OUR-forceAll");

  // OCC baseline
  TopoDS_Shape occ; BRepTools::Read(occ, "D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", b);
  meshCount(occ, "OCC-raw");
  return 0;
}
