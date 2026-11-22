#include <BRepCheck_Analyzer.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <BRepLib.hxx>
#include <cstdio>

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static void analyze(const char* path, const char* tag) {
  TopoDS_Shape shape; BRep_Builder b; BRepTools::Read(shape, path, b);
  BRepCheck_Analyzer ana(shape, true);
  int badF=0, badE=0, badW=0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    if (!ana.IsValid(ex.Current())) ++badF;
  }
  for (TopExp_Explorer ex(shape, TopAbs_EDGE); ex.More(); ex.Next()) {
    if (!ana.IsValid(ex.Current())) ++badE;
  }
  for (TopExp_Explorer ex(shape, TopAbs_WIRE); ex.More(); ex.Next()) {
    if (!ana.IsValid(ex.Current())) ++badW;
  }
  std::printf("%s IsValid(shape)=%d badF=%d badE=%d badW=%d\n",
    tag, (int)ana.IsValid(), badF, badE, badW);

  // SameParameter / SameRange / Closed counts
  int sp0=0,sr0=0,cl0=0,deg=0, nE=0;
  for (TopExp_Explorer ex(shape, TopAbs_EDGE); ex.More(); ex.Next()) {
    ++nE;
    const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
    if (!BRep_Tool::SameParameter(e)) ++sp0;
    if (!BRep_Tool::SameRange(e)) ++sr0;
    if (e.Closed()) ++cl0;
    if (BRep_Tool::Degenerated(e)) ++deg;
  }
  std::printf("%s edges=%d !SameParam=%d !SameRange=%d ClosedFlag=%d Degenerated=%d\n",
    tag, nE, sp0, sr0, cl0, deg);

  // Mesh first face alone
  TopExp_Explorer fx(shape, TopAbs_FACE);
  if (fx.More()) {
    TopoDS_Face f = TopoDS::Face(fx.Current());
    BRepTools::Clean(f);
    BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5);
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(f, loc);
    std::printf("%s firstFace alone tris=%d\n", tag, tri.IsNull()?0:tri->NbTriangles());
  }

  // Try BRepLib::EnsureSameParameter then mesh whole
  TopoDS_Shape s2 = shape;
  BRepLib::SameParameter(s2, 1e-7, true);
  BRepTools::Clean(s2);
  BRepMesh_IncrementalMesh m2(s2, 1.0, false, 0.5);
  int withTri=0,noTri=0,tris=0;
  for (TopExp_Explorer ex(s2, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) ++noTri; else { ++withTri; tris += tri->NbTriangles(); }
  }
  std::printf("%s after SameParameter with_tri=%d no_tri=%d tris=%d\n", tag, withTri, noTri, tris);
  fflush(stdout);
}

int main() {
  analyze("D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", "OCC");
  analyze("D:/source/repos/dogs/data/output/occ/TDB.brep", "OUR");
  return 0;
}
