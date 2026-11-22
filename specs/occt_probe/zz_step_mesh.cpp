#include <BRepMesh_IncrementalMesh.hxx>
#include <BRep_Tool.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <ShapeFix_Shape.hxx>
#include <cstdio>
#include <cstdlib>

static int countOf(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  int n = 0; for (TopExp_Explorer ex(s, t); ex.More(); ex.Next()) ++n; return n;
}
static void meshOne(const TopoDS_Shape& shape, const char* tag, double defl, double ang) {
  BRepMesh_IncrementalMesh mesher(shape, defl, false, ang);
  int nodes=0,tris=0,withTri=0,noTri=0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) { ++noTri; continue; }
    ++withTri; nodes += tri->NbNodes(); tris += tri->NbTriangles();
  }
  std::printf("%s faces=%d with_tri=%d no_tri=%d nodes=%d tris=%d\n", tag, countOf(shape,TopAbs_FACE), withTri, noTri, nodes, tris);
}
int main(int argc, char** argv) {
  if (argc < 2) return 2;
  const double defl = (argc > 2) ? std::atof(argv[2]) : 1.0;
  const double ang  = (argc > 3) ? std::atof(argv[3]) : 0.5;
  STEPControl_Reader r;
  if (r.ReadFile(argv[1]) != IFSelect_RetDone) { std::fprintf(stderr,"step read fail\n"); return 1; }
  r.TransferRoots();
  TopoDS_Shape shape = r.OneShape();
  std::printf("step solid=%d shell=%d face=%d edge=%d\n", countOf(shape,TopAbs_SOLID), countOf(shape,TopAbs_SHELL), countOf(shape,TopAbs_FACE), countOf(shape,TopAbs_EDGE));
  meshOne(shape, "step-plain", defl, ang);
  ShapeFix_Shape fix(shape); fix.Perform();
  meshOne(fix.Shape(), "step-fix", defl, ang);
  return 0;
}
