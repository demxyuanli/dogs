#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopExp.hxx>
#include <cstdio>
#include <cstdlib>

static int mapCount(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  TopTools_IndexedMapOfShape m; TopExp::MapShapes(s, t, m); return m.Extent();
}
static void meshOne(const TopoDS_Shape& shape, const char* tag, double defl, double ang) {
  BRepMesh_IncrementalMesh mesher(shape, defl, Standard_False, ang, Standard_True);
  int nodes=0,tris=0,withTri=0,noTri=0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) { ++noTri; continue; }
    ++withTri; nodes += tri->NbNodes(); tris += tri->NbTriangles();
  }
  std::printf("%s mapF=%d mapE=%d with_tri=%d no_tri=%d nodes=%d tris=%d\n",
    tag, mapCount(shape,TopAbs_FACE), mapCount(shape,TopAbs_EDGE), withTri, noTri, nodes, tris);
}
int main(int argc, char** argv) {
  if (argc < 2) return 2;
  const double defl = (argc > 2) ? std::atof(argv[2]) : 1.0;
  const double ang  = (argc > 3) ? std::atof(argv[3]) : 0.5;
  TopoDS_Shape shape; BRep_Builder b; BRepTools::Read(shape, argv[1], b);
  if (shape.IsNull()) { std::fprintf(stderr,"read fail\n"); return 1; }
  std::printf("brep solid=%d shell=%d mapF=%d mapE=%d explE=%d\n",
    mapCount(shape,TopAbs_SOLID), mapCount(shape,TopAbs_SHELL),
    mapCount(shape,TopAbs_FACE), mapCount(shape,TopAbs_EDGE),
    mapCount(shape,TopAbs_EDGE));
  meshOne(shape, "brep-plain", defl, ang);
  ShapeFix_Shape fix(shape); fix.Perform();
  meshOne(fix.Shape(), "brep-fix", defl, ang);
  return 0;
}
