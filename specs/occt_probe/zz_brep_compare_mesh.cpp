#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static int mapCount(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  ShapeMap m; TopExp::MapShapes(s, t, m); return m.Extent();
}

static void meshReport(const TopoDS_Shape& shape, const char* tag, double defl, double ang) {
  // Clear any old triangulation
  BRepTools::Clean(const_cast<TopoDS_Shape&>(shape));
  BRepMesh_IncrementalMesh mesher(shape, defl, false, ang);
  int nodes=0,tris=0,withTri=0,noTri=0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) { ++noTri; continue; }
    ++withTri; nodes += tri->NbNodes(); tris += tri->NbTriangles();
  }
  std::printf("%s F=%d E=%d with_tri=%d no_tri=%d nodes=%d tris=%d\n",
    tag, mapCount(shape,TopAbs_FACE), mapCount(shape,TopAbs_EDGE), withTri, noTri, nodes, tris);
  std::fflush(stdout);
}

static int countTokenLines(const char* path, const char* tok) {
  std::ifstream in(path); std::string line; int n=0;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line == tok) ++n;
  }
  return n;
}

int main(int argc, char** argv) {
  const char* step = (argc > 1) ? argv[1] : "D:/source/repos/dogs/data/occ/TDB.stp";
  const char* ourBrep = (argc > 2) ? argv[2] : "D:/source/repos/dogs/data/output/occ/TDB.brep";
  const char* occBrep = "D:/source/repos/dogs/data/output/occ/TDB_occ_write.brep";
  const double defl = 1.0;
  const double ang = 0.5;

  STEPControl_Reader r;
  if (r.ReadFile(step) != IFSelect_RetDone) { std::fprintf(stderr,"step fail\n"); return 1; }
  r.TransferRoots();
  TopoDS_Shape shape = r.OneShape();
  std::printf("STEP map F=%d E=%d So=%d\n", mapCount(shape,TopAbs_FACE), mapCount(shape,TopAbs_EDGE), mapCount(shape,TopAbs_SOLID));
  meshReport(shape, "STEP", defl, ang);

  if (!BRepTools::Write(shape, occBrep)) { std::fprintf(stderr,"occ write fail\n"); return 1; }
  std::printf("OCC-write Ed_lines=%d Fa_lines=%d\n", countTokenLines(occBrep,"Ed"), countTokenLines(occBrep,"Fa"));
  std::printf("OUR-write Ed_lines=%d Fa_lines=%d\n", countTokenLines(ourBrep,"Ed"), countTokenLines(ourBrep,"Fa"));

  TopoDS_Shape occRead; BRep_Builder b1; BRepTools::Read(occRead, occBrep, b1);
  meshReport(occRead, "OCC-brep-roundtrip", defl, ang);

  TopoDS_Shape ourRead; BRep_Builder b2; BRepTools::Read(ourRead, ourBrep, b2);
  std::printf("OUR-read map F=%d E=%d So=%d null=%d\n",
    mapCount(ourRead,TopAbs_FACE), mapCount(ourRead,TopAbs_EDGE), mapCount(ourRead,TopAbs_SOLID), ourRead.IsNull());
  meshReport(ourRead, "OUR-brep", defl, ang);
  return 0;
}
