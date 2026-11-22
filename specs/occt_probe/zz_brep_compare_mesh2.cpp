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
#include <fstream>
#include <string>

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
static int mapCount(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  ShapeMap m; TopExp::MapShapes(s, t, m); return m.Extent();
}
static void meshReport(TopoDS_Shape shape, const char* tag) {
  BRepTools::Clean(shape);
  BRepMesh_IncrementalMesh mesher(shape, 1.0, false, 0.5);
  int nodes=0,tris=0,withTri=0,noTri=0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) { ++noTri; continue; }
    ++withTri; nodes += tri->NbNodes(); tris += tri->NbTriangles();
  }
  std::printf("%s F=%d E=%d with_tri=%d no_tri=%d nodes=%d tris=%d\n",
    tag, mapCount(shape,TopAbs_FACE), mapCount(shape,TopAbs_EDGE), withTri, noTri, nodes, tris);
  fflush(stdout);
}
static int countTok(const char* path, const char* tok) {
  std::ifstream in(path); std::string line; int n=0;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line == tok) ++n;
  }
  return n;
}
int main() {
  const char* step = "D:/source/repos/dogs/data/occ/TDB.stp";
  const char* occBrep = "D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep";
  const char* ourBrep = "D:/source/repos/dogs/data/output/occ/TDB.brep";
  STEPControl_Reader r;
  if (r.ReadFile(step) != IFSelect_RetDone) return 1;
  r.TransferRoots();
  TopoDS_Shape shape = r.OneShape();
  BRepTools::Clean(shape); // ensure no tris before write
  BRepTools::Write(shape, occBrep);
  std::printf("OCC-clean PolyOnTri=%d Tri=%d Ed=%d\n",
    countTok(occBrep,"?") /*placeholder*/, countTok(occBrep,"Fa"), countTok(occBrep,"Ed"));
  // print section headers
  {
    std::ifstream in(occBrep); std::string line;
    while (std::getline(in, line)) {
      if (line.rfind("PolygonOnTriangulations",0)==0 || line.rfind("Triangulations",0)==0 ||
          line.rfind("Curve2ds",0)==0 || line.rfind("Curves ",0)==0 || line.rfind("Surfaces",0)==0)
        std::printf("OCC sec: %s\n", line.c_str());
    }
  }
  TopoDS_Shape occRead; BRep_Builder b1; BRepTools::Read(occRead, occBrep, b1);
  meshReport(occRead, "OCC-clean-brep");
  TopoDS_Shape ourRead; BRep_Builder b2; BRepTools::Read(ourRead, ourBrep, b2);
  meshReport(ourRead, "OUR-brep");

  // Diff first 5 edges' representation lines (between Ed header and flag bits)
  auto dumpEds = [](const char* path, const char* tag) {
    std::ifstream in(path); std::string line; int c=0;
    while (std::getline(in, line) && c<5) {
      if (!line.empty() && line.back()=='\r') line.pop_back();
      if (line != "Ed") continue;
      ++c;
      std::printf("%s Ed#%d\n", tag, c);
      for (int i=0;i<8;++i) {
        if (!std::getline(in, line)) break;
        if (!line.empty() && line.back()=='\r') line.pop_back();
        std::printf("  %s\n", line.c_str());
        if (line == "0" || (line.size()==7 && line.find_first_not_of("01")==std::string::npos)) {
          // may be flags; keep going a bit
        }
      }
    }
  };
  dumpEds(occBrep, "OCC");
  dumpEds(ourBrep, "OUR");
  return 0;
}
