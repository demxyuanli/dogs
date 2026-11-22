#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <cstdio>

static const char* stype(GeomAbs_SurfaceType t) {
  switch(t){
    case GeomAbs_Plane: return "Plane";
    case GeomAbs_Cylinder: return "Cylinder";
    case GeomAbs_Cone: return "Cone";
    case GeomAbs_Sphere: return "Sphere";
    case GeomAbs_Torus: return "Torus";
    case GeomAbs_BezierSurface: return "Bezier";
    case GeomAbs_BSplineSurface: return "BSpline";
    case GeomAbs_SurfaceOfRevolution: return "Rev";
    case GeomAbs_SurfaceOfExtrusion: return "Extr";
    case GeomAbs_OffsetSurface: return "Offset";
    default: return "Other";
  }
}

static void perFace(const char* path, const char* tag) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, path, b);
  int ok=0, fail=0;
  int failBy[16]={0}; const char* names[16]={};
  int ni=0;
  auto idx=[&](const char* n)->int{
    for(int i=0;i<ni;++i) if(names[i]==n || (names[i] && n && strcmp(names[i],n)==0)) return i;
    names[ni]=n; return ni++;
  };
  int fi=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    ++fi;
    TopoDS_Face f = TopoDS::Face(ex.Current());
    BRepTools::Clean(f);
    BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5, false);
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(f, loc);
    BRepAdaptor_Surface ads(f, false);
    const char* tn = stype(ads.GetType());
    if (tri.IsNull() || tri->NbTriangles()==0) {
      ++fail; failBy[idx(tn)]++;
      if (fail <= 8) {
        Standard_Real u1,u2,v1,v2; BRepTools::UVBounds(f,u1,u2,v1,v2);
        std::printf("%s fail f%d %s uv=[%.4f,%.4f]x[%.4f,%.4f] status=%d\n",
          tag, fi, tn, u1,u2,v1,v2, (int)m.GetStatusFlags());
      }
    } else {
      ++ok;
    }
  }
  std::printf("%s perFace ok=%d fail=%d\n", tag, ok, fail);
  for (int i=0;i<ni;++i) std::printf("  fail %s: %d\n", names[i], failBy[i]);
  fflush(stdout);
}
int main() {
  perFace("D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", "OCC");
  perFace("D:/source/repos/dogs/data/output/occ/TDB.brep", "OUR");
  // whole-shape again with relative true/false explicit
  TopoDS_Shape our; BRep_Builder b; BRepTools::Read(our, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  {
    BRepTools::Clean(our);
    // mesh each face into the shape (like viewer might)
    int tris=0, with=0;
    for (TopExp_Explorer ex(our, TopAbs_FACE); ex.More(); ex.Next()) {
      TopoDS_Face f = TopoDS::Face(ex.Current());
      BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5, false);
      TopLoc_Location loc;
      const auto& tri = BRep_Tool::Triangulation(f, loc);
      if (!tri.IsNull()) { ++with; tris += tri->NbTriangles(); }
    }
    std::printf("OUR face-loop mesh with=%d tris=%d\n", with, tris);
  }
  return 0;
}
