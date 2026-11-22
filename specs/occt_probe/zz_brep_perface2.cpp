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
#include <Bnd_Box2d.hxx>
#include <cstdio>

static void perFace(const char* path, const char* tag) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, path, b);
  int ok=0, fail=0, fi=0;
  int plane=0,cyl=0,cone=0,other=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    ++fi;
    TopoDS_Face f = TopoDS::Face(ex.Current());
    BRepTools::Clean(f);
    BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5, false);
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(f, loc);
    const bool good = !tri.IsNull() && tri->NbTriangles() > 0;
    if (good) ++ok; else ++fail;
    if (!good && fail <= 15) {
      try {
        BRepAdaptor_Surface ads(f, false);
        int ty = (int)ads.GetType();
        Standard_Real u1=0,u2=0,v1=0,v2=0;
        BRepTools::UVBounds(f,u1,u2,v1,v2);
        std::printf("%s fail#%d f=%d ty=%d status=%d uvOK=%d\n",
          tag, fail, fi, ty, (int)m.GetStatusFlags(),
          (u1==u1 && u2==u2 && v1==v1 && v2==v2 && fabs(u1)<1e100 && fabs(u2)<1e100) ? 1 : 0);
      } catch (...) {
        std::printf("%s fail#%d f=%d EXCEPTION\n", tag, fail, fi);
      }
      fflush(stdout);
    }
    if (fi % 200 == 0) { std::printf("%s progress f=%d ok=%d fail=%d\n", tag, fi, ok, fail); fflush(stdout); }
  }
  std::printf("%s DONE ok=%d fail=%d faces=%d\n", tag, ok, fail, fi);
  fflush(stdout);
}
int main() {
  perFace("D:/source/repos/dogs/data/output/occ/TDB.brep", "OUR");
  return 0;
}
