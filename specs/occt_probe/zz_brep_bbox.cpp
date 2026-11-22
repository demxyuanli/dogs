#include <BRepBndLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <IMeshTools_Parameters.hxx>
#include <cstdio>

static void boxOf(const TopoDS_Shape& s, const char* tag) {
  Bnd_Box box; BRepBndLib::Add(s, box, false);
  Standard_Real a,b,c,d,e,f; box.Get(a,b,c,d,e,f);
  std::printf("%s bbox void=%d whole=%d gap=%g (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f)\n",
    tag, (int)box.IsVoid(), (int)box.IsWhole(), box.GetGap(), a,b,c,d,e,f);
}
static void meshAbs(TopoDS_Shape s, const char* tag, double defl) {
  BRepTools::Clean(s);
  IMeshTools_Parameters p;
  p.Deflection = defl;
  p.Angle = 0.5;
  p.Relative = Standard_False;
  p.InParallel = Standard_False;
  BRepMesh_IncrementalMesh mesher(s, p);
  int withTri=0,noTri=0,tris=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull()) ++noTri; else { ++withTri; tris += tri->NbTriangles(); }
  }
  std::printf("%s absMesh with_tri=%d no_tri=%d tris=%d status=%d\n",
    tag, withTri, noTri, tris, (int)mesher.GetStatusFlags());
}
static void flags(const TopoDS_Shape& s, const char* tag) {
  int fClosed=0,fFree=0,nF=0, wClosed=0,nW=0, shClosed=0,nSh=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    ++nF; if (ex.Current().Closed()) ++fClosed; if (ex.Current().Free()) ++fFree;
  }
  for (TopExp_Explorer ex(s, TopAbs_WIRE); ex.More(); ex.Next()) {
    ++nW; if (ex.Current().Closed()) ++wClosed;
  }
  for (TopExp_Explorer ex(s, TopAbs_SHELL); ex.More(); ex.Next()) {
    ++nSh; if (ex.Current().Closed()) ++shClosed;
    std::printf("%s shell Closed=%d Free=%d Orientable=%d\n",
      tag, (int)ex.Current().Closed(), (int)ex.Current().Free(), (int)ex.Current().Orientable());
  }
  for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) {
    std::printf("%s solid Closed=%d Free=%d\n",
      tag, (int)ex.Current().Closed(), (int)ex.Current().Free());
  }
  std::printf("%s faceClosed=%d/%d faceFree=%d wireClosed=%d/%d shellClosed=%d/%d\n",
    tag, fClosed,nF,fFree,wClosed,nW,shClosed,nSh);
}
static void run(const char* path, const char* tag) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, path, b);
  boxOf(s, tag);
  flags(s, tag);
  meshAbs(s, tag, 1.0);
}
int main() {
  run("D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", "OCC");
  run("D:/source/repos/dogs/data/output/occ/TDB.brep", "OUR");
  return 0;
}
