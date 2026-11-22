#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;
static const char* st(int t) {
  switch(t){
    case 0: return "Plane"; case 1: return "Cylinder"; case 2: return "Cone";
    case 3: return "Sphere"; case 4: return "Torus"; case 6: return "BSpline";
    default: return "Other";
  }
}
static int meshFace(TopoDS_Face f) {
  BRepTools::Clean(f);
  BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5, false);
  TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(f, loc);
  return t.IsNull() ? 0 : t->NbTriangles();
}
static void dumpFace(TopoDS_Face f, const char* tag) {
  printf("=== %s ===\n", tag); fflush(stdout);
  Handle(Geom_Surface) surf = BRep_Tool::Surface(f);
  printf("hasSurf=%d\n", (int)!surf.IsNull()); fflush(stdout);
  if (!surf.IsNull()) {
    printf("surfDynType=%s\n", surf->DynamicType()->Name()); fflush(stdout);
  }
  int wi=0, nE=0;
  for (TopExp_Explorer wx(f, TopAbs_WIRE); wx.More(); wx.Next(), ++wi) {
    TopoDS_Wire w = TopoDS::Wire(wx.Current());
    printf("wire%d closed=%d\n", wi, (int)w.Closed()); fflush(stdout);
    for (TopExp_Explorer ex(w, TopAbs_EDGE); ex.More(); ex.Next(), ++nE) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      Standard_Real a=0,b=0;
      Handle(Geom_Curve) c3 = BRep_Tool::Curve(e, a, b);
      Handle(Geom2d_Curve) c2;
      try { c2 = BRep_Tool::CurveOnSurface(e, f, a, b); }
      catch (...) { printf("  e CurveOnSurface EX\n"); fflush(stdout); continue; }
      printf("  e deg=%d sp=%d sr=%d c3=%d c2=%d\n",
        (int)BRep_Tool::Degenerated(e), (int)BRep_Tool::SameParameter(e),
        (int)BRep_Tool::SameRange(e), (int)!c3.IsNull(), (int)!c2.IsNull());
      fflush(stdout);
    }
  }
  printf("nW=%d nE=%d valid=%d\n", wi, nE, (int)BRepCheck_Analyzer(f,true).IsValid());
  fflush(stdout);
  printf("mesh tris=%d\n", meshFace(f)); fflush(stdout);

  // Try adaptor without restriction
  try {
    BRepAdaptor_Surface ads(f, Standard_False);
    printf("adaptor type=%s (%d)\n", st((int)ads.GetType()), (int)ads.GetType());
  } catch (const Standard_Failure& e) {
    printf("adaptor EX: %s\n", e.GetMessageString());
  } catch (...) { printf("adaptor EX unknown\n"); }
  fflush(stdout);

  // UV bounds
  try {
    Standard_Real u1,u2,v1,v2; BRepTools::UVBounds(f,u1,u2,v1,v2);
    int ok = (u1==u1 && u2==u2 && v1==v1 && v2==v2);
    printf("uv finite=%d\n", ok);
    if (ok && fabs(u1)<1e20 && fabs(u2)<1e20 && fabs(v1)<1e20 && fabs(v2)<1e20)
      printf("uv=[%g,%g]x[%g,%g]\n", u1,u2,v1,v2);
  } catch (...) { printf("uv EX\n"); }
  fflush(stdout);
}
int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  printf("mapF=%d\n", faces.Extent()); fflush(stdout);
  dumpFace(TopoDS::Face(faces.FindKey(844)), "OUR844");

  // Does removing face 844 from solid allow mesh? Build compound of all but 844
  TopoDS_Compound comp; b.MakeCompound(comp);
  for (int i=1;i<=faces.Extent();++i) if (i!=844) b.Add(comp, faces.FindKey(i));
  BRepTools::Clean(comp);
  BRepMesh_IncrementalMesh m(comp, 1.0, false, 0.5, false);
  int with=0;
  for (TopExp_Explorer ex(comp, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (!t.IsNull()) ++with;
  }
  printf("all-except-844 with=%d / %d status=%d\n", with, faces.Extent()-1, (int)m.GetStatusFlags());
  fflush(stdout);
  return 0;
}
