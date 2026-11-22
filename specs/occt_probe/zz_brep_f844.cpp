#include <BRepAdaptor_Curve.hxx>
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
#include <Precision.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static const char* st(GeomAbs_SurfaceType t) {
  switch(t){
    case GeomAbs_Plane: return "Plane"; case GeomAbs_Cylinder: return "Cylinder";
    case GeomAbs_Cone: return "Cone"; case GeomAbs_Sphere: return "Sphere";
    case GeomAbs_Torus: return "Torus"; case GeomAbs_BSplineSurface: return "BSpline";
    case GeomAbs_SurfaceOfRevolution: return "Rev"; case GeomAbs_SurfaceOfExtrusion: return "Extr";
    case GeomAbs_OffsetSurface: return "Offset"; default: return "Other";
  }
}

static void dumpFace(const TopoDS_Face& f, const char* tag) {
  printf("=== %s ===\n", tag);
  try {
    BRepAdaptor_Surface ads(f, true);
    printf("surf=%s UPeriodic=%d VPeriodic=%d\n", st(ads.GetType()), (int)ads.IsUPeriodic(), (int)ads.IsVPeriodic());
    printf("surfParams U=[%.6g,%.6g] V=[%.6g,%.6g]\n", ads.FirstUParameter(), ads.LastUParameter(), ads.FirstVParameter(), ads.LastVParameter());
  } catch (const Standard_Failure& e) {
    printf("adaptor EXCEPTION: %s\n", e.GetMessageString());
  } catch (...) { printf("adaptor UNKNOWN EXCEPTION\n"); }

  Standard_Real u1,u2,v1,v2; BRepTools::UVBounds(f,u1,u2,v1,v2);
  printf("UVBounds [%.6g,%.6g]x[%.6g,%.6g] finite=%d\n", u1,u2,v1,v2,
    (fabs(u1)<1e100 && fabs(u2)<1e100 && fabs(v1)<1e100 && fabs(v2)<1e100));

  BRepCheck_Analyzer ana(f, true);
  printf("face valid=%d Closed=%d\n", (int)ana.IsValid(), (int)f.Closed());

  int wi=0;
  for (TopExp_Explorer wx(f, TopAbs_WIRE); wx.More(); wx.Next()) {
    TopoDS_Wire w = TopoDS::Wire(wx.Current());
    printf(" wire%d Closed=%d\n", wi, (int)w.Closed());
    int ei=0;
    for (TopExp_Explorer ex(w, TopAbs_EDGE); ex.More(); ex.Next()) {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      Standard_Real f3=0,l3=0;
      Handle(Geom_Curve) c3 = BRep_Tool::Curve(e, f3, l3);
      Handle(Geom2d_Curve) c2 = BRep_Tool::CurveOnSurface(e, f, f3, l3);
      TopoDS_Vertex v1,v2; TopExp::Vertices(e,v1,v2);
      printf("  e%d deg=%d sameP=%d sameR=%d closed=%d has3d=%d has2d=%d range=[%.6g,%.6g] vSame=%d\n",
        ei, (int)BRep_Tool::Degenerated(e), (int)BRep_Tool::SameParameter(e), (int)BRep_Tool::SameRange(e),
        (int)e.Closed(), (int)!c3.IsNull(), (int)!c2.IsNull(), f3, l3,
        (!v1.IsNull() && !v2.IsNull() && v1.IsSame(v2)) ? 1 : 0);
      ++ei;
    }
    ++wi;
  }

  BRepTools::Clean(f);
  try {
    BRepMesh_IncrementalMesh m(f, 1.0, false, 0.5, false);
    TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(f, loc);
    printf("mesh alone tris=%d status=%d\n", t.IsNull()?0:t->NbTriangles(), (int)m.GetStatusFlags());
  } catch (const Standard_Failure& e) {
    printf("mesh EXCEPTION: %s\n", e.GetMessageString());
  }

  TopoDS_Face f2 = f;
  try {
    BRepLib::SameParameter(f2, 1e-7, true);
    BRepTools::Clean(f2);
    BRepMesh_IncrementalMesh m(f2, 1.0, false, 0.5, false);
    TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(f2, loc);
    printf("mesh after SP tris=%d status=%d\n", t.IsNull()?0:t->NbTriangles(), (int)m.GetStatusFlags());
  } catch (const Standard_Failure& e) {
    printf("SP/mesh EXCEPTION: %s\n", e.GetMessageString());
  }
  fflush(stdout);
}

int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  dumpFace(TopoDS::Face(faces.FindKey(844)), "OUR f844");

  // After whole-shape SameParameter, is f844 ok and does whole mesh work without it?
  TopoDS_Shape s2 = s;
  BRepLib::SameParameter(s2, 1e-7, true);
  FaceMap faces2; TopExp::MapShapes(s2, TopAbs_FACE, faces2);
  dumpFace(TopoDS::Face(faces2.FindKey(844)), "OUR f844 after whole SP");

  // OCC face 844 for comparison (may differ)
  TopoDS_Shape occ; BRepTools::Read(occ, "D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", b);
  FaceMap of; TopExp::MapShapes(occ, TopAbs_FACE, of);
  if (of.Extent() >= 844) dumpFace(TopoDS::Face(of.FindKey(844)), "OCC f844");
  return 0;
}
