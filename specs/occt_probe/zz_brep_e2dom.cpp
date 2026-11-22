#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <ProjLib_ProjectedCurve.hxx>
#include <Adaptor3d_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static void one(const char* path, const char* tag) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, path, b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  TopoDS_Face f = TopoDS::Face(faces.FindKey(844));
  Handle(Geom_Surface) surf = BRep_Tool::Surface(f);
  int ei=0;
  for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next(), ++ei) {
    if (ei!=2) continue;
    TopoDS_Edge e = TopoDS::Edge(ex.Current());
    Standard_Real f3,l3; Handle(Geom_Curve) c3 = BRep_Tool::Curve(e,f3,l3);
    printf("%s 3d range=[%.17g,%.17g] c3dom=[%.17g,%.17g] type=%s\n",
      tag, f3,l3, c3->FirstParameter(), c3->LastParameter(), c3->DynamicType()->Name());
    printf("%s outside3d: %d %d\n", tag,
      (int)(f3 < c3->FirstParameter()-1e-15), (int)(l3 > c3->LastParameter()+1e-15));
    // Try CurveOnSurface face
    try {
      Standard_Real a,bb; auto c2=BRep_Tool::CurveOnSurface(e,f,a,bb);
      printf("%s face CurveOnSurface ok range=[%.17g,%.17g]\n", tag,a,bb);
    } catch (const Standard_Failure& exn) {
      printf("%s face CurveOnSurface EX: %s\n", tag, exn.GetMessageString());
    }
    // Plane type
    printf("%s faceSurf=%s\n", tag, surf->DynamicType()->Name());
  }
}
int main(){
  one("D:/source/repos/dogs/data/output/occ/TDB.brep","OUR");
  one("D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep","OCC");
}
