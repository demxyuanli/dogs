#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRep_TEdge.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <gp_Pnt.hxx>
#include <cstdio>
#include <cmath>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static bool faceNear(const TopoDS_Face& f)
{
  for (TopExp_Explorer ex(f, TopAbs_VERTEX); ex.More(); ex.Next())
  {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()));
    if (std::fabs(p.X() - 24.373756) < 1e-3 && std::fabs(p.Y() - 2.5) < 1e-2
        && std::fabs(p.Z() + 82.449) < 1e-2)
      return true;
  }
  return false;
}

static void inspect(const char* path, const char* tag)
{
  TopoDS_Shape s;
  BRep_Builder b;
  BRepTools::Read(s, path, b);
  FaceMap faces;
  TopExp::MapShapes(s, TopAbs_FACE, faces);
  for (int i = 1; i <= faces.Extent(); ++i)
  {
    TopoDS_Face f = TopoDS::Face(faces.FindKey(i));
    if (!faceNear(f))
      continue;
    Handle(Geom_Surface) fs = BRep_Tool::Surface(f);
    std::printf("%s faceIdx=%d surf=%s\n", tag, i, fs->DynamicType()->Name());
    int ei = 0;
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next(), ++ei)
    {
      TopoDS_Edge e = TopoDS::Edge(ex.Current());
      Handle(BRep_TEdge) TE = Handle(BRep_TEdge)::DownCast(e.TShape());
      int nPc = 0;
      for (auto it = TE->Curves().begin(); it != TE->Curves().end(); ++it)
      {
        const Handle(BRep_CurveRepresentation)& cr = *it;
        if (cr->IsCurveOnSurface())
        {
          ++nPc;
          Handle(Geom_Surface) ps = cr->Surface();
          const bool same = (!ps.IsNull() && !fs.IsNull() && ps == fs);
          std::printf("    pc surf=%s sameAsFace=%d\n",
                      ps.IsNull() ? "null" : ps->DynamicType()->Name(),
                      (int)same);
        }
      }
      Standard_Real a = 0, bb = 0;
      Handle(Geom2d_Curve) c2;
      try
      {
        c2 = BRep_Tool::CurveOnSurface(e, f, a, bb);
      }
      catch (const Standard_Failure& exn)
      {
        std::printf("  e%d EX %s nPc=%d\n", ei, exn.GetMessageString(), nPc);
        continue;
      }
      if (!c2.IsNull())
        std::printf("  e%d nPc=%d range=[%g,%g] c2=[%g,%g]\n",
                    ei,
                    nPc,
                    a,
                    bb,
                    c2->FirstParameter(),
                    c2->LastParameter());
      else
        std::printf("  e%d nPc=%d CurveOnSurface null\n", ei, nPc);
    }
  }
  std::fflush(stdout);
}

int main()
{
  inspect("D:/source/repos/dogs/data/output/occ/TDB.brep", "OUR");
  inspect("D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", "OCC");
  return 0;
}
