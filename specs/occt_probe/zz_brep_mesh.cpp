// TEMP probe: BRepTools::Read + BRepMesh only (no topology dump).
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <cstdio>

static int countOf(const TopoDS_Shape& s, TopAbs_ShapeEnum t)
{
  int n = 0;
  for (TopExp_Explorer ex(s, t); ex.More(); ex.Next())
  {
    ++n;
  }
  return n;
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::fprintf(stderr, "usage: zz_brep_mesh <file.brep|step> [defl] [angle]\n");
    return 2;
  }
  const char*  path = argv[1];
  const double defl = (argc > 2) ? std::atof(argv[2]) : 1.0;
  const double ang  = (argc > 3) ? std::atof(argv[3]) : 0.5;

  TopoDS_Shape shape;
  BRep_Builder builder;
  BRepTools::Read(shape, path, builder);
  if (shape.IsNull())
  {
    std::fprintf(stderr, "read failed: %s\n", path);
    return 1;
  }

  const int nF = countOf(shape, TopAbs_FACE);
  const int nE = countOf(shape, TopAbs_EDGE);
  const int nSo = countOf(shape, TopAbs_SOLID);
  const int nSh = countOf(shape, TopAbs_SHELL);
  std::printf("read null=0 solid=%d shell=%d face=%d edge=%d\n", nSo, nSh, nF, nE);

  BRepMesh_IncrementalMesh mesher(shape, defl, false, ang);

  int nodes = 0, tris = 0, withTri = 0, noTri = 0;
  for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next())
  {
    TopLoc_Location loc;
    const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (tri.IsNull())
    {
      ++noTri;
      continue;
    }
    ++withTri;
    nodes += tri->NbNodes();
    tris += tri->NbTriangles();
  }
  std::printf("mesh defl=%.6g ang=%.6g faces_with_tri=%d faces_no_tri=%d nodes=%d tris=%d\n",
              defl,
              ang,
              withTri,
              noTri,
              nodes,
              tris);
  return 0;
}
