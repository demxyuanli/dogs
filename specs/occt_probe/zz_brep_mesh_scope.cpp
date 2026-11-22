#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Compound.hxx>
#include <TopAbs.hxx>
#include <BRep_Builder.hxx>
#include <cstdio>

static void meshOne(TopoDS_Shape s, const char* tag) {
  BRepTools::Clean(s);
  try {
    BRepMesh_IncrementalMesh mesher(s, 1.0, Standard_False, 0.5, Standard_False);
    int withTri=0,noTri=0,tris=0;
    for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
      TopLoc_Location loc;
      const auto& tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
      if (tri.IsNull()) ++noTri; else { ++withTri; tris += tri->NbTriangles(); }
    }
    std::printf("%s type=%d with=%d no=%d tris=%d status=%d done=%d\n",
      tag, (int)s.ShapeType(), withTri, noTri, tris,
      (int)mesher.GetStatusFlags(), (int)mesher.IsDone());
  } catch (const Standard_Failure& e) {
    std::printf("%s EXCEPTION %s\n", tag, e.GetMessageString());
  } catch (...) {
    std::printf("%s UNKNOWN EXCEPTION\n", tag);
  }
  fflush(stdout);
}

int main() {
  TopoDS_Shape our; BRep_Builder b; BRepTools::Read(our, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  std::printf("root type=%d\n", (int)our.ShapeType());
  meshOne(our, "solid");

  // shell child
  for (TopExp_Explorer ex(our, TopAbs_SHELL); ex.More(); ex.Next()) {
    meshOne(ex.Current(), "shell");
  }

  // compound of faces
  TopoDS_Compound comp; b.MakeCompound(comp);
  int nf=0;
  for (TopExp_Explorer ex(our, TopAbs_FACE); ex.More(); ex.Next()) {
    b.Add(comp, ex.Current()); ++nf;
  }
  std::printf("compound faces=%d\n", nf);
  meshOne(comp, "compound-faces");

  // OCC solid for control
  TopoDS_Shape occ; BRepTools::Read(occ, "D:/source/repos/dogs/data/output/occ/TDB_occ_clean.brep", b);
  meshOne(occ, "OCC-solid");
  return 0;
}
