#include <BRepCheck_Analyzer.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <cstdio>
#include <cstring>

static void report(const char* path) {
  const char* name = strrchr(path, '/');
  if (!name) name = strrchr(path, '\\');
  name = name ? name + 1 : path;
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, path, b);
  if (s.IsNull()) { printf("%-16s READ_FAIL\n", name); return; }

  int nF=0,nE=0,nW=0, eCl=0,wCl=0,sp0=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) ++nF;
  for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) {
    ++nE; const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
    if (e.Closed()) ++eCl;
    if (!BRep_Tool::SameParameter(e)) ++sp0;
  }
  for (TopExp_Explorer ex(s, TopAbs_WIRE); ex.More(); ex.Next()) {
    ++nW; if (ex.Current().Closed()) ++wCl;
  }
  int soFree=-1;
  for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) soFree = ex.Current().Free() ? 1 : 0;

  BRepCheck_Analyzer ana(s, true);
  BRepTools::Clean(s);
  BRepMesh_IncrementalMesh m(s, 1.0, false, 0.5, false);
  int with=0, tris=0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (!t.IsNull()) { ++with; tris += t->NbTriangles(); }
  }
  int pfOk=0, pfN=0;
  if (with == 0) {
    for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More() && pfN < 30; ex.Next()) {
      TopoDS_Face f = TopoDS::Face(ex.Current());
      BRepTools::Clean(f);
      BRepMesh_IncrementalMesh mf(f, 1.0, false, 0.5, false);
      TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(f, loc);
      ++pfN; if (!t.IsNull() && t->NbTriangles()>0) ++pfOk;
    }
  }
  printf("%-16s F=%4d E=%5d valid=%d !SP=%d eCl=%4d wCl=%d/%d soFree=%d whole=%4d tris=%6d st=%d",
    name, nF, nE, (int)ana.IsValid(), sp0, eCl, wCl, nW, soFree, with, tris, (int)m.GetStatusFlags());
  if (with==0) printf(" pf30=%d/%d", pfOk, pfN);
  printf("\n");
  fflush(stdout);
}

int main() {
  const char* files[] = {
    "D:/source/repos/dogs/data/output/occ/a3n00.brep",
    "D:/source/repos/dogs/data/output/occ/acs10.brep",
    "D:/source/repos/dogs/data/output/occ/ATU01038.brep",
    "D:/source/repos/dogs/data/output/occ/bottom.brep",
    "D:/source/repos/dogs/data/output/occ/motoc.brep",
    "D:/source/repos/dogs/data/output/occ/T0M.brep",
    "D:/source/repos/dogs/data/output/occ/top.brep",
    "D:/source/repos/dogs/data/output/occ/TDB.brep",
    nullptr
  };
  for (int i=0; files[i]; ++i) report(files[i]);
  return 0;
}
