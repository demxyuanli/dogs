#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shape.hxx>
#include <TopAbs.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <vector>
#include <cstdio>

using FaceMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

static int meshTris(const TopoDS_Shape& s) {
  TopoDS_Shape c = s;
  BRepTools::Clean(c);
  BRepMesh_IncrementalMesh m(c, 1.0, false, 0.5, false);
  int tris=0, with=0;
  for (TopExp_Explorer ex(c, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc; const auto& t = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (!t.IsNull()) { ++with; tris += t->NbTriangles(); }
  }
  (void)m;
  return with;
}

static TopoDS_Shape compoundRange(const FaceMap& faces, int lo, int hi) {
  // inclusive lo..hi, 1-based map indices
  BRep_Builder b; TopoDS_Compound comp; b.MakeCompound(comp);
  for (int i=lo; i<=hi; ++i) b.Add(comp, faces.FindKey(i));
  return comp;
}

int main() {
  TopoDS_Shape s; BRep_Builder b;
  BRepTools::Read(s, "D:/source/repos/dogs/data/output/occ/TDB.brep", b);
  FaceMap faces; TopExp::MapShapes(s, TopAbs_FACE, faces);
  const int n = faces.Extent();
  printf("faces=%d whole_with=%d\n", n, meshTris(s));

  // binary search for a minimal failing contiguous range
  int lo=1, hi=n;
  while (lo < hi) {
    int mid = (lo+hi)/2;
    int wL = meshTris(compoundRange(faces, lo, mid));
    int wR = meshTris(compoundRange(faces, mid+1, hi));
    printf("range[%d..%d] with=%d | [%d..%d] with=%d\n", lo, mid, wL, mid+1, hi, wR);
    fflush(stdout);
    // Prefer a zero-with side that still has faces; if both zero, take left; if neither zero, take the worse ratio
    const int nL = mid-lo+1, nR = hi-mid;
    bool leftBad = (wL == 0);
    bool rightBad = (wR == 0);
    if (leftBad && !rightBad) { hi = mid; }
    else if (rightBad && !leftBad) { lo = mid+1; }
    else if (leftBad && rightBad) { hi = mid; } // both bad: shrink left
    else {
      // both produce some tris - the "poison" may need both halves. Try find face that fails alone? 
      // Fall through: pick side with lower success ratio
      double rL = (double)wL / nL, rR = (double)wR / nR;
      if (rL <= rR) hi = mid; else lo = mid+1;
    }
  }
  printf("narrowed face index=%d with_alone=%d\n", lo, meshTris(faces.FindKey(lo)));
  // also check neighbors compound
  for (int w=1; w<=8; w*=2) {
    int a = std::max(1, lo-w), c = std::min(n, lo+w);
    printf("window[%d..%d] with=%d\n", a, c, meshTris(compoundRange(faces, a, c)));
  }

  // Linear scan: find smallest prefix that fails
  int low=1, high=n, ans=n;
  while (low<=high) {
    int mid=(low+high)/2;
    int w = meshTris(compoundRange(faces, 1, mid));
    printf("prefix[1..%d] with=%d\n", mid, w);
    if (w==0) { ans=mid; high=mid-1; } else low=mid+1;
  }
  printf("smallest failing prefix end=%d; prefix without last with=%d; last alone=%d\n",
    ans,
    ans>1 ? meshTris(compoundRange(faces,1,ans-1)) : -1,
    meshTris(faces.FindKey(ans)));
  // Does adding face `ans` to a good small compound break it?
  if (ans>=2) {
    TopoDS_Compound comp; b.MakeCompound(comp);
    b.Add(comp, faces.FindKey(1));
    b.Add(comp, faces.FindKey(ans));
    printf("faces{1,%d} with=%d\n", ans, meshTris(comp));
  }
  return 0;
}
