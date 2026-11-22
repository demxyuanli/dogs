#include <STEPControl_Reader.hxx>
#include <TopExp.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <cstdio>

static int mapCount(const TopoDS_Shape& s, TopAbs_ShapeEnum t) {
  TopTools_IndexedMapOfShape m;
  TopExp::MapShapes(s, t, m);
  return m.Extent();
}

static void printCensus(const char* tag, const TopoDS_Shape& s) {
  std::printf("%s V=%d E=%d W=%d F=%d SH=%d SO=%d\n",
              tag,
              mapCount(s, TopAbs_VERTEX),
              mapCount(s, TopAbs_EDGE),
              mapCount(s, TopAbs_WIRE),
              mapCount(s, TopAbs_FACE),
              mapCount(s, TopAbs_SHELL),
              mapCount(s, TopAbs_SOLID));
}

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: zz_step_census <file.step>\n");
    return 2;
  }
  STEPControl_Reader r;
  const IFSelect_ReturnStatus st = r.ReadFile(argv[1]);
  if (st != IFSelect_RetDone) {
    std::fprintf(stderr, "step read fail status=%d\n", (int)st);
    return 1;
  }
  const int nroot = r.NbRootsForTransfer();
  const int ntr = r.TransferRoots();
  std::printf("roots=%d transferred=%d NbShapes=%d\n", nroot, ntr, r.NbShapes());
  for (int i = 1; i <= r.NbShapes(); ++i) {
    const TopoDS_Shape si = r.Shape(i);
    std::printf("shape[%d] null=%d type=%d\n", i, si.IsNull() ? 1 : 0,
                si.IsNull() ? -1 : (int)si.ShapeType());
    if (!si.IsNull()) {
      char tag[32];
      std::snprintf(tag, sizeof(tag), "occt[%d]", i);
      printCensus(tag, si);
    }
  }
  const TopoDS_Shape s = r.OneShape();
  std::printf("OneShape null=%d type=%d\n", s.IsNull() ? 1 : 0,
              s.IsNull() ? -1 : (int)s.ShapeType());
  if (!s.IsNull()) {
    printCensus("occt-one", s);
  }
  return 0;
}
