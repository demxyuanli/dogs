// Record mode: dump a shape as the RECORD v1 text the port's `record_dump`
// example also emits, so a parity run is a field-by-field text diff.
//
// Both halves of the comparison must start from the same *source-level*
// pipeline, never from a model file produced by an external application:
//
//   occt_probe <in.step> --record <out.txt> [defl] [angle]
//       read `in.step` with `STEPControl_Reader` and dump the record.
//   occt_probe <in.step> --record-rt iges <mid.iges> <out.txt> [defl] [angle]
//       read, write with `IGESControl_Writer`, read the written file back with
//       `IGESControl_Reader`, dump the record of the re-read shape. This is the
//       OCCT half of the write-side round trip: the writer and the reader are
//       both compiled from the OCCT sources in this tree's link set.
//   `--record-rt step` is the same with `STEPControl_Writer` /
//   `STEPControl_Reader`.
//
// The port half is `crates/occt-topo/examples/record_dump.rs`, which performs
// the identical pipeline with the port's reader/writer.
//
// Fields, one per line, in this order (both sides):
//   RECORD v1                     format tag
//   STAGE read|rt-iges|rt-step    which pipeline produced the shape
//   INPUT <path>
//   TYPE <Vertex|Edge|...>        root shape type
//   COUNTS V E W F SH SO CS C     `TopExp::MapShapes` census per type
//   VALID 0|1                     `BRepCheck_Analyzer`
//   VOLUME / AREA / CENTROID      `BRepGProp` on the whole shape
//   BBOX x0 y0 z0 x1 y1 z1        `BRepBndLib::Add(shape, box, false)`
//   FACE type= area= wires= edges= bbox=   one per face, sorted by text so the
//                                 traversal order does not matter
//   MESH nv nf area defl angle    `BRepMesh_IncrementalMesh` at the given
//                                 parameters, summed over all faces
//   END
#include "occt_probe_common.h"

#include <STEPControl_Writer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepCheck_Wire.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <gp_Trsf.hxx>
#include <algorithm>
#include <iomanip>

namespace {

std::string shape_type_name(const TopAbs_ShapeEnum theType)
{
  switch (theType)
  {
    case TopAbs_VERTEX: return "Vertex";
    case TopAbs_EDGE: return "Edge";
    case TopAbs_WIRE: return "Wire";
    case TopAbs_FACE: return "Face";
    case TopAbs_SHELL: return "Shell";
    case TopAbs_SOLID: return "Solid";
    case TopAbs_COMPSOLID: return "CompSolid";
    case TopAbs_COMPOUND: return "Compound";
    default: return "Shape";
  }
}

// `GeomAbs_SurfaceType` name, spelled the way the port's
// `meshing::range_splitter::MeshSurfaceType` is printed by `tname`, so a face
// line can be compared as text.
const char* surface_type_name(const GeomAbs_SurfaceType theType)
{
  switch (theType)
  {
    case GeomAbs_Plane: return "Plane";
    case GeomAbs_Cylinder: return "Cylinder";
    case GeomAbs_Cone: return "Cone";
    case GeomAbs_Sphere: return "Sphere";
    case GeomAbs_Torus: return "Torus";
    case GeomAbs_BezierSurface: return "Bezier";
    case GeomAbs_BSplineSurface: return "BSpline";
    case GeomAbs_SurfaceOfRevolution: return "Rev";
    case GeomAbs_SurfaceOfExtrusion: return "Extr";
    case GeomAbs_OffsetSurface: return "Offset";
    case GeomAbs_OtherSurface: return "Other";
    default: return "Other";
  }
}

int count_of_type(const TopoDS_Shape& theShape, const TopAbs_ShapeEnum theType)
{
  TopTools_IndexedMapOfShape aMap;
  TopExp::MapShapes(theShape, theType, aMap);
  return aMap.Extent();
}

std::string fmt_g17(const double theValue)
{
  char aBuf[64];
  std::snprintf(aBuf, sizeof(aBuf), "%.17g", theValue);
  return std::string(aBuf);
}

std::string fmt_f9(const double theValue)
{
  char aBuf[64];
  std::snprintf(aBuf, sizeof(aBuf), "%.9f", theValue);
  return std::string(aBuf);
}

struct FaceRow
{
  std::string type;
  double      area;
  int         wires;
  int         edges;
  double      bbox[6];
  std::string text;
};

void bbox_of(const TopoDS_Shape& theShape, double* theOut)
{
  Bnd_Box aBox;
  BRepBndLib::Add(theShape, aBox, false);
  for (int k = 0; k < 6; ++k)
  {
    theOut[k] = 0.0;
  }
  if (!aBox.IsVoid())
  {
    aBox.Get(theOut[0], theOut[1], theOut[2], theOut[3], theOut[4], theOut[5]);
  }
}

// Sum of the 3D triangle areas of every face triangulation.
double mesh_area(const TopoDS_Shape& theShape, int& theNodes, int& theTriangles)
{
  theNodes = 0;
  theTriangles = 0;
  double anArea = 0.0;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    TopLoc_Location    aLoc;
    const occ::handle<Poly_Triangulation>& aTri = BRep_Tool::Triangulation(aFace, aLoc);
    if (aTri.IsNull())
    {
      continue;
    }
    theNodes += aTri->NbNodes();
    theTriangles += aTri->NbTriangles();
    const gp_Trsf& aTrsf = aLoc.Transformation();
    for (int t = 1; t <= aTri->NbTriangles(); ++t)
    {
      Standard_Integer n1 = 0, n2 = 0, n3 = 0;
      aTri->Triangle(t).Get(n1, n2, n3);
      const gp_Pnt p1 = aTri->Node(n1).Transformed(aTrsf);
      const gp_Pnt p2 = aTri->Node(n2).Transformed(aTrsf);
      const gp_Pnt p3 = aTri->Node(n3).Transformed(aTrsf);
      anArea += 0.5 * gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3)).Magnitude();
    }
  }
  return anArea;
}

int write_record(const TopoDS_Shape& theShape,
                 const char*         theStage,
                 const char*         theInput,
                 const char*         theOutPath,
                 const double        theDeflection,
                 const double        theAngle)
{
  std::ofstream anOut(theOutPath);
  if (!anOut)
  {
    std::cerr << "cannot write " << theOutPath << "\n";
    return 6;
  }
  anOut << "RECORD v1\n";
  anOut << "STAGE " << theStage << "\n";
  anOut << "INPUT " << theInput << "\n";
  anOut << "TYPE " << shape_type_name(theShape.ShapeType()) << "\n";
  anOut << "COUNTS"
        << " V=" << count_of_type(theShape, TopAbs_VERTEX)
        << " E=" << count_of_type(theShape, TopAbs_EDGE)
        << " W=" << count_of_type(theShape, TopAbs_WIRE)
        << " F=" << count_of_type(theShape, TopAbs_FACE)
        << " SH=" << count_of_type(theShape, TopAbs_SHELL)
        << " SO=" << count_of_type(theShape, TopAbs_SOLID)
        << " CS=" << count_of_type(theShape, TopAbs_COMPSOLID)
        << " C=" << count_of_type(theShape, TopAbs_COMPOUND) << "\n";
  anOut << "VALID " << (BRepCheck_Analyzer(theShape).IsValid() ? 1 : 0) << "\n";

  {
    GProp_GProps aVol;
    BRepGProp::VolumeProperties(theShape, aVol);
    const gp_Pnt aC = aVol.CentreOfMass();
    anOut << "VOLUME " << fmt_g17(aVol.Mass()) << "\n";
    anOut << "CENTROID " << fmt_g17(aC.X()) << " " << fmt_g17(aC.Y()) << " " << fmt_g17(aC.Z())
          << "\n";
    GProp_GProps aSurf;
    BRepGProp::SurfaceProperties(theShape, aSurf);
    anOut << "AREA " << fmt_g17(aSurf.Mass()) << "\n";
  }

  double aBox[6];
  bbox_of(theShape, aBox);
  anOut << "BBOX";
  for (int k = 0; k < 6; ++k)
  {
    anOut << " " << fmt_f9(aBox[k]);
  }
  anOut << "\n";

  std::vector<FaceRow> aRows;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    FaceRow            aRow;
    const BRepAdaptor_Surface aAdaptor(aFace, Standard_False);
    aRow.type = surface_type_name(aAdaptor.GetType());
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(aFace, aProps);
    aRow.area = aProps.Mass();
    int aWireCount = 0;
    int anEdgeCount = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
    {
      ++aWireCount;
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        ++anEdgeCount;
      }
    }
    aRow.wires = aWireCount;
    aRow.edges = anEdgeCount;
    bbox_of(aFace, aRow.bbox);
    std::ostringstream aText;
    aText << "FACE type=" << aRow.type << " area=" << fmt_g17(aRow.area)
          << " wires=" << aRow.wires << " edges=" << aRow.edges << " bbox=";
    for (int k = 0; k < 6; ++k)
    {
      aText << (k == 0 ? "" : " ") << fmt_f9(aRow.bbox[k]);
    }
    aRow.text = aText.str();
    aRows.push_back(aRow);
  }
  // Face traversal order differs between the two sides, so the comparison is a
  // multiset comparison: sort the rendered lines.
  std::sort(aRows.begin(), aRows.end(),
            [](const FaceRow& a, const FaceRow& b) { return a.text < b.text; });
  for (const FaceRow& aRow : aRows)
  {
    anOut << aRow.text << "\n";
  }

  {
    BRepMesh_IncrementalMesh aMesher(theShape, theDeflection, Standard_False, theAngle);
    int anNodes = 0;
    int aTris = 0;
    const double anArea = mesh_area(theShape, anNodes, aTris);
    anOut << "MESH nv=" << anNodes << " nf=" << aTris << " area=" << fmt_g17(anArea)
          << " defl=" << fmt_g17(theDeflection) << " angle=" << fmt_g17(theAngle) << "\n";
  }
  anOut << "END\n";
  anOut.close();
  std::cout << "RECORD " << theStage << " faces=" << aRows.size() << " out=" << theOutPath
            << std::endl;
  return 0;
}

bool read_step_shape(const char* thePath, TopoDS_Shape& theShape)
{
  STEPControl_Reader aReader;
  if (aReader.ReadFile(thePath) != IFSelect_RetDone)
  {
    std::cerr << "read failed: " << thePath << "\n";
    return false;
  }
  aReader.TransferRoots();
  theShape = aReader.OneShape();
  return !theShape.IsNull();
}

bool read_iges_shape(const char* thePath, TopoDS_Shape& theShape)
{
  IGESControl_Controller::Init();
  IGESControl_Reader aReader;
  if (aReader.ReadFile(thePath) != IFSelect_RetDone)
  {
    std::cerr << "read failed: " << thePath << "\n";
    return false;
  }
  aReader.TransferRoots();
  theShape = aReader.OneShape();
  return !theShape.IsNull();
}

bool write_iges_shape(const TopoDS_Shape& theShape, const char* thePath)
{
  IGESControl_Controller::Init();
  IGESControl_Writer aWriter("MM", 0);
  aWriter.AddShape(theShape);
  aWriter.ComputeModel();
  return aWriter.Write(thePath) != Standard_False;
}

bool write_step_shape(const TopoDS_Shape& theShape, const char* thePath)
{
  STEPControl_Writer aWriter;
  if (aWriter.Transfer(theShape, STEPControl_AsIs) != IFSelect_RetDone)
  {
    return false;
  }
  return aWriter.Write(thePath) == IFSelect_RetDone;
}

// ASCII `.brep` with the same flags as the port's `write_brep_file` and the
// one-argument `BRepTools::Write`: triangles on, normals off, CURRENT (VERSION_3).
bool write_brep_shape(const TopoDS_Shape& theShape, const char* thePath)
{
  return BRepTools::Write(theShape, thePath);
}

bool read_brep_shape(const char* thePath, TopoDS_Shape& theShape)
{
  BRep_Builder aBuilder;
  return BRepTools::Read(theShape, thePath, aBuilder) && !theShape.IsNull();
}

// `theMode` is `IGESControl_Writer`'s second argument: 0 faces, 1 BRep.
bool write_iges_shape_mode(const TopoDS_Shape& theShape, const char* thePath, int theMode)
{
  IGESControl_Controller::Init();
  IGESControl_Writer aWriter("MM", theMode);
  aWriter.AddShape(theShape);
  aWriter.ComputeModel();
  return aWriter.Write(thePath) != Standard_False;
}

} // namespace

// `--edgerep`: per-edge representation census. `BRepCheck_Edge::Minimum`
// (`BRepCheck_Edge.cxx:74-148`) decides `No3DCurve` / `InvalidDegeneratedFlag`
// purely from the `BRep_TEdge` representation list, so the port's validity
// divergence on degenerated edges can only be read from this table:
//   EDGEREP n=<k> deg=<0|1> spar=<0|1> srange=<0|1> c3d=<null|nonnull>
//           cos=<number of CurveOnSurface reps> range=[f,l]
int runEdgeRep(const TopoDS_Shape& theShape)
{
  TopTools_IndexedMapOfShape anEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  int n = 0;
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges(i));
    const occ::handle<BRep_TEdge>& aTE =
      *((occ::handle<BRep_TEdge>*)&anEdge.TShape());
    int  aCos = 0;
    bool aHasCurve3DRep = false;
    bool aCurve3DNull = true;
    for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itcr(aTE->Curves());
         itcr.More(); itcr.Next())
    {
      const occ::handle<BRep_CurveRepresentation>& aCr = itcr.Value();
      if (aCr->IsCurve3D())
      {
        aHasCurve3DRep = true;
        if (!aCr->Curve3D().IsNull())
        {
          aCurve3DNull = false;
        }
      }
      else if (aCr->IsCurveOnSurface())
      {
        ++aCos;
      }
    }
    // 3D range, same six-decimal text as the port's `edge_rep_census` so the
    // two tables diff line for line.
    double aRangeFirst = 0., aRangeLast = 0.;
    BRep_Tool::Range(anEdge, aRangeFirst, aRangeLast);
    char aRange[64];
    std::snprintf(aRange, sizeof(aRange), "[%.6f,%.6f]", aRangeFirst, aRangeLast);
    std::cout << "EDGEREP n=" << (++n) << " deg=" << (aTE->Degenerated() ? 1 : 0)
              << " spar=" << (aTE->SameParameter() ? 1 : 0)
              << " srange=" << (aTE->SameRange() ? 1 : 0)
              << " c3drep=" << (aHasCurve3DRep ? 1 : 0)
              << " c3dnull=" << (aCurve3DNull ? 1 : 0)
              << " cos=" << aCos << " range=" << aRange << std::endl;
  }
  return 0;
}

// `--vertexrep`: vertex census. `TopExp::MapShapes` (`TopTools_ShapeMapHasher`
// = `IsSame`) counts one entry per vertex TShape, so a junction one side shares
// and the other leaves split can only be read off this table:
//   VERTEX n=<k> p=[x,y,z] tol=<tol>
//   WIRE n=<k> edges=[edge n,...]
//   EDGE n=<k> first=<vertex n|-1> last=<vertex n|-1>
int runVertexRep(const TopoDS_Shape& theShape)
{
  TopTools_IndexedMapOfShape aVerts;
  TopExp::MapShapes(theShape, TopAbs_VERTEX, aVerts);
  for (int i = 1; i <= aVerts.Extent(); ++i)
  {
    const TopoDS_Vertex& aV = TopoDS::Vertex(aVerts(i));
    const gp_Pnt         aP = BRep_Tool::Pnt(aV);
    std::cout << "VERTEX n=" << i << " p=[" << aP.X() << "," << aP.Y() << "," << aP.Z()
              << "] tol=" << BRep_Tool::Tolerance(aV) << std::endl;
  }
  TopTools_IndexedMapOfShape aWires;
  TopExp::MapShapes(theShape, TopAbs_WIRE, aWires);
  TopTools_IndexedMapOfShape anEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  for (int i = 1; i <= aWires.Extent(); ++i)
  {
    std::cout << "WIRE n=" << i << " edges=[";
    bool aFirst = true;
    for (TopoDS_Iterator it(aWires(i), false, true); it.More(); it.Next())
    {
      if (!aFirst)
      {
        std::cout << ",";
      }
      aFirst = false;
      const int aIdx = anEdges.FindIndex(it.Value());
      if (aIdx == 0)
      {
        std::cout << "?" << static_cast<int>(it.Value().ShapeType());
      }
      else
      {
        std::cout << aIdx;
      }
    }
    std::cout << "]" << std::endl;
  }
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    TopoDS_Vertex aVf, aVl;
    TopExp::Vertices(TopoDS::Edge(anEdges(i)), aVf, aVl);
    const int aIf = aVf.IsNull() ? -1 : aVerts.FindIndex(aVf);
    const int aIl = aVl.IsNull() ? -1 : aVerts.FindIndex(aVl);
    std::cout << "EDGE n=" << i << " first=" << aIf << " last=" << aIl << std::endl;
  }
  return 0;
}

// `--record` / `--record-rt`. The shape is the one `main` already read from
// `argv[1]`, so the read half is identical to every other mode of this probe.
int runRecord(const TopoDS_Shape& theShape, const char* theInput, const char* theOutPath,
              const double theDeflection, const double theAngle)
{
  return write_record(theShape, "read", theInput, theOutPath, theDeflection, theAngle);
}

// TEMP FSTAT: per-face mesh census. `MESH nv/nf/area` in the record is the sum
// over faces, so a delta of a few nodes cannot be attributed to one face from
// the record alone. Lines are sorted by text because the two sides traverse
// faces in different orders.
int runFaceMeshStats(const TopoDS_Shape& theShape, const double theDeflection, const double theAngle)
{
  BRepMesh_IncrementalMesh aMesher(theShape, theDeflection, Standard_False, theAngle);

  std::vector<std::string> aLines;
  int                      aTotNodes = 0;
  int                      aTotTris  = 0;
  double                   aTotArea  = 0.0;
  int                      aFaceIdx  = 0;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next(), ++aFaceIdx)
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    TopLoc_Location    aLoc;
    const occ::handle<Poly_Triangulation>& aTri = BRep_Tool::Triangulation(aFace, aLoc);
    if (aTri.IsNull())
    {
      continue;
    }
    const gp_Trsf& aTrsf = aLoc.Transformation();
    double         anArea = 0.0;
    Bnd_Box        aBox;
    for (int n = 1; n <= aTri->NbNodes(); ++n)
    {
      aBox.Add(aTri->Node(n).Transformed(aTrsf));
    }
    for (int t = 1; t <= aTri->NbTriangles(); ++t)
    {
      Standard_Integer n1 = 0, n2 = 0, n3 = 0;
      aTri->Triangle(t).Get(n1, n2, n3);
      const gp_Pnt p1 = aTri->Node(n1).Transformed(aTrsf);
      const gp_Pnt p2 = aTri->Node(n2).Transformed(aTrsf);
      const gp_Pnt p3 = aTri->Node(n3).Transformed(aTrsf);
      anArea += 0.5 * gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3)).Magnitude();
    }
    double aB[6] = {0, 0, 0, 0, 0, 0};
    if (!aBox.IsVoid())
    {
      aBox.Get(aB[0], aB[1], aB[2], aB[3], aB[4], aB[5]);
    }
    // Face identity: `BRepBndLib` box over the face's UV bounds, so a
    // `--dcstruct <modelFaceIdx>` dump can be matched to a `--fstat` line.
    Bnd_Box aFaceBox;
    BRepBndLib::Add(aFace, aFaceBox, false);
    double aFB[6] = {0, 0, 0, 0, 0, 0};
    if (!aFaceBox.IsVoid())
    {
      aFaceBox.Get(aFB[0], aFB[1], aFB[2], aFB[3], aFB[4], aFB[5]);
    }
    char aBuf[512];
    std::snprintf(aBuf,
                  sizeof(aBuf),
                  "FST idx=%d nodes=%d tris=%d area=%.17g fbox=(%.6f,%.6f,%.6f)-(%.6f,%.6f,%.6f) bbox=(%.6f,%.6f,%.6f)-(%.6f,%.6f,%.6f)",
                  aFaceIdx,
                  aTri->NbNodes(),
                  aTri->NbTriangles(),
                  anArea,
                  aFB[0], aFB[1], aFB[2], aFB[3], aFB[4], aFB[5],
                  aB[0], aB[1], aB[2], aB[3], aB[4], aB[5]);
    aLines.push_back(aBuf);
    aTotNodes += aTri->NbNodes();
    aTotTris += aTri->NbTriangles();
    aTotArea += anArea;
  }
  std::sort(aLines.begin(), aLines.end());
  for (const std::string& aLine : aLines)
  {
    std::printf("%s\n", aLine.c_str());
  }
  std::printf("FSTSUM nodes=%d tris=%d area=%.17g\n",
              aTotNodes,
              aTotTris,
              aTotArea);
  return 0;
}

int write_absent_record(const char* theStage, const char* theInput, const char* theOutPath,
                        const double theDeflection, const double theAngle)
{
  std::ofstream anOut(theOutPath);
  if (!anOut)
  {
    std::cerr << "cannot write " << theOutPath << "\n";
    return 6;
  }
  // `IGESToBRep_Actor::Transfer` catches `Standard_Failure` and nulls that
  // root (`IGESToBRep_Actor.cxx:193-201`). `OneShape` is then null. The
  // record is the empty transfer, not a compound of zero faces.
  anOut << "RECORD v1\n";
  anOut << "STAGE " << theStage << "\n";
  anOut << "INPUT " << theInput << "\n";
  anOut << "TYPE Null\n";
  anOut << "COUNTS V=0 E=0 W=0 F=0 SH=0 SO=0 CS=0 C=0\n";
  anOut << "VALID 0\n";
  anOut << "VOLUME 0\n";
  anOut << "CENTROID 0 0 0\n";
  anOut << "AREA 0\n";
  anOut << "BBOX 0 0 0 0 0 0\n";
  char aDefl[64];
  char anAng[64];
  std::snprintf(aDefl, sizeof(aDefl), "%.17g", theDeflection);
  std::snprintf(anAng, sizeof(anAng), "%.17g", theAngle);
  anOut << "MESH nv=0 nf=0 area=0 defl=" << aDefl << " angle=" << anAng << "\n";
  anOut << "END\n";
  anOut.close();
  std::cout << "RECORD " << theStage << " faces=0 out=" << theOutPath << std::endl;
  return 0;
}

int runRecordRoundTrip(const TopoDS_Shape& theShape, const char* theInput,
                       const char* theFormat, const char* theMidPath, const char* theOutPath,
                       const double theDeflection, const double theAngle)
{
  const std::string aFormat(theFormat);
  TopoDS_Shape      aReadBack;
  if (aFormat == "iges")
  {
    if (!write_iges_shape(theShape, theMidPath))
    {
      std::cerr << "iges write failed: " << theMidPath << "\n";
      return 7;
    }
    if (!read_iges_shape(theMidPath, aReadBack))
    {
      std::cerr << "null shape\n";
      return write_absent_record("rt-iges", theInput, theOutPath, theDeflection, theAngle);
    }
    return write_record(aReadBack, "rt-iges", theInput, theOutPath, theDeflection,
                        theAngle);
  }
  if (aFormat == "step")
  {
    if (!write_step_shape(theShape, theMidPath))
    {
      std::cerr << "step write failed: " << theMidPath << "\n";
      return 7;
    }
    if (!read_step_shape(theMidPath, aReadBack))
    {
      return 3;
    }
    return write_record(aReadBack, "rt-step", theInput, theOutPath, theDeflection,
                        theAngle);
  }
  if (aFormat == "brep")
  {
    if (!write_brep_shape(theShape, theMidPath))
    {
      std::cerr << "brep write failed: " << theMidPath << "\n";
      return 7;
    }
    if (!read_brep_shape(theMidPath, aReadBack))
    {
      return 3;
    }
    return write_record(aReadBack, "rt-brep", theInput, theOutPath, theDeflection,
                        theAngle);
  }
  if (aFormat == "iges1")
  {
    if (!write_iges_shape_mode(theShape, theMidPath, 1))
    {
      std::cerr << "iges1 write failed: " << theMidPath << "\n";
      return 7;
    }
    if (!read_iges_shape(theMidPath, aReadBack))
    {
      std::cerr << "null shape\n";
      return write_absent_record("rt-iges1", theInput, theOutPath, theDeflection, theAngle);
    }
    return write_record(aReadBack, "rt-iges1", theInput, theOutPath, theDeflection,
                        theAngle);
  }
  std::cerr << "unknown round-trip format: " << theFormat << "\n";
  return 5;
}

namespace {

const char* status_name(const BRepCheck_Status theStatus)
{
  switch (theStatus)
  {
    case BRepCheck_NoError: return "NoError";
    case BRepCheck_InvalidPointOnCurve: return "InvalidPointOnCurve";
    case BRepCheck_InvalidPointOnCurveOnSurface: return "InvalidPointOnCurveOnSurface";
    case BRepCheck_InvalidPointOnSurface: return "InvalidPointOnSurface";
    case BRepCheck_No3DCurve: return "No3DCurve";
    case BRepCheck_Multiple3DCurve: return "Multiple3DCurve";
    case BRepCheck_Invalid3DCurve: return "Invalid3DCurve";
    case BRepCheck_NoCurveOnSurface: return "NoCurveOnSurface";
    case BRepCheck_InvalidCurveOnSurface: return "InvalidCurveOnSurface";
    case BRepCheck_InvalidCurveOnClosedSurface: return "InvalidCurveOnClosedSurface";
    case BRepCheck_InvalidSameRangeFlag: return "InvalidSameRangeFlag";
    case BRepCheck_InvalidSameParameterFlag: return "InvalidSameParameterFlag";
    case BRepCheck_InvalidDegeneratedFlag: return "InvalidDegeneratedFlag";
    case BRepCheck_FreeEdge: return "FreeEdge";
    case BRepCheck_InvalidMultiConnexity: return "InvalidMultiConnexity";
    case BRepCheck_InvalidRange: return "InvalidRange";
    case BRepCheck_EmptyWire: return "EmptyWire";
    case BRepCheck_RedundantEdge: return "RedundantEdge";
    case BRepCheck_SelfIntersectingWire: return "SelfIntersectingWire";
    case BRepCheck_NoSurface: return "NoSurface";
    case BRepCheck_InvalidWire: return "InvalidWire";
    case BRepCheck_RedundantWire: return "RedundantWire";
    case BRepCheck_IntersectingWires: return "IntersectingWires";
    case BRepCheck_InvalidImbricationOfWires: return "InvalidImbricationOfWires";
    case BRepCheck_EmptyShell: return "EmptyShell";
    case BRepCheck_RedundantFace: return "RedundantFace";
    case BRepCheck_InvalidImbricationOfShells: return "InvalidImbricationOfShells";
    case BRepCheck_UnorientableShape: return "UnorientableShape";
    case BRepCheck_NotClosed: return "NotClosed";
    case BRepCheck_NotConnected: return "NotConnected";
    case BRepCheck_SubshapeNotInShape: return "SubshapeNotInShape";
    case BRepCheck_BadOrientation: return "BadOrientation";
    case BRepCheck_BadOrientationOfSubshape: return "BadOrientationOfSubshape";
    case BRepCheck_InvalidPolygonOnTriangulation: return "InvalidPolygonOnTriangulation";
    case BRepCheck_InvalidToleranceValue: return "InvalidToleranceValue";
    case BRepCheck_EnclosedRegion: return "EnclosedRegion";
    case BRepCheck_CheckFail: return "CheckFail";
  }
  return "Unknown";
}

void print_status_list(const NCollection_List<BRepCheck_Status>& theList)
{
  bool aFirst = true;
  for (NCollection_List<BRepCheck_Status>::Iterator it(theList); it.More(); it.Next())
  {
    if (!aFirst)
    {
      std::cout << ",";
    }
    aFirst = false;
    std::cout << status_name(it.Value());
  }
  if (aFirst)
  {
    std::cout << "-";
  }
}

} // namespace

// `--statusdump`: `BRepCheck_Analyzer` verdict per sub-shape, the OCCT half of
// the port's `record_dump --statuses`. `BRepCheck_Result` keeps one status list
// for the shape itself (`Status()`) and one per context shape
// (`StatusOnShape(ctx)`); the face-context list is where
// `BRepCheck_Edge::InContext` / `BRepCheck_Wire::InContext` record
// `InvalidCurveOnSurface` / `SelfIntersectingWire`, so both are printed:
//   VALID <0|1>
//   STATUS type=<..> n=<k> min=<list> [ctx=<type>:<list> ...]
int runStatusDump(const TopoDS_Shape& theShape)
{
  BRepCheck_Analyzer aCheck(theShape);
  std::cout << "VALID " << (aCheck.IsValid() ? 1 : 0) << std::endl;
  TopTools_IndexedMapOfShape aMap;
  TopExp::MapShapes(theShape, aMap);
  for (int i = 1; i <= aMap.Extent(); ++i)
  {
    const TopoDS_Shape&               aSub    = aMap(i);
    const occ::handle<BRepCheck_Result>& aResult = aCheck.Result(aSub);
    if (aResult.IsNull())
    {
      continue;
    }
    std::cout << "STATUS type=" << shape_type_name(aSub.ShapeType()) << " n=" << i
              << " min=";
    print_status_list(aResult->Status());
    aResult->InitContextIterator();
    for (; aResult->MoreShapeInContext(); aResult->NextShapeInContext())
    {
      std::cout << " ctx=" << shape_type_name(aResult->ContextualShape().ShapeType()) << ":";
      print_status_list(aResult->StatusOnShape());
    }
    // TEMP T-106: a failing face needs a geometry key to be paired with the
    // port's record line, so print its bbox when the face itself is flagged.
    if (aSub.ShapeType() == TopAbs_FACE && !aResult->Status().IsEmpty())
    {
      Bnd_Box aBox;
      BRepBndLib::Add(TopoDS::Face(aSub), aBox, false);
      if (!aBox.IsVoid())
      {
        double v[6] = {0, 0, 0, 0, 0, 0};
        aBox.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
        std::cout << std::fixed << std::setprecision(6) << " bbox=(" << v[0] << "," << v[1] << ","
                  << v[2] << ")-(" << v[3] << "," << v[4] << "," << v[5] << ")";
      }
    }
    std::cout << std::endl;
  }
  return 0;
}

// `--wirechecks`: the four sub-checks `BRepCheck_Wire::InContext(face)` runs
// (`BRepCheck_Wire.cxx:228-254`), printed per wire so the port can be aligned
// check by check. `Minimum()` runs first because the constructor leaves
// `myGctrl` false and `SelfIntersect` is skipped in that state (`cxx:120-127`,
// `:130-132`).
int runWireChecks(const TopoDS_Shape& theShape)
{
  int aFaceIdx = 0;
  for (TopExp_Explorer aFaceExp(theShape, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next(), ++aFaceIdx)
  {
    const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
    int                aWireIdx = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next(), ++aWireIdx)
    {
      const TopoDS_Wire& aWire = TopoDS::Wire(aWireExp.Current());
      BRepCheck_Wire     aCheck(aWire);
      aCheck.Minimum();
      TopoDS_Edge aE1, aE2;
      const BRepCheck_Status aSelf = aCheck.SelfIntersect(aFace, aE1, aE2, false);
      const BRepCheck_Status aClosed = aCheck.Closed(false);
      const BRepCheck_Status aOrientation = aCheck.Orientation(aFace, false);
      const BRepCheck_Status aClosed2d = aCheck.Closed2d(aFace, false);
      std::cout << "WIRECHECK face=" << aFaceIdx << " wire=" << aWireIdx
                << " self=" << status_name(aSelf) << " closed=" << status_name(aClosed)
                << " orient=" << status_name(aOrientation)
                << " closed2d=" << status_name(aClosed2d);
      if (!aE1.IsNull())
      {
        std::cout << " e1=1";
      }
      if (!aE2.IsNull())
      {
        std::cout << " e2=1";
      }
      // A failing pair is only actionable with its 2D data, so the face bbox
      // and the per-edge pcurve identity are printed with it.
      if (aSelf == BRepCheck_SelfIntersectingWire)
      {
        Bnd_Box aBox;
        BRepBndLib::Add(aFace, aBox, false);
        if (!aBox.IsVoid())
        {
          double v[6] = {0, 0, 0, 0, 0, 0};
          aBox.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
          std::cout << std::fixed << std::setprecision(6) << " bbox=(" << v[0] << "," << v[1] << ","
                    << v[2] << ")-(" << v[3] << "," << v[4] << "," << v[5] << ")";
        }
        std::cout << std::defaultfloat;
        for (TopoDS_Iterator anEdgeIt(aWire); anEdgeIt.More(); anEdgeIt.Next())
        {
          const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeIt.Value());
          double             aF = 0.0, aL = 0.0;
          const occ::handle<Geom2d_Curve> aPc = BRep_Tool::CurveOnSurface(anEdge, aFace, aF, aL);
          gp_Pnt2d aPf, aPl;
          BRep_Tool::UVPoints(anEdge, aFace, aPf, aPl);
          std::cout << std::setprecision(17) << "\n  edge range=[" << aF << "," << aL << "] pcurve="
                    << (aPc.IsNull() ? 0 : aPc->DynamicType()->Name())
                    << " uv=(" << aPf.X() << "," << aPf.Y() << ")-(" << aPl.X() << "," << aPl.Y()
                    << ") verts=";
          for (TopExp_Explorer aVtxExp(anEdge, TopAbs_VERTEX); aVtxExp.More(); aVtxExp.Next())
          {
            const TopoDS_Vertex& aVtx = TopoDS::Vertex(aVtxExp.Current());
            const gp_Pnt         pv = BRep_Tool::Pnt(aVtx);
            std::cout << "[" << pv.X() << "," << pv.Y() << "," << pv.Z()
                      << " tol=" << BRep_Tool::Tolerance(aVtx) << "]";
          }
          std::cout << std::defaultfloat;
        }
      }
      std::cout << std::endl;
    }
  }
  return 0;
}

// `--facepc x0 y0 z0 x1 y1 z1`: dump the pcurve of every edge of the face whose
// 3D bbox matches the given one, so two writers' output for the same face can
// be compared directly. Prints the surface type, then per edge: pcurve type
// (with circle center/radius when analytic), edge range, UV endpoints, 3D curve
// type and the vertices with their tolerances.
int runFacePc(const TopoDS_Shape& theShape, const double* theBox, const double theTol)
{
  for (TopExp_Explorer aFaceExp(theShape, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
    Bnd_Box            aBox;
    BRepBndLib::Add(aFace, aBox, false);
    if (aBox.IsVoid())
    {
      continue;
    }
    double v[6] = {0, 0, 0, 0, 0, 0};
    aBox.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
    bool aMatch = true;
    for (int i = 0; i < 6; ++i)
    {
      if (std::abs(v[i] - theBox[i]) > theTol)
      {
        aMatch = false;
        break;
      }
    }
    if (!aMatch)
    {
      continue;
    }
    BRepAdaptor_Surface    aSurf(aFace, false);
    TopExp_Explorer        aWireExp(aFace, TopAbs_WIRE);
    std::cout << "FACEPC surface=" << aSurf.GetType() << " wires=" << (aWireExp.More() ? 1 : 0)
              << std::endl;
    for (; aWireExp.More(); aWireExp.Next())
    {
      for (TopoDS_Iterator anEdgeIt(aWireExp.Current()); anEdgeIt.More(); anEdgeIt.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeIt.Value());
        double             aF = 0.0, aL = 0.0;
        occ::handle<Geom2d_Curve> aPc = BRep_Tool::CurveOnSurface(anEdge, aFace, aF, aL);
        gp_Pnt2d aPf, aPl;
        BRep_Tool::UVPoints(anEdge, aFace, aPf, aPl);
        std::cout << std::setprecision(17) << "  edge range=[" << aF << "," << aL << "] pcurve="
                  << (aPc.IsNull() ? "null" : aPc->DynamicType()->Name());
        occ::handle<Geom2d_Curve> aBasis = aPc;
        if (!aPc.IsNull() && aPc->IsKind(STANDARD_TYPE(Geom2d_TrimmedCurve)))
        {
          aBasis = occ::down_cast<Geom2d_TrimmedCurve>(aPc)->BasisCurve();
        }
        if (!aBasis.IsNull() && aBasis->IsKind(STANDARD_TYPE(Geom2d_BSplineCurve)))
        {
          const occ::handle<Geom2d_BSplineCurve> aBS = occ::down_cast<Geom2d_BSplineCurve>(aBasis);
          std::cout << " deg=" << aBS->Degree() << " npoles=" << aBS->NbPoles()
                    << " nknots=" << aBS->NbKnots();
        }
        if (!aPc.IsNull() && aPc->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
        {
          const occ::handle<Geom2d_Circle> aCircle = occ::down_cast<Geom2d_Circle>(aPc);
          const gp_Circ2d&                 aC = aCircle->Circ2d();
          std::cout << " center=(" << aC.Location().X() << "," << aC.Location().Y()
                    << ") r=" << aC.Radius();
        }
        // Max deviation between the pcurve's image on the surface and the 3D
        // curve, i.e. the port's `PCURVE_DEV` line: a pcurve that does not
        // reproduce the edge geometry shows up here in one number.
        if (!aPc.IsNull())
        {
          BRepAdaptor_Curve aC3(anEdge);
          BRepAdaptor_Surface aS3(aFace, false);
          const double aC1 = aC3.FirstParameter();
          const double aC2End = aC3.LastParameter();
          double aMaxDev = 0.0;
          double aAt = aC1;
          for (int k = 0; k <= 32; ++k)
          {
            const double t = aC1 + (aC2End - aC1) * (double)k / 32.0;
            const gp_Pnt aP3 = aC3.Value(t);
            const gp_Pnt2d aUV = aPc->Value(t);
            const gp_Pnt aPS = aS3.Value(aUV.X(), aUV.Y());
            const double d = aP3.Distance(aPS);
            if (d > aMaxDev)
            {
              aMaxDev = d;
              aAt = t;
            }
          }
          std::cout << " dev=" << aMaxDev << " at=" << aAt;
        }
        std::cout << " uv=(" << aPf.X() << "," << aPf.Y() << ")-(" << aPl.X() << "," << aPl.Y()
                  << ")";
        double aCF = 0.0, aCL = 0.0;
        TopLoc_Location aLoc;
        const occ::handle<Geom_Curve> aC3d = BRep_Tool::Curve(anEdge, aLoc, aCF, aCL);
        std::cout << " c3d=" << (aC3d.IsNull() ? "null" : aC3d->DynamicType()->Name())
                  << " c3drange=[" << aCF << "," << aCL << "] verts=";
        for (TopExp_Explorer aVtxExp(anEdge, TopAbs_VERTEX); aVtxExp.More(); aVtxExp.Next())
        {
          const TopoDS_Vertex& aVtx = TopoDS::Vertex(aVtxExp.Current());
          const gp_Pnt         pv = BRep_Tool::Pnt(aVtx);
          std::cout << "[" << pv.X() << "," << pv.Y() << "," << pv.Z()
                    << " tol=" << BRep_Tool::Tolerance(aVtx) << "]";
        }
        std::cout << std::endl;
      }
    }
    std::cout << std::defaultfloat;
  }
  return 0;
}
