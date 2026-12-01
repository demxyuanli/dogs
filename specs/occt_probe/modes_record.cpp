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
#include <BRepTools.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <gp.hxx>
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
#include <map>
#include <sstream>
#include <vector>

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

// Per-type occurrence census: a plain `TopoDS_Iterator` walk, so a sub-shape
// shared by several parents counts once per use. `count_of_type` above is the
// distinct census; the difference between the two is the sub-shape sharing the
// shape carries, i.e. what a writer reuses when it binds its results per TShape.
void count_occurrences(const TopoDS_Shape& theShape,
                       int                 theOut[TopAbs_SHAPE + 1])
{
  if (theShape.IsNull())
  {
    return;
  }
  const int aType = int(theShape.ShapeType());
  if (aType >= 0 && aType <= int(TopAbs_SHAPE))
  {
    ++theOut[aType];
  }
  for (TopoDS_Iterator anIt(theShape); anIt.More(); anIt.Next())
  {
    count_occurrences(anIt.Value(), theOut);
  }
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
  {
    int aOcc[TopAbs_SHAPE + 1] = {0};
    count_occurrences(theShape, aOcc);
    anOut << "SHARING"
          << " V=" << aOcc[int(TopAbs_VERTEX)]
          << " E=" << aOcc[int(TopAbs_EDGE)]
          << " W=" << aOcc[int(TopAbs_WIRE)]
          << " F=" << aOcc[int(TopAbs_FACE)]
          << " SH=" << aOcc[int(TopAbs_SHELL)]
          << " SO=" << aOcc[int(TopAbs_SOLID)]
          << " CS=" << aOcc[int(TopAbs_COMPSOLID)]
          << " C=" << aOcc[int(TopAbs_COMPOUND)] << "\n";
  }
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

// `--uvof <x1> <y1> <z1> <x2> <y2> <z2> <px> <py> <pz> <preci>`: the projection
// oracle for one 3D point on the face with that bbox - `ShapeAnalysis_Surface::
// ValueOfUV` (`ShapeAnalysis_Surface.cxx:1245-1515`) plus the ordered
// `Extrema_ExtPS` solution list it selects `indMin` from (`cxx:1354-1372`).
int runUvOf(const TopoDS_Shape& theShape, const double* theBox, const double* theP,
            const double thePreci)
{
  int aHits = 0;
  for (TopExp_Explorer fe(theShape, TopAbs_FACE); fe.More(); fe.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(fe.Current());
    double             aBB[6];
    bbox_of(aFace, aBB);
    bool aMatch = true;
    for (int k = 0; k < 6; ++k)
    {
      const double aSpan = std::abs(theBox[k]) + 1.0;
      if (std::abs(aBB[k] - theBox[k]) > 1.e-4 * aSpan)
      {
        aMatch = false;
        break;
      }
    }
    if (!aMatch)
    {
      continue;
    }
    ++aHits;
    const gp_Pnt aP(theP[0], theP[1], theP[2]);
    ShapeAnalysis_Surface aSAS(BRep_Tool::Surface(aFace));
    const gp_Pnt2d aUV = aSAS.ValueOfUV(aP, thePreci);
    std::cout.precision(17);
    std::cout << "UVOF bbox_match=1 valueofuv=(" << aUV.X() << "," << aUV.Y()
              << ") gap=" << aSAS.Gap() << std::endl;
    BRepAdaptor_Surface aAdapt(aFace, false);
    Extrema_ExtPS anExt(aP, aAdapt, Precision::PConfusion(), Precision::PConfusion(),
                        Extrema_ExtFlag_MIN);
    std::cout << "UVOF nbext=" << (anExt.IsDone() ? anExt.NbExt() : 0) << std::endl;
    for (int i = 1; i <= (anExt.IsDone() ? anExt.NbExt() : 0); ++i)
    {
      double aU = 0., aV = 0.;
      anExt.Point(i).Parameter(aU, aV);
      std::cout << "UVOF sol[" << i << "] uv=(" << aU << "," << aV
                << ") d2=" << anExt.SquareDistance(i) << std::endl;
    }
    {
      // The window `ValueOfUV` really searches: `Bounds` widened by
      // `du = min(myUDelt, UResolution(preci))` (`ShapeAnalysis_Surface.cxx:1340-1352`).
      // Forcing `IsUClosed` / `IsVClosed` first (`cxx:1332-1338`) rewrites
      // `myUDelt` / `myVDelt`, which is why this runs before `Bounds`.
      aSAS.IsUClosed(thePreci);
      aSAS.IsVClosed(thePreci);
      double aUf = 0., aUl = 0., aVf = 0., aVl = 0.;
      aSAS.Bounds(aUf, aUl, aVf, aVl);
      const double aDu = aAdapt.UResolution(thePreci);
      const double aDv = aAdapt.VResolution(thePreci);
      // `myUDelt` starts at 0.01 (`ShapeAnalysis_Surface.cxx:106-107`) and
      // `IsUClosed` / `IsVClosed` (`cxx:672`) rewrites it; a closed direction
      // gets a zero delta, which is what `du = min(myUDelt, UResolution)` sees.
      std::cout.precision(17);
      const double aWinDu = aSAS.IsUClosed(thePreci) ? 0. : aDu;
      const double aWinDv = aSAS.IsVClosed(thePreci) ? 0. : aDv;
      std::cout << "UVOF closed=(" << aSAS.IsUClosed(thePreci) << ","
                << aSAS.IsVClosed(thePreci) << ") windelta=(" << aWinDu << "," << aWinDv
                << ")" << std::endl;
      std::cout << "UVOF bounds=([" << aUf << "," << aUl << "],[" << aVf << "," << aVl
                << "]) res=(" << aDu << "," << aDv << ")" << std::endl;
      if (aAdapt.GetType() == GeomAbs_BSplineSurface)
      {
        occ::handle<Geom_BSplineSurface> aBspl = aAdapt.BSpline();
        double                           aUr = 0., aVr = 0.;
        aBspl->Resolution(thePreci, aUr, aVr);
        std::cout << "UVOF bsurf rational=(" << aBspl->IsURational() << ","
                  << aBspl->IsVRational() << ") deg=(" << aBspl->UDegree() << ","
                  << aBspl->VDegree() << ") npoles=(" << aBspl->NbUPoles() << ","
                  << aBspl->NbVPoles() << ") resolution=(" << aUr << "," << aVr << ")"
                  << " wmin=" << [&]() {
                       double aW = 1.e300;
                       for (int i = 1; i <= aBspl->NbUPoles(); ++i)
                         for (int j = 1; j <= aBspl->NbVPoles(); ++j)
                           aW = std::min(aW, aBspl->Weight(i, j));
                       return aW;
                     }()
                  << " wmax=" << [&]() {
                       double aW = 0.;
                       for (int i = 1; i <= aBspl->NbUPoles(); ++i)
                         for (int j = 1; j <= aBspl->NbVPoles(); ++j)
                           aW = std::max(aW, aBspl->Weight(i, j));
                       return aW;
                     }()
                  << std::endl;
      }
      Extrema_ExtPS aWin(aP, aAdapt, aUf - aWinDu, aUl + aWinDu, aVf - aWinDv, aVl + aWinDv,
                         Precision::PConfusion(), Precision::PConfusion(), Extrema_ExtFlag_MIN);
      std::cout << "UVOF win nbext=" << (aWin.IsDone() ? aWin.NbExt() : 0) << std::endl;
      for (int i = 1; i <= (aWin.IsDone() ? aWin.NbExt() : 0); ++i)
      {
        double aU = 0., aV = 0.;
        aWin.Point(i).Parameter(aU, aV);
        std::cout << "UVOF winsol[" << i << "] uv=(" << aU << "," << aV
                  << ") d2=" << aWin.SquareDistance(i) << std::endl;
      }
      // The port-derived window: `myUDelt` is `min(|ul-uf|/20, 0.5 UResolution(distmin))`
      // with `distmin` the minimum 3D gap between the U-boundary pole rows
      // (`cxx:767-786`), and `du = min(myUDelt, UResolution(preci))`.
      {
        double aMUDelt = std::abs(aUl - aUf) / 20.;
        double aMVDelt = std::abs(aVl - aVf) / 20.;
        if (aAdapt.GetType() == GeomAbs_BSplineSurface)
        {
          occ::handle<Geom_BSplineSurface> aBspl = aAdapt.BSpline();
          const int                        nbup  = aBspl->NbUPoles();
          const int                        nbvp  = aBspl->NbVPoles();
          double                           dminU = aBspl->Pole(1, 1).SquareDistance(aBspl->Pole(nbup, 1));
          for (int i = 2; i <= nbvp; ++i)
            dminU = std::min(dminU, aBspl->Pole(1, i).SquareDistance(aBspl->Pole(nbup, i)));
          double dminV = aBspl->Pole(1, 1).SquareDistance(aBspl->Pole(1, nbvp));
          for (int i = 2; i <= nbup; ++i)
            dminV = std::min(dminV, aBspl->Pole(i, 1).SquareDistance(aBspl->Pole(i, nbvp)));
          aMUDelt = std::min(aMUDelt, 0.5 * aAdapt.UResolution(std::sqrt(dminU)));
          aMVDelt = std::min(aMVDelt, 0.5 * aAdapt.VResolution(std::sqrt(dminV)));
        }
        std::cout.precision(17);
        std::cout << "UVOF mudelt=(" << aMUDelt << "," << aMVDelt << ")" << std::endl;
        for (int aMode = 0; aMode < 3; ++aMode)
        {
          double aDu2 = (aMode == 2) ? aDu : std::min(aMUDelt, aDu);
          double aDv2 = (aMode == 0) ? 0. : std::min(aMVDelt, aDv);
          Extrema_ExtPS aW2(aP, aAdapt, aUf - aDu2, aUl + aDu2, aVf - aDv2, aVl + aDv2,
                            Precision::PConfusion(), Precision::PConfusion(), Extrema_ExtFlag_MIN);
          std::cout << "UVOF mode" << aMode << " window=([" << aUf - aDu2 << "," << aUl + aDu2
                    << "],[" << aVf - aDv2 << "," << aVl + aDv2 << "]) nbext="
                    << (aW2.IsDone() ? aW2.NbExt() : 0) << std::endl;
          for (int i = 1; i <= (aW2.IsDone() ? aW2.NbExt() : 0); ++i)
          {
            double aU = 0., aV = 0.;
            aW2.Point(i).Parameter(aU, aV);
            std::cout << "  UVOF mode" << aMode << " sol[" << i << "] uv=(" << aU << "," << aV
                      << ") d2=" << aW2.SquareDistance(i) << std::endl;
          }
        }
      }
    }
  }
  std::cout << "UVOF hits=" << aHits << std::endl;
  return 0;
}


// `--lackone <faceIdx> <num>`: one junction of one face, printed with the same
// fields the port's `DOGS_LACKING_TRACE` line carries (`tol`, `ru`, `rv`,
// `tol2d`, `max2d`, `p2d1`, `p2d2`), so a `CheckLacking` disagreement can be
// read as a tolerance/resolution difference rather than a pcurve difference.
int runLackOne(const TopoDS_Shape& theShape, const int theIndex, const int theNum)
{
  std::vector<std::pair<std::string, TopoDS_Face>> aRows;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    const BRepAdaptor_Surface aAdaptor(aFace, Standard_False);
    GProp_GProps              aProps;
    BRepGProp::SurfaceProperties(aFace, aProps);
    int aWireCount = 0, anEdgeCount = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
    {
      ++aWireCount;
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        ++anEdgeCount;
      }
    }
    double aBox[6];
    bbox_of(aFace, aBox);
    std::ostringstream aText;
    aText << "FACE type=" << surface_type_name(aAdaptor.GetType())
          << " area=" << fmt_g17(aProps.Mass()) << " wires=" << aWireCount
          << " edges=" << anEdgeCount << " bbox=";
    for (int k = 0; k < 6; ++k)
    {
      aText << (k == 0 ? "" : " ") << fmt_f9(aBox[k]);
    }
    aRows.push_back({aText.str(), aFace});
  }
  std::sort(aRows.begin(),
            aRows.end(),
            [](const std::pair<std::string, TopoDS_Face>& a,
               const std::pair<std::string, TopoDS_Face>& b) { return a.first < b.first; });
  if (theIndex < 0 || theIndex >= (int)aRows.size())
  {
    std::printf("LACKONE idx=%d missing (n=%d)\n", theIndex, (int)aRows.size());
    return 0;
  }
  const TopoDS_Face& aFace = aRows[theIndex].second;
  std::printf("LACKONE idx=%d %s\n", theIndex, aRows[theIndex].first.c_str());
  std::vector<TopoDS_Edge> anEdges;
  for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
  {
    anEdges.push_back(TopoDS::Edge(anEdgeExp.Current()));
  }
  const int nb = (int)anEdges.size();
  TopoDS_Wire aWire;
  for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
  {
    aWire = TopoDS::Wire(aWireExp.Current());
    break;
  }
  ShapeAnalysis_Wire saw;
  saw.Load(aWire);
  saw.SetFace(aFace);
  saw.SetPrecision(0.);
  for (int i = 1; i <= nb; ++i)
  {
    gp_Pnt2d p1, p2;
    saw.CheckLacking(i, 0., p1, p2);
    const int n2 = i;
    const int n1 = (n2 > 1) ? n2 - 1 : nb;
    ShapeAnalysis_Edge      sae;
    const TopoDS_Edge&      e1 = anEdges[n1 - 1];
    const TopoDS_Edge&      e2 = anEdges[n2 - 1];
    const TopoDS_Vertex     v1 = sae.LastVertex(e1);
    const TopoDS_Vertex     v2 = sae.FirstVertex(e2);
    const double            t1 = BRep_Tool::Tolerance(v1);
    const double            t2 = BRep_Tool::Tolerance(v2);
    const double            tol = std::max(t1, t2);
    GeomAdaptor_Surface     aGS(BRep_Tool::Surface(aFace));
    const double            ru  = aGS.UResolution(1.e-7);
    const double            rv  = aGS.VResolution(1.e-7);
    const double            tol2d = 2. * std::max(aGS.UResolution(tol), aGS.VResolution(tol));
    const gp_Pnt pm  = saw.Surface()->Value(0.5 * (p1.XY() + p2.XY()));
    const gp_Pnt pv  = 0.5 * (BRep_Tool::Pnt(v1).XYZ() + BRep_Tool::Pnt(v2).XYZ());
    std::printf("JUNC num=%d nb=%d done=%d fail=%d check=%d max2d=%.6e tol2d=%.6e tol=%.6e "
                "t1=%.6e t2=%.6e ru=%.6e rv=%.6e deg2d=%d dist=%.6e p2d1=(%.9f,%.9f) "
                "p2d2=(%.9f,%.9f)\n",
                i,
                nb,
                saw.LastCheckStatus(ShapeExtend_DONE) ? 1 : 0,
                saw.LastCheckStatus(ShapeExtend_FAIL) ? 1 : 0,
                (int)aGS.GetType(),
                saw.MaxDistance2d(),
                tol2d,
                tol,
                t1,
                t2,
                ru,
                rv,
                saw.Surface()->IsDegenerated(p1, p2, 2. * tol, 10.) ? 1 : 0,
                pv.Distance(pm),
                p1.X(),
                p1.Y(),
                p2.X(),
                p2.Y());
  }
  return 0;
}

// `--lackrep`: per-junction `ShapeAnalysis_Wire::CheckLacking(i, 0.)` census of
// the read shape (port half: `record_dump <input> --lackrep`). `CheckLacking`
// does not depend on the wire tool's precision, only on the surface, the
// pcurves and the junction vertex tolerances, so the two files show whether the
// check already disagrees before `FixLacking` runs at all.
int runLackRep(const TopoDS_Shape& theShape)
{
  struct Row
  {
    std::string text;
    TopoDS_Face face;
  };
  std::vector<Row> aRows;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face&        aFace = TopoDS::Face(anExp.Current());
    const BRepAdaptor_Surface aAdaptor(aFace, Standard_False);
    GProp_GProps              aProps;
    BRepGProp::SurfaceProperties(aFace, aProps);
    int aWireCount = 0, anEdgeCount = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
    {
      ++aWireCount;
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        ++anEdgeCount;
      }
    }
    double aBox[6];
    bbox_of(aFace, aBox);
    std::ostringstream aText;
    aText << "FACE type=" << surface_type_name(aAdaptor.GetType())
          << " area=" << fmt_g17(aProps.Mass()) << " wires=" << aWireCount
          << " edges=" << anEdgeCount << " bbox=";
    for (int k = 0; k < 6; ++k)
    {
      aText << (k == 0 ? "" : " ") << fmt_f9(aBox[k]);
    }
    Row aRow;
    aRow.text = aText.str();
    aRow.face = aFace;
    aRows.push_back(aRow);
  }
  std::sort(aRows.begin(), aRows.end(),
            [](const Row& a, const Row& b) { return a.text < b.text; });

  int aJunctions = 0, aFail1 = 0, aFail2 = 0, aFail3 = 0, aWires = 0;

  for (int idx = 0; idx < (int)aRows.size(); ++idx)
  {
    const TopoDS_Face& aFace = aRows[idx].face;
    int                wi    = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More();
         aWireExp.Next(), ++wi)
    {
      const TopoDS_Wire aWire = TopoDS::Wire(aWireExp.Current());
      int               nb    = 0;
      for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        ++nb;
      }
      ++aWires;
      ShapeAnalysis_Wire saw;
      saw.Load(aWire);
      saw.SetFace(aFace);
      saw.SetPrecision(0.);
      // Junction data `ShapeFix_Wire::FixLacking`'s solution selector reads
      // (`ShapeFix_Wire.cxx:3716-3817`): the `IsDegenerated(p2d1,p2d2,2*tol,10)`
      // gate and the `dist = |mid(V1,V2) - surf(mid p2d)|` test.
      const TopoDS_Edge* aEdgeArr = nullptr;
      std::vector<TopoDS_Edge> anEdges;
      for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        anEdges.push_back(TopoDS::Edge(anEdgeExp.Current()));
      }
      (void)aEdgeArr;
      occ::handle<ShapeAnalysis_Surface> aSurf;
      if (!BRep_Tool::Surface(aFace).IsNull())
      {
        aSurf = new ShapeAnalysis_Surface(BRep_Tool::Surface(aFace));
      }
      for (int i = 1; i <= nb; ++i)
      {
        gp_Pnt2d p1, p2;
        saw.CheckLacking(i, 0., p1, p2);
        ++aJunctions;
        if (saw.LastCheckStatus(ShapeExtend_FAIL1))
        {
          ++aFail1;
        }
        if (saw.LastCheckStatus(ShapeExtend_FAIL2))
        {
          ++aFail2;
        }
        if (saw.LastCheckStatus(ShapeExtend_FAIL3))
        {
          ++aFail3;
        }
        if (!saw.LastCheckStatus(ShapeExtend_DONE))
        {
          continue;
        }
        const int n2 = i;
        const int n1 = (n2 > 1) ? n2 - 1 : nb;
        ShapeAnalysis_Edge sae;
        const TopoDS_Edge&  e1 = anEdges[n1 - 1];
        const TopoDS_Edge&  e2 = anEdges[n2 - 1];
        const TopoDS_Vertex v1 = sae.LastVertex(e1);
        const TopoDS_Vertex v2 = sae.FirstVertex(e2);
        if (v1.IsNull() || v2.IsNull() || aSurf.IsNull())
        {
          std::printf("LACK face=%d wi=%d i=%d nb=%d max2d=%.6e max3d=%.6e\n",
                      idx,
                      wi,
                      i,
                      nb,
                      saw.MaxDistance2d(),
                      saw.MaxDistance3d());
          continue;
        }
        const double tol  = std::max(BRep_Tool::Tolerance(v1), BRep_Tool::Tolerance(v2));
        const gp_Pnt pa   = aSurf->Value(p1);
        const gp_Pnt pb   = aSurf->Value(p2);
        const gp_Pnt pm   = aSurf->Value(0.5 * (p1.XY() + p2.XY()));
        const double chord =
          std::max(pa.Distance(pb), std::max(pm.Distance(pa), pm.Distance(pb)));
        const int    deg2d = aSurf->IsDegenerated(p1, p2, 2. * tol, 10.) ? 1 : 0;
        const gp_Pnt pv    = 0.5 * (BRep_Tool::Pnt(v1).XYZ() + BRep_Tool::Pnt(v2).XYZ());
        const double dist  = pv.Distance(pm);
        std::printf("LACK face=%d wi=%d i=%d nb=%d max2d=%.6e max3d=%.6e tol=%.6e deg2d=%d "
                    "chord=%.6e dist=%.6e t1=%.6e t2=%.6e p1=(%.9f,%.9f) p2=(%.9f,%.9f) "
                    "pv=(%.9f,%.9f,%.9f) pm=(%.9f,%.9f,%.9f)\n",
                    idx,
                    wi,
                    i,
                    nb,
                    saw.MaxDistance2d(),
                    saw.MaxDistance3d(),
                    tol,
                    deg2d,
                    chord,
                    dist,
                    BRep_Tool::Tolerance(e1),
                    BRep_Tool::Tolerance(e2),
                    p1.X(),
                    p1.Y(),
                    p2.X(),
                    p2.Y(),
                    pv.X(),
                    pv.Y(),
                    pv.Z(),
                    pm.X(),
                    pm.Y(),
                    pm.Z());
      }
    }
  }
  std::fprintf(stderr,
               "LACKREP faces=%d wires=%d junctions=%d fail1=%d fail2=%d fail3=%d\n",
               (int)aRows.size(),
               aWires,
               aJunctions,
               aFail1,
               aFail2,
               aFail3);
  return 0;
}

// `--facedges <n>`: per-wire edge dump of the n-th `FACE` row of the RECORD
// face table (rows sorted as text, same index the parity diff prints). The
// port half is `record_dump <input> --facedges <n>`, so a `FACE[n] edges`
// STRUCT cell can be opened up on both sides: `eid` is the `TopExp::MapShapes`
// edge index, so equal ids on two occurrences mean one shared edge (a seam or
// a common boundary), and `use` counts the face-wire occurrences of it.
int runFaceEdges(const TopoDS_Shape& theShape, const int theIndex)
{
  struct Row
  {
    std::string  text;
    TopoDS_Face  face;
  };
  std::vector<Row> aRows;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    Row                aRow;
    aRow.face = aFace;
    const BRepAdaptor_Surface aAdaptor(aFace, Standard_False);
    GProp_GProps              aProps;
    BRepGProp::SurfaceProperties(aFace, aProps);
    int aWireCount = 0, anEdgeCount = 0;
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
    {
      ++aWireCount;
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        ++anEdgeCount;
      }
    }
    double aBox[6];
    bbox_of(aFace, aBox);
    std::ostringstream aText;
    aText << "FACE type=" << surface_type_name(aAdaptor.GetType())
          << " area=" << fmt_g17(aProps.Mass()) << " wires=" << aWireCount
          << " edges=" << anEdgeCount << " bbox=";
    for (int k = 0; k < 6; ++k)
    {
      aText << (k == 0 ? "" : " ") << fmt_f9(aBox[k]);
    }
    aRow.text = aText.str();
    aRows.push_back(aRow);
  }
  std::sort(aRows.begin(), aRows.end(),
            [](const Row& a, const Row& b) { return a.text < b.text; });
  if (theIndex < 0 || theIndex >= (int)aRows.size())
  {
    std::printf("FACEDGES idx=%d missing (n=%d)\n", theIndex, (int)aRows.size());
    return 0;
  }

  TopTools_IndexedMapOfShape anEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  std::map<int, int> aUse;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    for (TopExp_Explorer aWireExp(anExp.Current(), TopAbs_WIRE); aWireExp.More();
         aWireExp.Next())
    {
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        ++aUse[anEdges.FindIndex(anEdgeExp.Current())];
      }
    }
  }

  const Row& aRow = aRows[theIndex];
  std::printf("FACEDGES idx=%d %s\n", theIndex, aRow.text.c_str());
  int wi = 0;
  for (TopExp_Explorer aWireExp(aRow.face, TopAbs_WIRE); aWireExp.More();
       aWireExp.Next(), ++wi)
  {
    const TopoDS_Wire aWire = TopoDS::Wire(aWireExp.Current());
    int               nEdge = 0;
    for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
    {
      ++nEdge;
    }
    std::printf("  WIRE wi=%d closed=%d edges=%d\n", wi, aWire.Closed() ? 1 : 0, nEdge);
    int ei = 0;
    for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More();
         anEdgeExp.Next(), ++ei)
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
      BRepAdaptor_Curve  aCurve(anEdge);
      char               aKind[64];
      const GeomAbs_CurveType aType = aCurve.GetType();
      if (aType == GeomAbs_Line)
      {
        std::snprintf(aKind, sizeof(aKind), "line");
      }
      else if (aType == GeomAbs_Circle)
      {
        std::snprintf(aKind, sizeof(aKind), "circle");
      }
      else if (aType == GeomAbs_BSplineCurve)
      {
        std::snprintf(aKind, sizeof(aKind), "bspline(np=%d)",
                      aCurve.BSpline()->NbPoles());
      }
      else
      {
        std::snprintf(aKind, sizeof(aKind), "other(%d)", (int)aType);
      }
      double f = 0., l = 0.;
      BRep_Tool::Range(anEdge, f, l);
      const int aEid = anEdges.FindIndex(anEdge);
      TopTools_IndexedMapOfShape aVerts;
      TopExp::MapShapes(anEdge, TopAbs_VERTEX, aVerts);
      std::printf("    E ei=%d eid=%d use=%d ori=%d closed=%d deg=%d tol=%.3e kind=%s "
                  "range=(%.12f,%.12f) verts=%d",
                  ei,
                  aEid,
                  aUse[aEid],
                  (int)anEdge.Orientation(),
                  anEdge.Closed() ? 1 : 0,
                  BRep_Tool::Degenerated(anEdge) ? 1 : 0,
                  BRep_Tool::Tolerance(anEdge),
                  aKind,
                  f,
                  l,
                  (int)aVerts.Extent());
      for (TopExp_Explorer aVertExp(anEdge, TopAbs_VERTEX); aVertExp.More(); aVertExp.Next())
      {
        const TopoDS_Vertex aV = TopoDS::Vertex(aVertExp.Current());
        const gp_Pnt        aP = BRep_Tool::Pnt(aV);
        std::printf(" (%.9f,%.9f,%.9f) vt=%.3e", aP.X(), aP.Y(), aP.Z(),
                    BRep_Tool::Tolerance(aV));
      }
      std::printf("\n");
      // Pcurve representation on this face, read exactly the way
      // `ShapeAnalysis_Edge::PCurve(edge, face, ..., orient=true)` reads it
      // (surface+location overload, range swapped for a REVERSED edge), so the
      // 2D junction points can be compared with the port's `check_lacking`.
      TopLoc_Location             aLoc;
      const occ::handle<Geom_Surface>& aFaceSurf = BRep_Tool::Surface(aRow.face, aLoc);
      if (!aFaceSurf.IsNull())
      {
        ShapeAnalysis_Edge        sae;
        occ::handle<Geom2d_Curve> aC2d;
        double                    aF = 0., aL = 0.;
        const bool ok = sae.PCurve(anEdge, aFaceSurf, aLoc, aC2d, aF, aL, true);
        if (ok && !aC2d.IsNull())
        {
          const Geom2dAdaptor_Curve anAd(aC2d);
          const gp_Pnt2d            aP1 = aC2d->Value(aF);
          const gp_Pnt2d            aP2 = aC2d->Value(aL);
          std::printf("      PC type=%d range=(%.12f,%.12f) d0a=(%.9f,%.9f) "
                      "d0b=(%.9f,%.9f)\n",
                      (int)anAd.GetType(),
                      aF,
                      aL,
                      aP1.X(),
                      aP1.Y(),
                      aP2.X(),
                      aP2.Y());
        }
        else
        {
          std::printf("      PC null ok=%d\n", ok ? 1 : 0);
        }
      }
    }
  }
  return 0;
}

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
  std::cout << std::setprecision(17);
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
  anOut << "SHARING V=0 E=0 W=0 F=0 SH=0 SO=0 CS=0 C=0\n";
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
{  for (TopExp_Explorer aFaceExp(theShape, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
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
    {
      double aU1 = 0, aU2 = 0, aV1 = 0, aV2 = 0;
      BRepTools::UVBounds(aFace, aU1, aU2, aV1, aV2);
      std::cout.precision(17);
      std::cout << "UVBOUNDS U=[" << aU1 << "," << aU2 << "] V=[" << aV1 << "," << aV2 << "]"
                << std::endl;
    }
    {
      occ::handle<Geom_Surface> aGS = BRep_Tool::Surface(aFace);
      double                    bU1 = 0, bU2 = 0, bV1 = 0, bV2 = 0;
      aGS->Bounds(bU1, bU2, bV1, bV2);
      std::cout.precision(17);
      std::cout << "SURFDESC " << aGS->DynamicType()->Name() << " Up=" << aGS->IsUPeriodic()
                << " Vp=" << aGS->IsVPeriodic() << " Uc=" << aGS->IsUClosed()
                << " Vc=" << aGS->IsVClosed() << " Bounds=([" << bU1 << "," << bU2 << "],["
                << bV1 << "," << bV2 << "])" << std::endl;
      occ::handle<Geom_Surface> aBS = aGS;
      if (aGS->DynamicType() == STANDARD_TYPE(Geom_RectangularTrimmedSurface))
      {
        aBS = occ::down_cast<Geom_RectangularTrimmedSurface>(aGS)->BasisSurface();
        std::cout.precision(17);
        std::cout << "SURFDESC BASIS " << aBS->DynamicType()->Name() << " Up=" << aBS->IsUPeriodic()
                  << " Vp=" << aBS->IsVPeriodic() << " Uc=" << aBS->IsUClosed()
                  << " Vc=" << aBS->IsVClosed() << std::endl;
      }
      if (aBS->DynamicType() == STANDARD_TYPE(Geom_BSplineSurface))
      {
        const occ::handle<Geom_BSplineSurface> aB = occ::down_cast<Geom_BSplineSurface>(aBS);
        double                                cU1 = 0, cU2 = 0, cV1 = 0, cV2 = 0;
        aB->Bounds(cU1, cU2, cV1, cV2);
        std::cout.precision(17);
        std::cout << "SURFDESC BSP degUV=(" << aB->UDegree() << "," << aB->VDegree()
                  << ") npoles=(" << aB->NbUPoles() << "," << aB->NbVPoles() << ") nknots=("
                  << aB->NbUKnots() << "," << aB->NbVKnots() << ") Bounds=([" << cU1 << "," << cU2
                  << "],[" << cV1 << "," << cV2 << "])" << std::endl;
        for (int k = 1; k <= aB->NbVKnots(); ++k)
        {
          std::cout.precision(17);
          std::cout << "SURFDESC VKNOT " << k << " " << aB->VKnot(k) << " mult="
                    << aB->VMultiplicity(k) << std::endl;
        }
      }
    }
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
        {
          // `isBSplineCurveInvalid` (`ShapeConstruct_ProjectCurveOnSurface.cxx:428-517`)
          // replayed verbatim: the per-knot parameterization speed coefficients
          // and the max/min quotient that decides `PerformByProjLib` over
          // `getLine` / `approxPCurve`.
          occ::handle<Geom_Curve> aCC = BRep_Tool::Curve(anEdge, aF, aL);
          occ::handle<Geom_BSplineCurve> aBS;
          while (!aCC.IsNull() && aCC->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
          {
            aCC = occ::down_cast<Geom_TrimmedCurve>(aCC)->BasisCurve();
          }
          if (!aCC.IsNull() && aCC->IsKind(STANDARD_TYPE(Geom_BSplineCurve)))
          {
            aBS = occ::down_cast<Geom_BSplineCurve>(aCC);
          }
          if (!aBS.IsNull())
          {
            double aFirstParam = aF;
            double aLastParam  = aL;
            int    anIdx       = 1;
            for (; anIdx <= aBS->NbKnots() && aFirstParam < aL; anIdx++)
            {
              if (aBS->Knot(anIdx) > aF)
              {
                break;
              }
            }
            GeomAdaptor_Curve            aAdapt(aCC);
            double                       aMinParSpeed = Precision::Infinite();
            NCollection_Sequence<double> aCoeffs;
            std::cout << " bsinv knots=" << aBS->NbKnots() << " startIdx=" << anIdx;
            for (; anIdx <= aBS->NbKnots() && aFirstParam < aL; anIdx++)
            {
              aLastParam         = std::min(aL, aBS->Knot(anIdx));
              int aNbIntPnts      = 22;
              if (anIdx > 1)
              {
                const double aLenThres = 1.0e-2;
                const double aLenRatio =
                  (aLastParam - aFirstParam) / (aBS->Knot(anIdx) - aBS->Knot(anIdx - 1));
                if (aLenRatio < aLenThres)
                {
                  aNbIntPnts = int(aLenRatio / aLenThres * aNbIntPnts);
                  if (aNbIntPnts < 2)
                  {
                    aNbIntPnts = 2;
                  }
                }
              }
              const double aStep = (aLastParam - aFirstParam) / (aNbIntPnts - 1);
              gp_Pnt       p3d1, p3d2;
              aAdapt.D0(aFirstParam, p3d1);
              double aLength3d = 0.0;
              for (int anIntIdx = 1; anIntIdx < aNbIntPnts; anIntIdx++)
              {
                const double aParam = aFirstParam + aStep * anIntIdx;
                aAdapt.D0(aParam, p3d2);
                const double aDist = p3d2.Distance(p3d1);
                aLength3d += aDist;
                p3d1 = p3d2;
                aMinParSpeed = std::min(aMinParSpeed, aDist / aStep);
              }
              const double aCoeff = aLength3d / (aLastParam - aFirstParam);
              std::cout.precision(17);
              std::cout << " k" << anIdx << "=[" << aFirstParam << "," << aLastParam
                        << "] n=" << aNbIntPnts << " coeff=" << aCoeff;
              if (std::abs(aCoeff) > gp::Resolution())
              {
                aCoeffs.Append(aCoeff);
              }
              aFirstParam = aLastParam;
            }
            double anEvenly = 0.0;
            if (aCoeffs.Size() > 0)
            {
              anEvenly = *std::max_element(aCoeffs.begin(), aCoeffs.end())
                         / *std::min_element(aCoeffs.begin(), aCoeffs.end());
            }
            std::cout.precision(17);
            std::cout << " evenly=" << anEvenly << " minSpeed=" << aMinParSpeed
                      << " invalid=" << (anEvenly > 1500.0 && aMinParSpeed > Precision::Confusion())
                      << " tol=" << BRep_Tool::Tolerance(anEdge);
          }
        }
        {
          double eU1 = 0, eU2 = 0, eV1 = 0, eV2 = 0;
          BRepTools::UVBounds(aFace, anEdge, eU1, eU2, eV1, eV2);
          std::cout << " edgeuv=([" << eU1 << "," << eU2 << "],[" << eV1 << "," << eV2 << "])";
        }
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
