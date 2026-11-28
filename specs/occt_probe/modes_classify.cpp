// `argv[2]` modes: `--fcls2d`, `--cylall`, `--cylface`, `--cyl` / `--sph`,
// `--facek`, `--infsolid`, `--infprobe`.
#include "occt_probe_common.h"
// `--infsolid`: the `ShapeFix_Solid` single-shell gate (`ShapeFix_Solid.cxx:528-541`)
// and `SolidFromShell`'s infinite-point verdict (`:655-702`).
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeAnalysis_Shell.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
// `--infprobe`: `BRepClass3d_SClassifier::PerformInfinitePoint` (`:82-199`).
#include <BRepAdaptor_Curve.hxx>
#include <Extrema_ExtCC.hxx>
#include <Extrema_ExtPElC.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_Line.hxx>
#include <NCollection_UBTree.hxx>
#include <NCollection_Sequence.hxx>
#include <BRepClass3d_SolidExplorer.hxx>
#include <math_BullardGenerator.hxx>
#include <IntCurvesFace_Intersector.hxx>
#include <IntCurveSurface_TransitionOnCurve.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Surface.hxx>
#include <ElCLib.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

// Copy of `BRepClass3d_BndBoxTreeSelectorLine` (`BRepClass3d_BndBoxTree.cxx:75-156`,
// `hxx:60-140`): `Accept` is not exported from TKTopAlgo, so the probe rebuilds
// the selector to expose the line/edge/vertex hits that seed `parmin` in
// `BRepClass3d_SClassifier::Perform` (`cxx:305-361`).
class ProbeLineSelector : public NCollection_UBTree<int, Bnd_Box>::Selector
{
public:
  struct EdgeParam
  {
    TopoDS_Edge myE;
    double      myParam;
    double      myLParam;
  };
  struct VertParam
  {
    TopoDS_Vertex myV;
    double        myLParam;
  };

  explicit ProbeLineSelector(
    const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theMapOfShape)
      : myMapOfShape(theMapOfShape),
        myIsValid(true)
  {
  }

  bool Reject(const Bnd_Box& theBox) const override { return (theBox.IsOut(myL)); }

  void SetCurrentLine(const gp_Lin& theL, const double theMaxParam)
  {
    myL = theL;
    myLC.Load(new Geom_Line(theL), -Precision::PConfusion(), theMaxParam);
  }

  bool Accept(const int& theObj) override
  {
    if (theObj > myMapOfShape.Extent())
    {
      return false;
    }
    const TopoDS_Shape& shp = myMapOfShape(theObj);
    TopAbs_ShapeEnum    sht = shp.ShapeType();
    if (sht == TopAbs_EDGE)
    {
      const TopoDS_Edge& E       = TopoDS::Edge(shp);
      double             EdgeTSq = BRep_Tool::Tolerance(E);
      EdgeTSq *= EdgeTSq;
      double            f, l;
      BRepAdaptor_Curve C(E);
      BRep_Tool::Range(E, f, l);
      Extrema_ExtCC ExtCC(C, myLC, f, l, myLC.FirstParameter(), myLC.LastParameter());
      if (ExtCC.IsDone())
      {
        if (ExtCC.IsParallel())
        {
          myIsValid = false;
        }
        else if (ExtCC.NbExt() > 0)
        {
          bool IsInside = false;
          for (int i = 1; i <= ExtCC.NbExt(); i++)
          {
            if (ExtCC.SquareDistance(i) < EdgeTSq)
            {
              Extrema_POnCurv P1, P2;
              ExtCC.Points(i, P1, P2);
              EdgeParam EP;
              EP.myE      = E;
              EP.myParam  = P1.Parameter();
              EP.myLParam = P2.Parameter();
              myEP.Append(EP);
              IsInside = true;
            }
          }
          if (IsInside)
          {
            return true;
          }
        }
      }
    }
    else if (sht == TopAbs_VERTEX)
    {
      const TopoDS_Vertex& V       = TopoDS::Vertex(shp);
      double               VertTSq = BRep_Tool::Tolerance(V);
      VertTSq *= VertTSq;
      Extrema_ExtPElC ExtPL(BRep_Tool::Pnt(V),
                            myL,
                            Precision::Confusion(),
                            -Precision::Infinite(),
                            Precision::Infinite());
      if (ExtPL.IsDone() && ExtPL.NbExt() > 0)
      {
        if (ExtPL.SquareDistance(1) < VertTSq)
        {
          Extrema_POnCurv PP;
          PP = ExtPL.Point(1);
          VertParam VP;
          VP.myV      = V;
          VP.myLParam = PP.Parameter();
          myVP.Append(VP);
          return true;
        }
      }
    }
    return false;
  }

  const NCollection_Sequence<EdgeParam>& Edges() const { return myEP; }
  const NCollection_Sequence<VertParam>& Verts() const { return myVP; }
  bool                                   IsValid() const { return myIsValid; }

private:
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& myMapOfShape;
  gp_Lin                                                               myL;
  GeomAdaptor_Curve                                                    myLC;
  bool                                                                 myIsValid;
  NCollection_Sequence<EdgeParam>                                      myEP;
  NCollection_Sequence<VertParam>                                      myVP;
};

// `FaceNormal` (`BRepClass3d_SClassifier.cxx:606-627`): D1U x D1V, reversed for a
// REVERSED face. Duplicated here because the original is file-static.
static bool faceNormalProbe(const TopoDS_Face& aF, const double U, const double V, gp_Dir& aDN)
{
  gp_Pnt                    aPnt;
  gp_Vec                    aD1U, aD1V, aN;
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aF);
  if (aS.IsNull())
  {
    return false;
  }
  aS->D1(U, V, aPnt, aD1U, aD1V);
  aN = aD1U.Crossed(aD1V);
  if (aN.Magnitude() <= gp::Resolution())
  {
    return false;
  }
  aN.Normalize();
  aDN.SetXYZ(aN.XYZ());
  if (aF.Orientation() == TopAbs_REVERSED)
  {
    aDN.Reverse();
  }
  return true;
}

std::optional<int> runClassifyModes(const ProbeCtx& theCtx)
{
  const int           argc = theCtx.argc;
  char** const        argv = theCtx.argv;
  const TopoDS_Shape& aShape = theCtx.shape;
  if (argc > 2 && std::string(argv[2]) == "--fcls2d")
  {
    // Ground truth for `BRepTopAdaptor_FClass2d` on the cylinder lateral face of
    // `BRepPrimAPI_MakeCylinder(0.4, 2.0)`: the `BRepTools_WireExplorer` order
    // (which pcurve each seam occurrence walks), the classifier state over a u
    // grid at v=1, and the `IntTools_Context::IsPointInOnFace` path for the
    // pave point (0,-0.4,1).
    TopoDS_Shape aPrim = BRepPrimAPI_MakeCylinder(0.4, 2.0).Shape();
    for (TopExp_Explorer ex(aPrim, TopAbs_FACE); ex.More(); ex.Next())
    {
      TopoDS_Face aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface aBAS(aF, false);
      if (aBAS.GetType() != GeomAbs_Cylinder) continue;
      aF.Orientation(TopAbs_FORWARD);
      std::cout << "FCLS2D cylinder face\n";
      for (TopExp_Explorer exw(aF, TopAbs_WIRE); exw.More(); exw.Next())
      {
        const TopoDS_Wire       aW = TopoDS::Wire(exw.Current());
        BRepTools_WireExplorer  aWE;
        int                     k = 0;
        for (aWE.Init(aW, aF); aWE.More(); aWE.Next(), ++k)
        {
          const TopoDS_Edge         aE = aWE.Current();
          double                    f = 0., l = 0.;
          occ::handle<Geom2d_Curve> aC = BRep_Tool::CurveOnSurface(aE, aF, f, l);
          gp_Pnt2d                  p1(99., 99.), p2(99., 99.), pv(99., 99.);
          if (!aC.IsNull())
          {
            aC->D0(f, p1);
            aC->D0(l, p2);
          }
          const TopoDS_Vertex aV = aWE.CurrentVertex();
          if (!aV.IsNull() && !aC.IsNull())
          {
            aC->D0(BRep_Tool::Parameter(aV, aE, aF), pv);
          }
          std::cout << "  WE" << k << " ori=" << (int)aWE.Orientation()
                    << " closed=" << (BRep_Tool::IsClosed(aE, aF) ? 1 : 0) << " range=[" << f << ","
                    << l << "] pc_f=(" << p1.X() << "," << p1.Y() << ") pc_l=(" << p2.X() << ","
                    << p2.Y() << ") curV=(" << pv.X() << "," << pv.Y() << ")\n";
        }
      }
      BRepTopAdaptor_FClass2d aFc(aF, Precision::Confusion());
      BRepClass_FaceClassifier aCls;
      for (int i = 0; i <= 16; ++i)
      {
        const gp_Pnt2d aP(2.0 * M_PI * i / 16.0, 1.0);
        aCls.Perform(aF, aP, Precision::Confusion());
        std::cout << "  P u=" << aP.X() << " fclass=" << (int)aFc.Perform(aP)
                  << " faceclass=" << (int)aCls.State() << "\n";
      }
      GeomAPI_ProjectPointOnSurf aProj(gp_Pnt(0.0, -0.4, 1.0), BRep_Tool::Surface(aF));
      if (aProj.IsDone())
      {
        double u = 0., v = 0.;
        aProj.LowerDistanceParameters(u, v);
        const gp_Pnt2d aP2d(u, v);
        aCls.Perform(aF, aP2d, Precision::Confusion());
        std::cout << "  ISPOINT uv=(" << u << "," << v << ") fclass=" << (int)aFc.Perform(aP2d)
                  << " faceclass=" << (int)aCls.State() << "\n";
      }
      std::cout << "  InfPoint fclass=" << (int)aFc.PerformInfinitePoint() << "\n";
    }
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--cylall")
  {
    TopoDS_Shape aPrim = BRepPrimAPI_MakeCylinder(0.4, 2.0).Shape();
    int ie = 0;
    for (TopExp_Explorer ex(aPrim, TopAbs_FACE); ex.More(); ex.Next(), ++ie)
    {
      const TopoDS_Face aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface aBAS(aF);
      std::cout << "FACE " << ie << " type=" << (int)aBAS.GetType()
                << " orient=" << (int)aF.Orientation() << "\n";
      for (TopExp_Explorer exe(aF, TopAbs_EDGE); exe.More(); exe.Next())
      {
        const TopoDS_Edge aE = TopoDS::Edge(exe.Current());
        double f = 0., l = 0.;
        occ::handle<Geom2d_Curve> aC = BRep_Tool::CurveOnSurface(aE, aF, f, l);
        gp_Pnt2d pm(99., 99.);
        if (!aC.IsNull()) aC->D0(0.5 * (f + l), pm);
        std::cout << "  E ori=" << (int)aE.Orientation() << " uv_mid=(" << pm.X() << "," << pm.Y()
                  << ")\n";
      }
    }
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--cylface")
  {
    TopoDS_Shape aPrim = BRepPrimAPI_MakeCylinder(0.4, 2.0).Shape();
    for (TopExp_Explorer ex(aPrim, TopAbs_FACE); ex.More(); ex.Next())
    {
      const TopoDS_Face aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface aBAS(aF);
      if (aBAS.GetType() != GeomAbs_Cylinder) continue;
      std::cout << "CYLFACE orient=" << (int)aF.Orientation() << "\n";
      int ie = 0;
      for (TopExp_Explorer exe(aF, TopAbs_EDGE); exe.More(); exe.Next(), ++ie)
      {
        const TopoDS_Edge aE = TopoDS::Edge(exe.Current());
        double f = 0., l = 0.;
        occ::handle<Geom2d_Curve> aC = BRep_Tool::CurveOnSurface(aE, aF, f, l);
        std::cout << "  E" << ie << " ori=" << (int)aE.Orientation()
                  << " closed=" << (BRep_Tool::IsClosed(aE, aF) ? 1 : 0)
                  << " range=[" << f << "," << l << "] null=" << (aC.IsNull() ? 1 : 0);
        if (!aC.IsNull())
        {
          gp_Pnt2d pm;
          aC->D0(0.5 * (f + l), pm);
          std::cout << " mid=(" << pm.X() << "," << pm.Y() << ")";
        }
        std::cout << "\n";
        TopoDS_Iterator it(aE);
        int iv = 0;
        for (; it.More(); it.Next(), ++iv)
        {
          const TopoDS_Vertex aV = TopoDS::Vertex(it.Value());
          const double        t  = BRep_Tool::Parameter(aV, aE, aF);
          gp_Pnt2d            pv(99., 99.);
          if (!aC.IsNull()) aC->D0(t, pv);
          std::cout << "    V" << iv << " ori=" << (int)aV.Orientation() << " param=" << t
                    << " uv=(" << pv.X() << "," << pv.Y() << ")\n";
        }
        // Static replay of BOPAlgo_WireSplitter::GetNextVertex for each child
        // forced FORWARD (the Path call passes pVa.Orientation(FORWARD)).
        for (int k = 0; k < 2; ++k)
        {
          TopoDS_Iterator itk(aE);
          int             m = 0;
          for (; itk.More() && m < k; itk.Next(), ++m) {}
          if (!itk.More()) continue;
          TopoDS_Vertex aV = TopoDS::Vertex(itk.Value());
          aV.Orientation(TopAbs_FORWARD);
          TopoDS_Iterator itv(aE);
          TopoDS_Vertex   aV1;
          for (; itv.More(); itv.Next())
          {
            const TopoDS_Shape& aVx = itv.Value();
            if (!aVx.IsEqual(aV))
            {
              aV1 = TopoDS::Vertex(aVx);
              break;
            }
          }
          double   tn = BRep_Tool::Parameter(aV1, aE, aF);
          gp_Pnt2d pn(99., 99.);
          if (!aC.IsNull()) aC->D0(tn, pn);
          std::cout << "    NEXT(from V" << k << " forced F) -> ori=" << (int)aV1.Orientation()
                    << " param=" << tn << " uv=(" << pn.X() << "," << pn.Y() << ")\n";
        }
      }
    }
    return 0;
  }
  if (argc > 2 && (std::string(argv[2]) == "--cyl" || std::string(argv[2]) == "--sph"))
  {
    TopoDS_Shape aPrim;
    if (std::string(argv[2]) == "--cyl")
      aPrim = BRepPrimAPI_MakeCylinder(0.4, 2.0).Shape();
    else
      aPrim = BRepPrimAPI_MakeSphere(1.0).Shape();
    GProp_GProps aP;
    BRepGProp::VolumeProperties(aPrim, aP);
    std::cout << "PRIM volume=" << aP.Mass() << " faces=";
    int nf = 0;
    for (TopExp_Explorer ex(aPrim, TopAbs_FACE); ex.More(); ex.Next()) ++nf;
    std::cout << nf << "\n";
    int i = 0;
    for (TopExp_Explorer ex(aPrim, TopAbs_FACE); ex.More(); ex.Next(), ++i)
    {
      const TopoDS_Face aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface aBAS(aF);
      BRepGProp_Face aBF; aBF.Load(aF);
      double u1,u2,v1,v2; aBF.Bounds(u1,u2,v1,v2);
      std::cout << "PRIMFACE " << i << " type=" << (int)aBAS.GetType()
                << " orient=" << (int)aF.Orientation() << " uv=[" << u1 << "," << u2 << "]x["
                << v1 << "," << v2 << "]\n";
      int j = 0;
      for (TopExp_Explorer exe(aF, TopAbs_EDGE); exe.More(); exe.Next(), ++j)
      {
        const TopoDS_Edge aE = TopoDS::Edge(exe.Current());
        if (!aBF.Load(aE)) { std::cout << "  E" << j << " load=false\n"; continue; }
        const double lp1 = aBF.FirstParameter(), lp2 = aBF.LastParameter();
        const double lm = 0.5 * (lp1 + lp2);
        gp_Pnt2d Puv; gp_Vec2d Vuv;
        aBF.D12d(lm, Puv, Vuv);
        std::cout << "  E" << j << " eo=" << (int)aE.Orientation() << " range=[" << lp1 << ","
                  << lp2 << "] midU=" << Puv.X() << " midV=" << Puv.Y() << " du=" << Vuv.X()
                  << " dv=" << Vuv.Y() << "\n";
      }
    }
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--infprobe")
  {
    // Line-by-line trace of `BRepClass3d_SClassifier::PerformInfinitePoint`
    // (`BRepClass3d_SClassifier.cxx:82-199`) on the first shell of the shape,
    // built into a solid the way `SolidFromShell` (`ShapeFix_Solid.cxx:655-702`)
    // does. The port prints the same record from `INF3D_TRACE`.
    TopExp_Explorer exS(aShape, TopAbs_SHELL);
    if (!exS.More())
    {
      return 0;
    }
    TopoDS_Shell aSh = TopoDS::Shell(exS.Current());
    aSh.Free(true);
    TopoDS_Solid aSolid;
    BRep_Builder aB;
    aB.MakeSolid(aSolid);
    aB.Add(aSolid, aSh);
    BRepClass3d_SolidExplorer aSE(aSolid);
    std::cout << "INFP faces=" << (int)aSh.NbChildren() << " ori=" << (int)aSh.Orientation() << "\n";
    std::vector<TopoDS_Face> aFaces;
    for (aSE.InitShell(); aSE.MoreShell(); aSE.NextShell())
    {
      for (aSE.InitFace(); aSE.MoreFace(); aSE.NextFace())
      {
        aFaces.push_back(aSE.CurrentFace());
      }
    }
    math_BullardGenerator aRandomGenerator;
    std::cout << std::setprecision(17);
    for (size_t k = 0; k < aFaces.size(); ++k)
    {
      BRepAdaptor_Surface aBAS(aFaces[k], false);
      const char* aName = "Other";
      switch (aBAS.GetType())
      {
        case GeomAbs_Plane: aName = "Plane"; break;
        case GeomAbs_Cylinder: aName = "Cylinder"; break;
        case GeomAbs_Cone: aName = "Cone"; break;
        case GeomAbs_Sphere: aName = "Sphere"; break;
        case GeomAbs_Torus: aName = "Torus"; break;
        case GeomAbs_BezierSurface: aName = "Bezier"; break;
        case GeomAbs_BSplineSurface: aName = "BSpline"; break;
        case GeomAbs_SurfaceOfRevolution: aName = "Rev"; break;
        case GeomAbs_SurfaceOfExtrusion: aName = "Extr"; break;
        case GeomAbs_OffsetSurface: aName = "Offset"; break;
        default: break;
      }
      std::cout << "INFP face k=" << k << " type=" << aName
                << " ori=" << (int)aFaces[k].Orientation() << "\n";
    }
    for (int itry = 0; itry < 10; ++itry)
    {
      for (size_t iFace = 0; iFace < aFaces.size(); ++iFace)
      {
        const TopoDS_Face aF = aFaces[iFace];
        TopAbs_State      aState      = TopAbs_OUT;
        IntCurveSurface_TransitionOnCurve aTransition = IntCurveSurface_Tangent;
        double aParam   = 0.1 + 0.8 * aRandomGenerator.NextReal();
        gp_Pnt       aPoint;
        double       aU = 0., aV = 0.;
        if (!BRepClass3d_SolidExplorer::FindAPointInTheFace(aF, aPoint, aU, aV, aParam))
        {
          continue;
        }
        gp_Dir aDN;
        if (!faceNormalProbe(aF, aU, aV, aDN))
        {
          continue;
        }
        const gp_Lin aLin(aPoint, -aDN);
        std::cout << "INFP itry=" << itry << " iface=" << iFace << " param=" << aParam << " pnt="
                  << aPoint.X() << "," << aPoint.Y() << "," << aPoint.Z() << " dir=" << -aDN.X()
                  << "," << -aDN.Y() << "," << -aDN.Z() << "\n";
        double parmin = RealLast();
        int    k      = 0;
        for (aSE.InitShell(); aSE.MoreShell(); aSE.NextShell())
        {
          for (aSE.InitFace(); aSE.MoreFace(); aSE.NextFace(), ++k)
          {
            const TopoDS_Face aCur = TopoDS::Face(aSE.CurrentFace());
            IntCurvesFace_Intersector& anInter = aSE.Intersector(aCur);
            anInter.Perform(aLin, -RealLast(), parmin);
            if (!anInter.IsDone() || anInter.NbPnt() <= 0)
            {
              continue;
            }
            int imin = 1;
            for (int i = 2; i <= anInter.NbPnt(); i++)
            {
              if (anInter.WParameter(i) < anInter.WParameter(imin))
              {
                imin = i;
              }
            }
            parmin      = anInter.WParameter(imin);
            aState      = anInter.State(imin);
            aTransition = anInter.Transition(imin);
            std::cout << "INFP  k=" << k << " np=" << anInter.NbPnt()
                      << " w=" << parmin << " state=" << (int)aState
                      << " trans=" << (int)aTransition << "\n";
          }
        }
        std::cout << "INFP  picked state=" << (int)aState << " trans=" << (int)aTransition
                  << " parmin=" << parmin << "\n";
        if (aState == TopAbs_IN)
        {
          if (aTransition == IntCurveSurface_Out)
          {
            std::cout << "INFP DECIDE state=3\n";
            return 0;
          }
          else if (aTransition == IntCurveSurface_In)
          {
            std::cout << "INFP DECIDE state=4\n";
            return 0;
          }
        }
      }
    }
    std::cout << "INFP DECIDE state=2\n";
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--infsolid")
  {
    // Gate inputs of `ShapeFix_Solid::Perform`'s single-shell arm
    // (`ShapeFix_Solid.cxx:520-565`): the `ShapeAnalysis_FreeBounds` wire counts
    // that set `isClosed`, and `SolidFromShell`'s (`:655-702`)
    // `BRepClass3d_SolidClassifier::PerformInfinitePoint` verdict on the shell.
    int si = 0;
    for (TopExp_Explorer exS(aShape, TopAbs_SHELL); exS.More(); exS.Next(), ++si)
    {
      const TopoDS_Shell aS = TopoDS::Shell(exS.Current());
      ShapeAnalysis_FreeBounds aSfb(aS);
      int nClosed = 0, nOpen = 0;
      for (TopExp_Explorer exW(aSfb.GetClosedWires(), TopAbs_EDGE); exW.More(); exW.Next()) nClosed++;
      for (TopExp_Explorer exW(aSfb.GetOpenWires(), TopAbs_EDGE); exW.More(); exW.Next()) nOpen++;
      int nFaces = 0, nEdges = 0;
      for (TopExp_Explorer exF(aS, TopAbs_FACE); exF.More(); exF.Next()) nFaces++;
      for (TopExp_Explorer exE(aS, TopAbs_EDGE); exE.More(); exE.Next()) nEdges++;
      ShapeAnalysis_Shell aSaShell;
      aSaShell.LoadShells(aS);
      aSaShell.CheckOrientedShells(aS, Standard_True, Standard_False);
      int nFree = 0;
      for (TopExp_Explorer exE(aSaShell.FreeEdges(), TopAbs_EDGE); exE.More(); exE.Next()) nFree++;
      const TopoDS_Solid aSol = BRepBuilderAPI_MakeSolid(aS).Solid();
      BRepClass3d_SolidClassifier aSc(aSol);
      aSc.PerformInfinitePoint(Precision::Confusion());
      std::cout << "INFSOLID shell=" << si << " orient=" << (int)aS.Orientation()
                << " closed=" << (aS.Closed() ? 1 : 0)
                << " isclosed=" << (BRep_Tool::IsClosed(aS) ? 1 : 0)
                << " faces=" << nFaces << " edges=" << nEdges
                << " free=" << nFree << " closedw=" << nClosed << " openw=" << nOpen
                << " state=" << (int)aSc.State() << "\n";
      {
        // `ShapeFix_Shell.cxx:1455-1466`: `TopExp::MapShapesAndAncestors` appends one
        // ancestor per edge occurrence, so a seam edge seen twice on its own face has
        // `Extent() == 2` and does not count as a free boundary.
        NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>,
                                   TopTools_ShapeMapHasher> aMapEdgeFaces;
        TopExp::MapShapesAndAncestors(aS, TopAbs_EDGE, TopAbs_FACE, aMapEdgeFaces);
        for (int k = 1; k <= aMapEdgeFaces.Extent(); k++)
        {
          const TopoDS_Edge aE = TopoDS::Edge(aMapEdgeFaces.FindKey(k));
          std::cout << "  EDGE k=" << k << " anc=" << aMapEdgeFaces.FindFromIndex(k).Extent()
                    << " deg=" << (BRep_Tool::Degenerated(aE) ? 1 : 0) << "\n";
        }
      }
      for (TopExp_Explorer exE(aSaShell.FreeEdges(), TopAbs_EDGE); exE.More(); exE.Next())
      {
        const TopoDS_Edge aE = TopoDS::Edge(exE.Current());
        Bnd_Box            aBox;
        BRepBndLib::Add(aE, aBox);
        std::cout << "  FREEE eo=" << (int)aE.Orientation() << " deg="
                  << (BRep_Tool::Degenerated(aE) ? 1 : 0)
                  << " box=[" << aBox.CornerMin().X() << "," << aBox.CornerMin().Y() << ","
                  << aBox.CornerMin().Z() << "]-[" << aBox.CornerMax().X() << ","
                  << aBox.CornerMax().Y() << "," << aBox.CornerMax().Z() << "]\n";
      }
    }
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--collect")
  {
    // Replay of `CollectSolids` (`ShapeFix_Solid.cxx:115-302`) per multi-shell
    // solid of the read shape, with the two numbers that decide every hole: the
    // infinite-point verdict of shell1 and the vertex state of shell2.
    // Port counterpart: `record_dump <same file> --infsolid` with
    // `RECORD_PHASE=1`, which prints the same `COLLECT` lines from the port's
    // `shape_fix_solid::create_solids::collect_solids`.
    int si = 0;
    for (TopExp_Explorer exS(aShape, TopAbs_SOLID); exS.More(); exS.Next(), ++si)
    {
      NCollection_Sequence<TopoDS_Shape> aSeqShells;
      for (TopExp_Explorer exSh(exS.Current(), TopAbs_SHELL); exSh.More(); exSh.Next())
        aSeqShells.Append(exSh.Current());
      if (aSeqShells.Length() < 2)
        continue;
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>          aMapHoles;
      NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aMapStatus;
      std::cout << "COLLECT solid=" << si << " shells=" << aSeqShells.Length() << "\n";
      for (int i = 1; i <= aSeqShells.Length(); i++)
      {
        const TopoDS_Shell aShell1 = TopoDS::Shell(aSeqShells.Value(i));
        TopExp_Explorer    aExpEdges(aShell1, TopAbs_EDGE);
        int                nFaces1 = 0;
        int                nEdges1 = 0;
        for (TopExp_Explorer exF(aShell1, TopAbs_FACE); exF.More(); exF.Next()) nFaces1++;
        for (TopExp_Explorer exE(aShell1, TopAbs_EDGE); exE.More(); exE.Next()) nEdges1++;
        if (!BRep_Tool::IsClosed(aShell1) || !aExpEdges.More())
        {
          std::cout << "COLLECT i=" << i << " faces=" << nFaces1 << " edges=" << nEdges1
                    << " skip=notclosed\n";
          continue;
        }
        BRep_Builder B;
        TopoDS_Solid solid;
        B.MakeSolid(solid);
        B.Add(solid, aShell1);
        BRepClass3d_SolidClassifier bsc3d(solid);
        bsc3d.PerformInfinitePoint(Precision::Confusion());
        const TopAbs_State infinstatus = bsc3d.State();
        const int st = (infinstatus == TopAbs_IN ? 1 : (infinstatus == TopAbs_OUT ? 2 : 0));
        aMapStatus.Bind(aShell1, st);
        std::cout << "COLLECT i=" << i << " faces=" << nFaces1 << " edges=" << nEdges1
                  << " inf=" << (int)infinstatus << " st=" << st << "\n";
        if (!st)
        {
          continue;
        }
        for (int j = 1; j <= aSeqShells.Length(); j++)
        {
          if (i == j)
          {
            continue;
          }
          const TopoDS_Shape& aShell2 = aSeqShells.Value(j);
          if (!BRep_Tool::IsClosed(aShell2))
          {
            continue;
          }
          if (aMapHoles.Contains(aShell2))
          {
            continue;
          }
          TopAbs_State                                                  pointstatus = TopAbs_UNKNOWN;
          int                                                           numon       = 0;
          NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> amapVert;
          for (TopExp_Explorer aExpVert(aShell2, TopAbs_VERTEX);
               aExpVert.More() && amapVert.Extent() < 10; aExpVert.Next())
          {
            amapVert.Add(aExpVert.Current());
          }
          int k = 1;
          gp_Pnt            aDecided(0.0, 0.0, 0.0);
          for (; k <= amapVert.Extent()
                 && (pointstatus == TopAbs_UNKNOWN || (pointstatus == TopAbs_ON && numon < 3));
               k++)
          {
            const TopoDS_Vertex aV  = TopoDS::Vertex(amapVert.FindKey(k));
            const gp_Pnt        aPf = BRep_Tool::Pnt(aV);
            aDecided = aPf;
            bsc3d.Perform(aPf, Precision::Confusion());
            pointstatus = bsc3d.State();
            if (pointstatus == TopAbs_ON)
            {
              numon++;
            }
          }
          if (numon == 3 && pointstatus == TopAbs_ON)
          {
            pointstatus = TopAbs_OUT;
          }
          const bool isHole = (pointstatus != infinstatus);
          Bnd_Box aBox2;
          BRepBndLib::Add(aShell2, aBox2);
          const gp_Pnt a2Min = aBox2.CornerMin();
          const gp_Pnt a2Max = aBox2.CornerMax();
          std::cout << "COLLECT pair i=" << i << " j=" << j << " nvert=" << amapVert.Extent()
                    << " tested=" << (k - 1) << " pt=" << (int)pointstatus << " on=" << numon
                    << " hole=" << (isHole ? 1 : 0) << " p=" << std::setprecision(17)
                    << aDecided.X() << "," << aDecided.Y() << "," << aDecided.Z()
                    << " b2=[" << a2Min.X() << " " << a2Min.Y() << " " << a2Min.Z() << " "
                    << a2Max.X() << " " << a2Max.Y() << " " << a2Max.Z() << "]\n";
          if (isHole)
          {
            if (aMapHoles.Contains(aShell2))
              aMapHoles.Remove(aShell2);
            else
              aMapHoles.Add(aShell2);
          }
        }
      }
      int nHoles = 0;
      for (NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator aIt(aMapHoles);
           aIt.More(); aIt.Next())
        nHoles++;
      std::cout << "COLLECT solid=" << si << " holes=" << nHoles << "\n";
    }
    return 0;
  }
  if (argc > 2 && std::string(argv[2]) == "--solidrep")
  {
    // One line per solid occurrence: the shell/face counts, the
    // `BRepGProp::VolumeProperties` mass and the bbox. Port counterpart:
    // `record_dump --solidrep` (same five columns), so a shape whose shells are
    // grouped into a different number of solids shows up as a row only one side
    // has.
    int i = 0;
    for (TopExp_Explorer exS(aShape, TopAbs_SOLID); exS.More(); exS.Next(), ++i)
    {
      const TopoDS_Shape& aS = exS.Current();
      int nShells = 0, nFaces = 0;
      for (TopExp_Explorer exSh(aS, TopAbs_SHELL); exSh.More(); exSh.Next()) nShells++;
      for (TopExp_Explorer exF(aS, TopAbs_FACE); exF.More(); exF.Next()) nFaces++;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aS, aProps);
      Bnd_Box aBox;
      BRepBndLib::Add(aS, aBox);
      const gp_Pnt aMin = aBox.CornerMin();
      const gp_Pnt aMax = aBox.CornerMax();
      std::cout << "SOLIDREP i=" << i << " orient=" << (int)aS.Orientation() << " shells=" << nShells
                << " faces=" << nFaces << " volume=" << std::setprecision(17) << aProps.Mass()
                << " bbox=[" << aMin.X() << " " << aMin.Y() << " " << aMin.Z() << " " << aMax.X()
                << " " << aMax.Y() << " " << aMax.Z() << "]\n";
    }
    std::cout << "SOLIDREP total=" << i << "\n";
    return 0;
  }
  if (argc > 7 && std::string(argv[2]) == "--ptcls")
  {
    // Ground truth for `BRepClass3d_SClassifier::Perform` on one solid of the
    // read shape: `--ptcls <solidIdx> <shellIdx> <x> <y> <z>`. A negative
    // `shellIdx` classifies against the whole solid, otherwise the solid is
    // rebuilt from that one shell, which is exactly what `CollectSolids` feeds
    // its classifier (`ShapeFix_Solid.cxx:158-170`). Port counterpart:
    // `record_dump <same file> --ptin x y z --solid i --shell j`.
    const int    aSolidIdx = std::atoi(argv[3]);
    const int    aShellIdx = std::atoi(argv[4]);
    const gp_Pnt aP(std::atof(argv[5]), std::atof(argv[6]), std::atof(argv[7]));
    int          si = 0;
    TopoDS_Shape aTarget;
    for (TopExp_Explorer exS(aShape, TopAbs_SOLID); exS.More(); exS.Next(), ++si)
    {
      if (si == aSolidIdx)
      {
        aTarget = exS.Current();
        break;
      }
    }
    if (aTarget.IsNull())
    {
      std::cout << "PTCLS solid=" << aSolidIdx << " missing\n";
      return 0;
    }
    if (aShellIdx >= 0)
    {
      NCollection_Sequence<TopoDS_Shape> aSeqShells;
      for (TopExp_Explorer exSh(aTarget, TopAbs_SHELL); exSh.More(); exSh.Next())
        aSeqShells.Append(exSh.Current());
      if (aShellIdx + 1 > aSeqShells.Length())
      {
        std::cout << "PTCLS solid=" << aSolidIdx << " shell=" << aShellIdx << " missing\n";
        return 0;
      }
      BRep_Builder B;
      TopoDS_Solid aOne;
      B.MakeSolid(aOne);
      B.Add(aOne, aSeqShells.Value(aShellIdx + 1));
      aTarget = aOne;
    }
    // The remaining args are `x y z` triples applied in order to ONE classifier:
    // `BRepClass3d_SolidExplorer` advances `myFirstFace` on every `Segment`, so
    // the n-th verdict of a `CollectSolids` pair loop is not the verdict of a
    // fresh classifier on the same point.
    BRepClass3d_SolidClassifier aCls(aTarget);
    std::cout << std::setprecision(17);
    for (int a = 5; a + 2 < argc; a += 3)
    {
      const gp_Pnt aPi(std::atof(argv[a]), std::atof(argv[a + 1]), std::atof(argv[a + 2]));
      aCls.Perform(aPi, Precision::Confusion());
      std::cout << "PTCLS solid=" << aSolidIdx << " shell=" << aShellIdx
                << " k=" << ((a - 5) / 3) << " state=" << (int)aCls.State() << " p=" << aPi.X()
                << "," << aPi.Y() << "," << aPi.Z() << "\n";
    }
    return 0;
  }
  if (argc > 7 && std::string(argv[2]) == "--ptdump")
  {
    // Per-face replay of the `BRepClass3d_SClassifier::Perform` segment loop
    // (`BRepClass3d_SClassifier.cxx:363-509`) on one solid, so the port's
    // `SClassifier::scan_faces` can be diffed hit by hit with `CLS_TRACE=1`.
    // Args: `--ptdump <solidIdx> <shellIdx> <x> <y> <z>`; negative shellIdx
    // means the whole solid.
    const int    aSolidIdx = std::atoi(argv[3]);
    const int    aShellIdx = std::atoi(argv[4]);
    const gp_Pnt aP(std::atof(argv[5]), std::atof(argv[6]), std::atof(argv[7]));
    const double aTol = Precision::Confusion();
    int          si   = 0;
    TopoDS_Shape aTarget;
    for (TopExp_Explorer exS(aShape, TopAbs_SOLID); exS.More(); exS.Next(), ++si)
    {
      if (si == aSolidIdx)
      {
        aTarget = exS.Current();
        break;
      }
    }
    if (aTarget.IsNull())
    {
      std::cout << "PTDUMP solid=" << aSolidIdx << " missing\n";
      return 0;
    }
    if (aShellIdx >= 0)
    {
      NCollection_Sequence<TopoDS_Shape> aSeqShells;
      for (TopExp_Explorer exSh(aTarget, TopAbs_SHELL); exSh.More(); exSh.Next())
        aSeqShells.Append(exSh.Current());
      BRep_Builder B;
      TopoDS_Solid aOne;
      B.MakeSolid(aOne);
      B.Add(aOne, aSeqShells.Value(aShellIdx + 1));
      aTarget = aOne;
    }
    BRepClass3d_SolidExplorer aSE(aTarget);
    gp_Lin                    L;
    double                    Par = 0.0;
    const int                 aFlag = aSE.Segment(aP, L, Par);
    std::cout << "PTDUMP flag=" << aFlag << " par=" << std::setprecision(17) << Par
              << " origin=" << L.Location().X() << "," << L.Location().Y() << ","
              << L.Location().Z() << " dir=" << L.Direction().X() << "," << L.Direction().Y()
              << "," << L.Direction().Z() << std::endl;
    if (aFlag != 0)
    {
      return 0;
    }
    // Line / edge / vertex interference (`BRepClass3d_SClassifier.cxx:305-361`):
    // the `parmin` seeded here competes with the face loop, and the face loop
    // only overwrites it with a smaller `|w|`, so a missing edge hit flips the
    // verdict even when every face hit matches.
    {
      ProbeLineSelector aSel(aSE.GetMapEV());
      aSel.SetCurrentLine(L, Par);
      const int aSels = aSE.GetTree().Select(aSel);
      std::cout << "PTDUMP sels=" << aSels << " nedge=" << aSel.Edges().Length()
                << " nvert=" << aSel.Verts().Length() << " valid=" << aSel.IsValid()
                << std::endl;
      for (int i = 1; i <= aSel.Verts().Length(); ++i)
      {
        const ProbeLineSelector::VertParam& aVp = aSel.Verts().Value(i);
        const gp_Pnt                        aPp = BRep_Tool::Pnt(aVp.myV);
        std::cout << "PTDUMP lvert lp=" << aVp.myLParam << " p=" << aPp.X() << "," << aPp.Y()
                  << "," << aPp.Z() << "\n";
      }
      for (int i = 1; i <= aSel.Edges().Length(); ++i)
      {
        const ProbeLineSelector::EdgeParam& aEp = aSel.Edges().Value(i);
        std::cout << "PTDUMP ledge lp=" << aEp.myLParam << " par=" << aEp.myParam << "\n";
      }
    }
    int aFaceNo = 0;
    // `RejectShell` / `RejectFace` always return false
    // (`BRepClass3d_SolidExplorer.cxx:1037-1040`, `:1084-1087`), so the loop
    // reduces to every face in `TopExp` order, exactly like the port's
    // `SolidExplorer::faces`.
    for (TopExp_Explorer exF(aTarget, TopAbs_FACE); exF.More(); exF.Next(), ++aFaceNo)
    {
        const TopoDS_Face                f(TopoDS::Face(exF.Current()));
        // Reuse the explorer's intersectors (the real loop does,
        // `cxx:375`), so any state left by `Segment` is reproduced.
        IntCurvesFace_Intersector&       aIn = aSE.Intersector(f);
        const bool                       aInterOk = true;
        double                           addW = std::max(10 * aTol, 0.01 * Par);
        const double                     AddW = addW;
        const Bnd_Box                    aBoxF = aIn.Bounding();
        if (!aBoxF.IsVoid() && !aBoxF.IsWhole())
        {
          double aXmin, aYmin, aZmin, aXmax, aYmax, aZmax;
          aBoxF.Get(aXmin, aYmin, aZmin, aXmax, aYmax, aZmax);
          const double x[2] = {aXmin, aXmax}, y[2] = {aYmin, aYmax}, z[2] = {aZmin, aZmax};
          double       aPar = Par;
          bool         anInf = false;
          for (int ii = 0; ii < 2 && !anInf; ii++)
            for (int jj = 0; jj < 2 && !anInf; jj++)
              for (int kk = 0; kk < 2; kk++)
              {
                if (std::abs(x[ii] - L.Location().X()) < 1.e+20
                    && std::abs(y[jj] - L.Location().Y()) < 1.e+20
                    && std::abs(z[kk] - L.Location().Z()) < 1.e+20)
                {
                  const double aPp = ElCLib::Parameter(L, gp_Pnt(x[ii], y[jj], z[kk]));
                  if (aPp > aPar)
                  {
                    aPar = aPp;
                  }
                }
                else
                {
                  anInf = true;
                  break;
                }
              }
          const double aBoxAdd = anInf ? 1.e+20 : (aPar - Par);
          addW                 = std::max(addW, aBoxAdd);
        }
        const double minW = -AddW;
        const double maxW = std::min(Par * 10, Par + addW);
        aIn.Perform(L, minW, maxW);
        if (!aIn.IsDone() || aIn.NbPnt() == 0)
        {
          continue;
        }
        for (int i = 1; i <= aIn.NbPnt(); ++i)
        {
          std::cout << "PTDUMP face=" << aFaceNo << " hit w=" << aIn.WParameter(i)
                    << " state=" << (int)aIn.State(i) << " tran=" << (int)aIn.Transition(i)
                    << " par=" << Par << "\n";
        }
    }
    {
      // Same walk as `cxx:444-488`, transcribed, so the replay's verdict can be
      // printed next to the real `BRepClass3d_SClassifier` verdict.
      double aParmin = RealLast();
      int    aState  = 0;
      bool   aFaulty = false;
      for (TopExp_Explorer exF(aTarget, TopAbs_FACE); exF.More() && !aFaulty; exF.Next())
      {
        const TopoDS_Face          f(TopoDS::Face(exF.Current()));
        IntCurvesFace_Intersector& aIn = aSE.Intersector(f);
        for (int i = 1; i <= aIn.NbPnt(); ++i)
        {
          if (std::abs(aIn.WParameter(i)) < std::abs(aParmin) - Precision::PConfusion())
          {
            aParmin                = aIn.WParameter(i);
            const TopAbs_State aSt = aIn.State(i);
            if (std::abs(aParmin) <= aTol)
            {
              aState = 2;
              break;
            }
            else if (aSt == TopAbs_IN)
            {
              IntCurveSurface_TransitionOnCurve aTran = aIn.Transition(i);
              if (aTran == IntCurveSurface_Tangent)
              {
                continue;
              }
              if (aParmin < 0)
              {
                aTran = (aTran == IntCurveSurface_Out ? IntCurveSurface_In : IntCurveSurface_Out);
              }
              aState = (aTran == IntCurveSurface_Out ? 3 : 4);
            }
            else if (aSt == TopAbs_ON)
            {
              aFaulty = true;
              break;
            }
          }
        }
      }
      BRepClass3d_SolidClassifier aReal(aTarget);
      aReal.Perform(aP, Precision::Confusion());
      std::cout << "PTDUMP replayState=" << aState << " replayPar=" << aParmin
                << " realState=" << (int)aReal.State() << std::endl;
    }
    return 0;
  }
  if (argc > 3 && std::string(argv[2]) == "--facek")
  {
    const int k = std::atoi(argv[3]);
    int i = 0;
    for (TopExp_Explorer ex(aShape, TopAbs_FACE); ex.More(); ex.Next(), ++i)
    {
      if (i != k) continue;
      const TopoDS_Face aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface aBAS(aF);
      BRepGProp_Face aBF; aBF.Load(aF);
      double u1,u2,v1,v2; aBF.Bounds(u1,u2,v1,v2);
      std::cout << "FK face=" << k << " type=" << (int)aBAS.GetType() << " orient=" << (int)aF.Orientation()
                << " uv=[" << u1 << "," << u2 << "]x[" << v1 << "," << v2 << "]\n";
      int j = 0;
      for (TopExp_Explorer exe(aF, TopAbs_EDGE); exe.More(); exe.Next(), ++j)
      {
        const TopoDS_Edge aE = TopoDS::Edge(exe.Current());
        if (!aBF.Load(aE)) { std::cout << "  FKE" << j << " load=false\n"; continue; }
        const double lp1 = aBF.FirstParameter(), lp2 = aBF.LastParameter();
        const double lm = 0.5 * (lp1 + lp2);
        gp_Pnt2d Puv; gp_Vec2d Vuv; aBF.D12d(lm, Puv, Vuv);
        std::cout << "  FKE" << j << " eo=" << (int)aE.Orientation() << " range=[" << lp1 << "," << lp2
                  << "] midU=" << Puv.X() << " midV=" << Puv.Y() << " du=" << Vuv.X() << " dv=" << Vuv.Y() << "\n";
      }
      return 0;
    }
    return 0;
  }
  return std::nullopt;
}
