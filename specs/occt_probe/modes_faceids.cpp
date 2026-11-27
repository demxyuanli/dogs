// `argv[2]` modes: `--faceids`, `--fid` (STEP entity ids and per-face detail).
#include "occt_probe_common.h"
#include <Geom_BSplineSurface.hxx>
#include <GeomBndLib_BSplineSurface.hxx>
#include <GeomBndLib_Surface.hxx>
#include <BndLib_AddSurface.hxx>
#include <GeomGridEval_Surface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <ElCLib.hxx>
#include <BSplCLib.hxx>
#include <BSplSLib_Cache.hxx>

std::optional<int> runFaceIdModes(const ProbeCtx& theCtx)
{
  const int           argc = theCtx.argc;
  char** const        argv = theCtx.argv;
  const TopoDS_Shape& aShape = theCtx.shape;
  STEPControl_Reader& aReader = theCtx.reader;

  // T-69 oracle: wire/edge structure of the *imported* shape. Answers "how many
  // wires does OCCT's import produce for a face whose port twin has two wires of
  // coincident closed edges". Read-only.
  if (argc > 2 && std::string(argv[2]) == "--faceids")
  {
    occ::handle<XSControl_TransferReader>  tr = aReader.WS()->TransferReader();
    occ::handle<Interface_InterfaceModel>  model = aReader.Model();
    int k = 0;
    for (TopExp_Explorer ex(aShape, TopAbs_FACE); ex.More(); ex.Next(), ++k)
    {
      occ::handle<Standard_Transient> ent = tr->EntityFromShapeResult(ex.Current(), 1);
      int id = 0;
      if (!ent.IsNull())
      {
        id = model->Number(ent);
      }
      int nw = 0;
      for (TopExp_Explorer we(ex.Current(), TopAbs_WIRE); we.More(); we.Next()) ++nw;
      // TEMP T-102: attach the face bbox so an id=0 (created by healing) face can
      // be paired with the port's `--ecensus` bbox.
      Bnd_Box aBox;
      BRepBndLib::Add(TopoDS::Face(ex.Current()), aBox, false);
      double v[6] = {0, 0, 0, 0, 0, 0};
      if (!aBox.IsVoid())
      {
        aBox.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
      }
      std::cout << std::fixed << std::setprecision(6) << "STEPFACE face=" << k << " id=" << id
                << " wires=" << nw << " bbox=(" << v[0] << "," << v[1] << "," << v[2] << ")-("
                << v[3] << "," << v[4] << "," << v[5] << ")\n";
    }
    return 0;
  }

  // TEMP T-104: `--fid <i0>[:<i1>]` dumps the same per-face detail as `--fbox`
  // but selects by INDEX. `--fbox` accepts a match within 0.5 of the query box,
  // which is ambiguous when two faces share a box (the failure mode behind the
  // "cone vs cylinder" reading), and the transferred entity id printed here is
  // the only key that survives healing renumbering.
  if (argc > 3 && std::string(argv[2]) == "--fid")
  {
    int i0 = 0, i1 = 0;
    {
      const std::string s(argv[3]);
      const size_t      c = s.find(':');
      i0 = std::atoi(s.c_str());
      i1 = (c == std::string::npos) ? i0 : std::atoi(s.c_str() + c + 1);
    }
    occ::handle<XSControl_TransferReader> tr    = aReader.WS()->TransferReader();
    occ::handle<Interface_InterfaceModel> model = aReader.Model();
    int                                   k     = 0;
    for (TopExp_Explorer ex(aShape, TopAbs_FACE); ex.More(); ex.Next(), ++k)
    {
      if (k < i0 || k > i1)
        continue;
      const TopoDS_Face& aF = TopoDS::Face(ex.Current());
      BRepAdaptor_Surface anAS(aF);
      TopLoc_Location     aLoc;
      const occ::handle<Geom_Surface>& aRaw = BRep_Tool::Surface(aF, aLoc);
      int                              aNs = -1, aUc = 0, aVc = 0;
      if (!aRaw.IsNull())
      {
        occ::handle<ShapeAnalysis_Surface> aSAS = new ShapeAnalysis_Surface(aRaw);
        aNs = (int)aSAS->NbSingularities(1.e-7);
        aUc = aSAS->IsUClosed(1.e-7) ? 1 : 0;
        aVc = aSAS->IsVClosed(1.e-7) ? 1 : 0;
      }
      int                            id = 0;
      occ::handle<Standard_Transient> ent = tr->EntityFromShapeResult(aF, 1);
      if (!ent.IsNull())
        id = model->Number(ent);
      Bnd_Box aBox;
      BRepBndLib::Add(aF, aBox);
      double v[6] = {0, 0, 0, 0, 0, 0};
      if (!aBox.IsVoid())
        aBox.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
      // TEMP T-105: BSpline parameterisation of the face surface, so the pole
      // / knot census of the port's `GeomBndLib_BSplineSurface` sampling path
      // can be compared against OCCT's on the same entity.
      {
        occ::handle<Geom_BSplineSurface> aBS = occ::down_cast<Geom_BSplineSurface>(aRaw);
        if (!aBS.IsNull())
        {
          double u1 = 0, u2 = 0, vv1 = 0, vv2 = 0;
          aBS->Bounds(u1, u2, vv1, vv2);
          std::cout << std::setprecision(12) << "FID  bspline nbu=" << aBS->NbUPoles()
                    << " nbv=" << aBS->NbVPoles() << " nbu_knots=" << aBS->NbUKnots()
                    << " nbv_knots=" << aBS->NbVKnots() << " uper=" << (aBS->IsUPeriodic() ? 1 : 0)
                    << " vper=" << (aBS->IsVPeriodic() ? 1 : 0) << " ub=[" << u1 << "," << u2
                    << "] vb=[" << vv1 << "," << vv2 << "] vmults=(";
          for (int q = 1; q <= aBS->NbVKnots(); ++q)
          {
            std::cout << (q == 1 ? "" : ",") << aBS->VMultiplicity(q);
          }
          std::cout << ")" << std::endl;
          {
            double au1 = 0, au2 = 0, av1 = 0, av2 = 0;
            anAS.BSpline()->Bounds(au1, au2, av1, av2);
            std::cout << std::setprecision(17) << "FID  adaptor fv=[" << anAS.FirstVParameter()
                      << "," << anAS.LastVParameter() << "] bsplvb=[" << av1 << "," << av2
                      << "] nbv=" << anAS.NbVPoles() << " nbvknots=" << anAS.BSpline()->NbVKnots()
                      << std::endl;
            Bnd_Box aLibBox;
            BndLib_AddSurface::Add(anAS, BRep_Tool::Tolerance(aF), aLibBox);
            double lb[6] = {0, 0, 0, 0, 0, 0};
            if (!aLibBox.IsVoid())
            {
              aLibBox.Get(lb[0], lb[1], lb[2], lb[3], lb[4], lb[5]);
            }
            Bnd_Box aGeomBox =
              GeomBndLib_Surface(anAS).Box(anAS.FirstUParameter(), anAS.LastUParameter(),
                                           anAS.FirstVParameter(), anAS.LastVParameter(),
                                           BRep_Tool::Tolerance(aF));
            double gb[6] = {0, 0, 0, 0, 0, 0};
            if (!aGeomBox.IsVoid())
            {
              aGeomBox.Get(gb[0], gb[1], gb[2], gb[3], gb[4], gb[5]);
            }
            Bnd_Box aPoleBox;
            {
              GeomBndLib_BSplineSurface aEval(anAS.BSpline());
              aPoleBox = aEval.Box(anAS.FirstUParameter(), anAS.LastUParameter(),
                                   anAS.FirstVParameter(), anAS.LastVParameter(),
                                   BRep_Tool::Tolerance(aF));
            }
            double pb[6] = {0, 0, 0, 0, 0, 0};
            if (!aPoleBox.IsVoid())
            {
              aPoleBox.Get(pb[0], pb[1], pb[2], pb[3], pb[4], pb[5]);
            }
            std::cout << "FID  bndlib y=[" << lb[1] << "," << lb[4] << "] geomlib y=[" << gb[1] << ","
                      << gb[4] << "] bspleval y=[" << pb[1] << "," << pb[4] << "]" << std::endl;
            {
              // TEMP T-105: replay the sampling branch exactly as
              // GeomBndLib_BSplineSurface::Box(cxx:152-180) does.
              GeomAdaptor_Surface aGA(anAS.BSpline());
              const int            aNU = 2 * (anAS.BSpline()->UDegree() + 1)
                            * (anAS.BSpline()->NbUKnots() - 1);
              const int aNV = 2 * (anAS.BSpline()->VDegree() + 1)
                              * (anAS.BSpline()->NbVKnots() - 1);
              NCollection_Array1<double> aUs(1, aNU);
              NCollection_Array1<double> aVs(1, aNV);
              for (int q = 1; q <= aNU; ++q)
              {
                aUs.SetValue(q, anAS.FirstUParameter()
                                  + (anAS.LastUParameter() - anAS.FirstUParameter()) * (q - 1)
                                      / (aNU - 1));
              }
              for (int q = 1; q <= aNV; ++q)
              {
                aVs.SetValue(q, anAS.FirstVParameter()
                                  + (anAS.LastVParameter() - anAS.FirstVParameter()) * (q - 1)
                                      / (aNV - 1));
              }
              const GeomGridEval_Surface       anEv(aGA);
              const NCollection_Array2<gp_Pnt> aG = anEv.EvaluateGrid(aUs, aVs);
              double ylo = RealLast(), yhi = -RealLast();
              for (int r = aG.LowerRow(); r <= aG.UpperRow(); ++r)
              {
                for (int c = aG.LowerCol(); c <= aG.UpperCol(); ++c)
                {
                  ylo = std::min(ylo, aG.Value(r, c).Y());
                  yhi = std::max(yhi, aG.Value(r, c).Y());
                }
              }
              std::cout << std::setprecision(17) << "FID  replay nv=" << aNV << " y=[" << ylo << ","
                        << yhi << "]" << std::endl;
              {
                const NCollection_Array1<double>& aFK = anAS.BSpline()->VKnotSequence();
                std::cout << "FID  fk lower=" << aFK.Lower() << " upper=" << aFK.Upper() << " vals=";
                for (int q = aFK.Lower(); q <= aFK.Upper(); ++q)
                {
                  std::cout << aFK.Value(q) << " ";
                }
                std::cout << std::endl;
                double aAdj = 0.0;
                int    aSpan = 0;
                BSplCLib::LocateParameter(anAS.BSpline()->VDegree(), aFK, BSplCLib::NoMults(),
                                          aVs.Value(aNV), anAS.BSpline()->IsVPeriodic(), aSpan,
                                          aAdj);
                std::cout << std::setprecision(17) << "FID  locate v=" << aVs.Value(aNV)
                          << " adj=" << aAdj << " span=" << aSpan << " inperiod="
                          << ElCLib::InPeriod(aVs.Value(aNV), aFK.Value(aFK.Lower() + 2),
                                              aFK.Value(aFK.Upper() - 2))
                          << std::endl;
                gp_Pnt aPAdapt = aGA.Value(0.0, aVs.Value(aNV));
                gp_Pnt aPRaw   = anAS.BSpline()->Value(0.0, aVs.Value(aNV));
                gp_Pnt aPWrap  = anAS.BSpline()->Value(0.0, aAdj);
                std::cout << std::setprecision(17) << "FID  adaptv y=" << aPAdapt.Y()
                          << " z=" << aPAdapt.Z() << " | raw y=" << aPRaw.Y() << " z=" << aPRaw.Z()
                          << " | wrap y=" << aPWrap.Y() << " z=" << aPWrap.Z() << std::endl;
                NCollection_Array1<double> aOneUU(1, 1);
                aOneUU.SetValue(1, anAS.FirstUParameter());
                NCollection_Array1<double> aAllV(1, aNV);
                for (int q = 1; q <= aNV; ++q)
                {
                  aAllV.SetValue(q, aVs.Value(q));
                }
                const NCollection_Array2<gp_Pnt> aCol1 =
                  GeomGridEval_Surface(aGA).EvaluateGrid(aOneUU, aAllV);
                std::cout << std::setprecision(17) << "FID  nu1 k1 y=" << aCol1.Value(1, 1).Y()
                          << " k24 y=" << aCol1.Value(1, aNV).Y()
                          << " z24=" << aCol1.Value(1, aNV).Z() << std::endl;
                NCollection_Array1<double> aTwoV(1, 2);
                aTwoV.SetValue(1, aVs.Value(aNV - 1));
                aTwoV.SetValue(2, aVs.Value(aNV));
                const NCollection_Array2<gp_Pnt> aCol2 =
                  GeomGridEval_Surface(aGA).EvaluateGrid(aOneUU, aTwoV);
                std::cout << std::setprecision(17) << "FID  nu1nv2 y1=" << aCol2.Value(1, 1).Y()
                          << " y2=" << aCol2.Value(1, 2).Y() << std::endl;
                {
                  const NCollection_Array1<double>& aUFK = anAS.BSpline()->UKnotSequence();
                  std::cout << "FID  ufk lower=" << aUFK.Lower() << " upper=" << aUFK.Upper()
                            << " vals=";
                  for (int q = aUFK.Lower(); q <= aUFK.Upper(); ++q)
                  {
                    std::cout << aUFK.Value(q) << " ";
                  }
                  std::cout << std::endl;
                  BSplSLib_Cache aCache(anAS.BSpline()->UDegree(),
                                        anAS.BSpline()->IsUPeriodic(),
                                        aUFK,
                                        anAS.BSpline()->VDegree(),
                                        anAS.BSpline()->IsVPeriodic(),
                                        anAS.BSpline()->VKnotSequence(),
                                        nullptr);
                  aCache.BuildCache(anAS.FirstUParameter(),
                                    anAS.FirstVParameter(),
                                    aUFK,
                                    anAS.BSpline()->VKnotSequence(),
                                    anAS.BSpline()->Poles(),
                                    nullptr);
                  std::cout << std::setprecision(17) << "FID  ucoeff half="
                            << 0.5 * (aUFK.Value(2) - aUFK.Value(1))
                            << " mid=" << 0.5 * (aUFK.Value(1) + aUFK.Value(2)) << std::endl;
                  for (double locV : {-1.0, 0.0, 1.0})
                  {
                    gp_Pnt aP;
                    aCache.D0Local(0.0, locV, aP);
                    std::cout << std::setprecision(17) << "FID  cache locv=" << locV
                              << " y=" << aP.Y() << " z=" << aP.Z() << std::endl;
                  }
                }
              }
              const int aUR = aG.LowerRow();
              {
                const NCollection_Array1<double>& aFK2 = anAS.BSpline()->VKnotSequence();
                for (int c = aG.LowerCol(); c <= aG.UpperCol(); ++c)
                {
                  double aAdj = 0.0;
                  int    aSp = 0;
                  BSplCLib::LocateParameter(anAS.BSpline()->VDegree(), aFK2, BSplCLib::NoMults(),
                                            aVs.Value(c), anAS.BSpline()->IsVPeriodic(), aSp, aAdj);
                  const double aStart = aFK2.Value(aSp);
                  const double aHalf = 0.5 * (aFK2.Value(aSp + 1) - aStart);
                  const double aMid = aStart + aHalf;
                  const double aLoc = (aAdj - aMid) / aHalf;
                  std::cout << std::setprecision(15) << "FID  span k=" << c << " v=" << aVs.Value(c)
                            << " adj=" << aAdj << " sidx=" << aSp << " half=" << aHalf
                            << " loc=" << aLoc << std::endl;
                }
                for (int r = aG.LowerRow(); r <= aG.UpperRow(); ++r)
                {
                  std::cout << std::setprecision(15) << "FID  col24 row=" << r
                            << " y=" << aG.Value(r, aG.UpperCol()).Y()
                            << " z=" << aG.Value(r, aG.UpperCol()).Z() << std::endl;
                }
              }
              for (int c = aG.LowerCol(); c <= aG.UpperCol(); ++c)
              {
                std::cout << std::setprecision(12) << "FID  ry k=" << c << " v=" << aVs.Value(c)
                          << " y=" << aG.Value(aUR, c).Y() << " z=" << aG.Value(aUR, c).Z()
                          << " yraw=" << anAS.BSpline()->Value(aUs.Value(aUR), aVs.Value(c)).Y()
                          << std::endl;
              }
            }
          }
          if (argc > 4 && std::string(argv[4]) == "--gridv")
          {
            // TEMP T-105: the v grid `GeomBndLib_BSplineSurface::Box` samples
            // when the face UV box leaves the surface window, at u = UMin.
            double fu1 = 0, fu2 = 0, fv1 = 0, fv2 = 0;
            BRepTools::UVBounds(aF, fu1, fu2, fv1, fv2);
            int nu = 2 * (aBS->UDegree() + 1) * (aBS->NbUKnots() - 1);
            int nv = 2 * (aBS->VDegree() + 1) * (aBS->NbVKnots() - 1);
            nu = std::min(50, nu);
            nv = std::min(50, nv);
            std::cout << std::setprecision(17) << "GRIDV faceuv=[" << fu1 << "," << fu2 << "],["
                      << fv1 << "," << fv2 << "] nu=" << nu << " nv=" << nv << std::endl;
            for (int j = 1; j <= nv; ++j)
            {
              const double vp = fv1 + (fv2 - fv1) * (j - 1) / (nv - 1);
              const gp_Pnt p  = aBS->Value(fu1, vp);
              std::cout << "GRIDV j=" << j << " v=" << vp << " y=" << p.Y() << " z=" << p.Z()
                        << std::endl;
            }
          }
        }
      }
      std::cout << std::fixed << std::setprecision(6) << "FID face=" << k << " id=" << id
                << " surf=" << (int)anAS.GetType()
                << " raw=" << (aRaw.IsNull() ? "null" : aRaw->DynamicType()->Name())
                << " nsing=" << aNs << " uclosed=" << aUc << " vclosed=" << aVc << " bbox=(" << v[0]
                << "," << v[1] << "," << v[2] << ")-(" << v[3] << "," << v[4] << "," << v[5] << ")\n";
      int wi = 0;
      for (TopExp_Explorer we(aF, TopAbs_WIRE); we.More(); we.Next(), ++wi)
      {
        int ne = 0;
        for (TopExp_Explorer ee(we.Current(), TopAbs_EDGE); ee.More(); ee.Next())
          ++ne;
        std::cout << "FID  wire[" << wi << "] nEdges=" << ne << "\n";
        int ei = 0;
        for (TopExp_Explorer ee(we.Current(), TopAbs_EDGE); ee.More(); ee.Next(), ++ei)
        {
          const TopoDS_Edge E = TopoDS::Edge(ee.Current());
          TopoDS_Vertex     vf, vl;
          TopExp::Vertices(E, vf, vl);
          std::cout << std::setprecision(6) << "FID   e[" << ei << "] ori=" << (int)E.Orientation()
                    << " deg=" << (BRep_Tool::Degenerated(E) ? 1 : 0);
          if (!vf.IsNull())
          {
            const gp_Pnt pf = BRep_Tool::Pnt(vf), pl = BRep_Tool::Pnt(vl);
            std::cout << " first=(" << pf.X() << "," << pf.Y() << "," << pf.Z() << ") last=("
                      << pl.X() << "," << pl.Y() << "," << pl.Z() << ")";
          }
          else
          {
            std::cout << " first=null last=null";
          }
          double                        f = 0, l = 0;
          const occ::handle<Geom_Curve>& aC3 = BRep_Tool::Curve(E, f, l);
          std::cout << " c3=" << (aC3.IsNull() ? "null" : aC3->DynamicType()->Name())
                    << " r3=" << f << ".." << l;
          double                            f2 = 0, l2 = 0;
          const occ::handle<Geom2d_Curve>& aC2 = BRep_Tool::CurveOnSurface(E, aF, f2, l2);
          std::cout << " c2=" << (aC2.IsNull() ? "null" : aC2->DynamicType()->Name())
                    << " r2=" << f2 << ".." << l2;
          if (!aC2.IsNull())
          {
            // TEMP T-104: pcurve own range + control-net hull (live and segmented).
            std::cout << " c2own=" << std::setprecision(9) << aC2->FirstParameter() << ".."
                      << aC2->LastParameter();
            occ::handle<Geom2d_BSplineCurve> aBS = occ::down_cast<Geom2d_BSplineCurve>(aC2);
            if (!aBS.IsNull())
            {
              Bnd_Box2d pb;
              for (int q = 1; q <= aBS->NbPoles(); ++q)
              {
                pb.Add(aBS->Pole(q));
              }
              double x1, y1, x2, y2;
              pb.Get(x1, y1, x2, y2);
              std::cout << " nbpoles=" << aBS->NbPoles() << " polebox=(" << x1 << "," << y1 << ")-("
                        << x2 << "," << y2 << ")";
              occ::handle<Geom2d_BSplineCurve> aCopy = occ::down_cast<Geom2d_BSplineCurve>(aBS->Copy());
              try
              {
                aCopy->Segment(f2, l2);
                Bnd_Box2d sb;
                for (int q = 1; q <= aCopy->NbPoles(); ++q)
                {
                  sb.Add(aCopy->Pole(q));
                }
                double a1, b1, a2, b2;
                sb.Get(a1, b1, a2, b2);
                std::cout << " nbpoles2=" << aCopy->NbPoles() << " segbox=(" << a1 << "," << b1 << ")-("
                          << a2 << "," << b2 << ")";
              }
              catch (const Standard_Failure&)
              {
                std::cout << " segthrow";
              }
            }
          }
          std::cout << "\n";
        }
      }
    }
    return 0;
  }
  return std::nullopt;
}
