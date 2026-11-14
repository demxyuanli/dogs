//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use super::ShapeAnalysisSurface;

impl ShapeAnalysisSurface {
    /// `ShapeAnalysis_Surface::IsUClosed` — cxx control-flow cite block.
    pub fn cxx_is_uclosed(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::IsUClosed(const double preci)
        // {
        //   double prec      = std::max(preci, Precision::Confusion());
        //   double anUmidVal = -1.;
        //   if (myUCloseVal < 0)
        //   {
        //     //    Faut calculer : calculs minimaux
        //     double uf, ul, vf, vl;
        //     Bounds(uf, ul, vf, vl); // modified by rln on 12/11/97 mySurf-> is deleted
        //     // mySurf->Bounds (uf,ul,vf,vl);
        //     RestrictBounds(uf, ul, vf, vl);
        //     myUDelt = std::abs(ul - uf) / 20; // modified by rln 11/11/97 instead of 10
        //                                       // because of the example when 10 was not enough
        //     if (mySurf->IsUClosed())
        //     {
        //       myUCloseVal = 0.;
        //       myUDelt     = 0.;
        //       myGap       = 0.;
        //       return true;
        //     }
        // 
        //     // Calculs adaptes
        //     // #67 rln S4135
        //     GeomAdaptor_Surface& SurfAdapt = *Adaptor3d();
        //     GeomAbs_SurfaceType  surftype  = SurfAdapt.GetType();
        //     if (mySurf->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)))
        //     {
        //       surftype = GeomAbs_OtherSurface;
        //     }
        // 
        //     switch (surftype)
        //     {
        //       case GeomAbs_Plane: {
        //         myUCloseVal = RealLast();
        //         break;
        //       }
        //       case GeomAbs_SurfaceOfExtrusion: { //: c8 abv 03 Mar 98: UKI60094 #753: process
        //                                          //: Geom_SurfaceOfLinearExtrusion
        //         occ::handle<Geom_SurfaceOfLinearExtrusion> extr =
        //           occ::down_cast<Geom_SurfaceOfLinearExtrusion>(mySurf);
        //         occ::handle<Geom_Curve> crv = extr->BasisCurve();
        //         double                  f   = crv->FirstParameter();
        //         double                  l   = crv->LastParameter();
        //         //: r3 abv (smh) 30 Mar 99: protect against unexpected signals
        //         if (!Precision::IsInfinite(f) && !Precision::IsInfinite(l))
        //         {
        //           gp_Pnt p1   = crv->Value(f);
        //           gp_Pnt p2   = crv->Value(l);
        //           myUCloseVal = p1.SquareDistance(p2);
        //           gp_Pnt pm   = crv->Value((f + l) / 2.);
        //           anUmidVal   = p1.SquareDistance(pm);
        //         }
        //         else
        //         {
        //           myUCloseVal = RealLast();
        //         }
        //         break;
        //       }
        //       case GeomAbs_BSplineSurface: {
        //         occ::handle<Geom_BSplineSurface> bs      = occ::down_cast<Geom_BSplineSurface>(mySurf);
        //         int                              nbup    = bs->NbUPoles();
        //         double                           distmin = RealLast();
        //         if (bs->IsUPeriodic())
        //         {
        //           myUCloseVal = 0;
        //           myUDelt     = 0;
        //         }
        //         else if (nbup < 3)
        //         { // modified by rln on 12/11/97
        //           myUCloseVal = RealLast();
        //         }
        //         else if (bs->IsURational() ||
        //                  // #6 rln 20/02/98 ProSTEP ug_exhaust-A.stp entity #18360 (Uclosed BSpline,
        //                  // but multiplicity of boundary knots != degree + 1)
        //                  bs->UMultiplicity(1) != bs->UDegree() + 1 || // #6 //:h4: #6 moved
        //                  bs->UMultiplicity(bs->NbUKnots()) != bs->UDegree() + 1)
        //         { // #6 //:h4
        //           int    nbvk = bs->NbVKnots();
        //           double v    = bs->VKnot(1);
        //           gp_Pnt p1   = SurfAdapt.Value(uf, v);
        //           gp_Pnt p2   = SurfAdapt.Value(ul, v);
        //           myUCloseVal = p1.SquareDistance(p2);
        //           gp_Pnt pm   = SurfAdapt.Value((uf + ul) / 2., v);
        //           anUmidVal   = p1.SquareDistance(pm);
        //           distmin     = myUCloseVal;
        //           for (int i = 2; i <= nbvk; i++)
        //           {
        //             v            = 0.5 * (bs->VKnot(i - 1) + bs->VKnot(i));
        //             p1           = bs->Value(uf, v);
        //             p2           = bs->Value(ul, v);
        //             double aDist = p1.SquareDistance(p2);
        //             if (aDist > myUCloseVal)
        //             {
        //               myUCloseVal = aDist;
        //               pm          = bs->Value((uf + ul) / 2., v);
        //               anUmidVal   = p1.SquareDistance(pm);
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myUDelt = std::min(myUDelt, 0.5 * SurfAdapt.UResolution(distmin)); // #4 smh
        //         }
        //         else
        //         {
        //           int nbvp    = bs->NbVPoles();
        //           myUCloseVal = bs->Pole(1, 1).SquareDistance(bs->Pole(nbup, 1));
        //           anUmidVal   = bs->Pole(1, 1).SquareDistance(bs->Pole(nbup / 2 + 1, 1));
        //           distmin     = myUCloseVal;
        //           for (int i = 2; i <= nbvp; i++)
        //           {
        //             double aDist = bs->Pole(1, i).SquareDistance(bs->Pole(nbup, i));
        //             if (aDist > myUCloseVal)
        //             {
        //               myUCloseVal = aDist;
        //               anUmidVal   = bs->Pole(1, i).SquareDistance(bs->Pole(nbup / 2 + 1, i));
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myUDelt = std::min(myUDelt, 0.5 * SurfAdapt.UResolution(distmin)); // #4 smh
        //         }
        //         break;
        //       }
        //       case GeomAbs_BezierSurface: {
        //         occ::handle<Geom_BezierSurface> bz      = occ::down_cast<Geom_BezierSurface>(mySurf);
        //         int                             nbup    = bz->NbUPoles();
        //         double                          distmin = RealLast();
        //         if (nbup < 3)
        //         {
        //           myUCloseVal = RealLast();
        //         }
        //         else
        //         {
        //           int nbvp    = bz->NbVPoles();
        //           myUCloseVal = bz->Pole(1, 1).SquareDistance(bz->Pole(nbup, 1));
        //           anUmidVal   = bz->Pole(1, 1).SquareDistance(bz->Pole(nbup / 2 + 1, 1));
        //           distmin     = myUCloseVal;
        //           for (int i = 1; i <= nbvp; i++)
        //           {
        //             double aDist = bz->Pole(1, i).SquareDistance(bz->Pole(nbup, i));
        //             if (aDist > myUCloseVal)
        //             {
        //               myUCloseVal = aDist;
        //               anUmidVal   = bz->Pole(1, i).SquareDistance(bz->Pole(nbup / 2 + 1, i));
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myUDelt = std::min(myUDelt, 0.5 * SurfAdapt.UResolution(distmin)); // #4 smh
        //         }
        //         break;
        //       }
        //       default: { // Geom_RectangularTrimmedSurface and Geom_OffsetSurface
        //         double distmin  = RealLast();
        //         int    nbpoints = 101; // can be revised
        //         gp_Pnt p1       = SurfAdapt.Value(uf, vf);
        //         gp_Pnt p2       = SurfAdapt.Value(ul, vf);
        //         myUCloseVal     = p1.SquareDistance(p2);
        //         gp_Pnt pm       = SurfAdapt.Value((uf + ul) / 2, vf);
        //         anUmidVal       = p1.SquareDistance(pm);
        //         distmin         = myUCloseVal;
        //         for (int i = 1; i < nbpoints; i++)
        //         {
        //           double vparam = vf + (vl - vf) * i / (nbpoints - 1);
        //           p1            = SurfAdapt.Value(uf, vparam);
        //           p2            = SurfAdapt.Value(ul, vparam);
        //           double aDist  = p1.SquareDistance(p2);
        //           if (aDist > myUCloseVal)
        //           {
        //             myUCloseVal = aDist;
        //             pm          = SurfAdapt.Value((uf + ul) / 2, vparam);
        //             anUmidVal   = p1.SquareDistance(pm);
        //           }
        //           else
        //           {
        //             distmin = std::min(distmin, aDist);
        //           }
        //         }
        //         distmin = std::sqrt(distmin);
        //         myUDelt = std::min(myUDelt, 0.5 * SurfAdapt.UResolution(distmin)); // #4 smh
        //         break;
        //       }
        //     } // switch
        //     myGap       = sqrt(myUCloseVal);
        //     myUCloseVal = myGap;
        //   }
        // 
        //   if (anUmidVal > 0. && myUCloseVal > sqrt(anUmidVal))
        //   {
        //     myUCloseVal = RealLast();
        //     return false;
        //   }
        // 
        //   return (myUCloseVal <= prec);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::IsVClosed` — cxx control-flow cite block.
    pub fn cxx_is_vclosed(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::IsVClosed(const double preci)
        // {
        //   double prec     = std::max(preci, Precision::Confusion());
        //   double aVmidVal = -1.;
        //   if (myVCloseVal < 0)
        //   {
        //     //    Faut calculer : calculs minimaux
        //     double uf, ul, vf, vl;
        //     Bounds(uf, ul, vf, vl); // modified by rln on 12/11/97 mySurf-> is deleted
        //                             //     mySurf->Bounds (uf,ul,vf,vl);
        //     RestrictBounds(uf, ul, vf, vl);
        //     myVDelt = std::abs(vl - vf) / 20; // 2; rln S4135
        //                                       // because of the example when 10 was not enough
        //     if (mySurf->IsVClosed())
        //     {
        //       myVCloseVal = 0.;
        //       myVDelt     = 0.;
        //       myGap       = 0.;
        //       return true;
        //     }
        // 
        //     //    Calculs adaptes
        //     // #67 rln S4135
        //     GeomAdaptor_Surface& SurfAdapt = *Adaptor3d();
        //     GeomAbs_SurfaceType  surftype  = SurfAdapt.GetType();
        //     if (mySurf->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)))
        //     {
        //       surftype = GeomAbs_OtherSurface;
        //     }
        // 
        //     switch (surftype)
        //     {
        //       case GeomAbs_Plane:
        //       case GeomAbs_Cone:
        //       case GeomAbs_Cylinder:
        //       case GeomAbs_Sphere:
        //       case GeomAbs_SurfaceOfExtrusion: {
        //         myVCloseVal = RealLast();
        //         break;
        //       }
        //       case GeomAbs_SurfaceOfRevolution: {
        //         occ::handle<Geom_SurfaceOfRevolution> revol =
        //           occ::down_cast<Geom_SurfaceOfRevolution>(mySurf);
        //         occ::handle<Geom_Curve> crv = revol->BasisCurve();
        //         gp_Pnt                  p1  = crv->Value(crv->FirstParameter());
        //         gp_Pnt                  p2  = crv->Value(crv->LastParameter());
        //         myVCloseVal                 = p1.SquareDistance(p2);
        //         break;
        //       }
        //       case GeomAbs_BSplineSurface: {
        //         occ::handle<Geom_BSplineSurface> bs      = occ::down_cast<Geom_BSplineSurface>(mySurf);
        //         int                              nbvp    = bs->NbVPoles();
        //         double                           distmin = RealLast();
        //         if (bs->IsVPeriodic())
        //         {
        //           myVCloseVal = 0;
        //           myVDelt     = 0;
        //         }
        //         else if (nbvp < 3)
        //         { // modified by rln on 12/11/97
        //           myVCloseVal = RealLast();
        //         }
        //         else if (bs->IsVRational() || bs->VMultiplicity(1) != bs->VDegree() + 1 || // #6 //:h4
        //                  bs->VMultiplicity(bs->NbVKnots()) != bs->VDegree() + 1)
        //         { // #6 //:h4
        //           int    nbuk = bs->NbUKnots();
        //           double u    = bs->UKnot(1);
        //           gp_Pnt p1   = SurfAdapt.Value(u, vf);
        //           gp_Pnt p2   = SurfAdapt.Value(u, vl);
        //           myVCloseVal = p1.SquareDistance(p2);
        //           gp_Pnt pm   = SurfAdapt.Value(u, (vf + vl) / 2.);
        //           aVmidVal    = p1.SquareDistance(pm);
        //           distmin     = myVCloseVal;
        //           for (int i = 2; i <= nbuk; i++)
        //           {
        //             u            = 0.5 * (bs->UKnot(i - 1) + bs->UKnot(i));
        //             p1           = SurfAdapt.Value(u, vf);
        //             p2           = SurfAdapt.Value(u, vl);
        //             double aDist = p1.SquareDistance(p2);
        //             if (aDist > myVCloseVal)
        //             {
        //               myVCloseVal = aDist;
        //               pm          = SurfAdapt.Value(u, (vf + vl) / 2);
        //               aVmidVal    = p1.SquareDistance(pm);
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myVDelt = std::min(myVDelt, 0.5 * SurfAdapt.VResolution(distmin)); // #4 smh
        //         }
        //         else
        //         {
        //           int nbup    = bs->NbUPoles();
        //           myVCloseVal = bs->Pole(1, 1).SquareDistance(bs->Pole(1, nbvp));
        //           aVmidVal    = bs->Pole(1, 1).SquareDistance(bs->Pole(1, nbvp / 2 + 1));
        //           distmin     = myVCloseVal;
        //           for (int i = 2; i <= nbup; i++)
        //           {
        //             double aDist = bs->Pole(i, 1).SquareDistance(bs->Pole(i, nbvp));
        //             if (aDist > myVCloseVal)
        //             {
        //               myVCloseVal = aDist;
        //               aVmidVal    = bs->Pole(i, 1).SquareDistance(bs->Pole(i, nbvp / 2 + 1));
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myVDelt = std::min(myVDelt, 0.5 * SurfAdapt.VResolution(distmin)); // #4 smh
        //         }
        //         break;
        //       }
        //       case GeomAbs_BezierSurface: {
        //         occ::handle<Geom_BezierSurface> bz      = occ::down_cast<Geom_BezierSurface>(mySurf);
        //         int                             nbvp    = bz->NbVPoles();
        //         double                          distmin = RealLast();
        //         if (nbvp < 3)
        //         {
        //           myVCloseVal = RealLast();
        //         }
        //         else
        //         {
        //           int nbup    = bz->NbUPoles();
        //           myVCloseVal = bz->Pole(1, 1).SquareDistance(bz->Pole(1, nbvp));
        //           aVmidVal    = bz->Pole(1, 1).SquareDistance(bz->Pole(1, nbvp / 2 + 1));
        //           distmin     = myVCloseVal;
        //           for (int i = 2; i <= nbup; i++)
        //           {
        //             double aDist = bz->Pole(i, 1).SquareDistance(bz->Pole(i, nbvp));
        //             if (aDist > myVCloseVal)
        //             {
        //               myVCloseVal = aDist;
        //               aVmidVal    = bz->Pole(i, 1).SquareDistance(bz->Pole(i, nbvp / 2 + 1));
        //             }
        //             else
        //             {
        //               distmin = std::min(distmin, aDist);
        //             }
        //           }
        //           distmin = std::sqrt(distmin);
        //           myVDelt = std::min(myVDelt, 0.5 * SurfAdapt.VResolution(distmin)); // #4 smh
        //         }
        //         break;
        //       }
        //       default: { // Geom_RectangularTrimmedSurface and Geom_OffsetSurface
        //         double distmin  = RealLast();
        //         int    nbpoints = 101; // can be revised
        //         gp_Pnt p1       = SurfAdapt.Value(uf, vf);
        //         gp_Pnt p2       = SurfAdapt.Value(uf, vl);
        //         gp_Pnt pm       = SurfAdapt.Value(uf, (vf + vl) / 2);
        //         myVCloseVal     = p1.SquareDistance(p2);
        //         aVmidVal        = p1.SquareDistance(pm);
        //         distmin         = myVCloseVal;
        //         for (int i = 1; i < nbpoints; i++)
        //         {
        //           double uparam = uf + (ul - uf) * i / (nbpoints - 1);
        //           p1            = SurfAdapt.Value(uparam, vf);
        //           p2            = SurfAdapt.Value(uparam, vl);
        //           double aDist  = p1.SquareDistance(p2);
        //           if (aDist > myVCloseVal)
        //           {
        //             myVCloseVal = aDist;
        //             pm          = SurfAdapt.Value(uparam, (vf + vl) / 2);
        //             aVmidVal    = p1.SquareDistance(pm);
        //           }
        //           else
        //           {
        //             distmin = std::min(distmin, aDist);
        //           }
        //         }
        //         distmin = std::sqrt(distmin);
        //         myVDelt = std::min(myVDelt, 0.5 * SurfAdapt.VResolution(distmin)); // #4 smh
        //         break;
        //       }
        //     } // switch
        //     myGap       = std::sqrt(myVCloseVal);
        //     myVCloseVal = myGap;
        //   }
        // 
        //   if (aVmidVal > 0. && myVCloseVal > sqrt(aVmidVal))
        //   {
        //     myVCloseVal = RealLast();
        //     return false;
        //   }
        // 
        //   return (myVCloseVal <= prec);
        // }
        let _ = self;
    }
}
