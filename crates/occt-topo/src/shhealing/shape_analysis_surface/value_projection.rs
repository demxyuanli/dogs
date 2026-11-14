//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use super::ShapeAnalysisSurface;

impl ShapeAnalysisSurface {
    pub fn cxx_surface_newton(&mut self) {
        // int ShapeAnalysis_Surface::SurfaceNewton(const gp_Pnt2d& p2dPrev,
        //                                          const gp_Pnt&   P3D,
        //                                          const double    preci,
        //                                          gp_Pnt2d&       sol)
        // {
        //   GeomAdaptor_Surface& SurfAdapt = *Adaptor3d();
        //   double               uf, ul, vf, vl;
        //   Bounds(uf, ul, vf, vl);
        //   double du = SurfAdapt.UResolution(preci);
        //   double dv = SurfAdapt.VResolution(preci);
        //   double UF = uf - du, UL = ul + du;
        //   double VF = vf - dv, VL = vl + dv;
        // 
        //   // int fail = 0;
        //   constexpr double Tol  = Precision::Confusion();
        //   constexpr double Tol2 = Tol * Tol; //, rs2p=1e10;
        //   double           U = p2dPrev.X(), V = p2dPrev.Y();
        //   gp_Vec           rsfirst = P3D.XYZ() - Value(U, V).XYZ(); // pdn
        //   for (int i = 0; i < 25; i++)
        //   {
        //     gp_Vec ru, rv, ruu, rvv, ruv;
        //     gp_Pnt pnt;
        //     SurfAdapt.D2(U, V, pnt, ru, rv, ruu, rvv, ruv);
        // 
        //     // normal
        //     double ru2 = ru * ru, rv2 = rv * rv;
        //     gp_Vec n    = ru ^ rv;
        //     double nrm2 = n.SquareMagnitude();
        //     if (nrm2 < 1e-10 || Precision::IsPositiveInfinite(nrm2))
        //     {
        //       break; // n == 0, use standard
        //     }
        // 
        //     // descriminant
        //     gp_Vec rs   = P3D.XYZ() - Value(U, V).XYZ();
        //     double rSuu = (rs * ruu);
        //     double rSvv = (rs * rvv);
        //     double rSuv = (rs * ruv);
        //     double D = -nrm2 + rv2 * rSuu + ru2 * rSvv - 2 * rSuv * (ru * rv) + rSuv * rSuv - rSuu * rSvv;
        //     if (fabs(D) < 1e-10)
        //     {
        //       break; // bad case; use standard
        //     }
        // 
        //     // compute step
        //     double fract = 1. / D;
        //     du           = (rs * ((n ^ rv) + ru * rSvv - rv * rSuv)) * fract;
        //     dv           = (rs * ((ru ^ n) + rv * rSuu - ru * rSuv)) * fract;
        //     U += du;
        //     V += dv;
        //     if (U < UF || U > UL || V < VF || V > VL)
        //     {
        //       break;
        //     }
        //     // check that iterations do not diverge
        //     // pdn    double rs2 = rs.SquareMagnitude();
        //     //    if ( rs2 > 4.*rs2p ) break;
        //     //    rs2p = rs2;
        // 
        //     // test the step by uv and deviation from the solution
        //     double aResolution = std::max(1e-12, (U + V) * 10e-16);
        //     if (fabs(du) + fabs(dv) > aResolution)
        //     {
        //       continue; // Precision::PConfusion()  continue;
        //     }
        // 
        //     // if ( U < UF || U > UL || V < VF || V > VL ) break;
        // 
        //     // pdn PRO10109 4517: protect against wrong result
        //     double rs2 = rs.SquareMagnitude();
        //     if (rs2 > rsfirst.SquareMagnitude())
        //     {
        //       break;
        //     }
        // 
        //     double rsn = rs * n;
        //     if (rs2 - rsn * rsn / nrm2 > Tol2)
        //     {
        //       break;
        //     }
        // 
        //     //  if ( rs2 > 100 * preci * preci ) { fail = 6; break; }
        // 
        //     // OK, return the result
        //     //	std::cout << "Newton: solution found in " << i+1 << " iterations" << std::endl;
        //     sol.SetCoord(U, V);
        // 
        //     return (nrm2 < 0.01 * ru2 * rv2 ? 2 : 1); //: q6
        //   }
        //   //      std::cout << "Newton: failed after " << i+1 << " iterations (fail " << fail << " )" <<
        //   //      std::endl;
        //   return false;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::NextValueOfUV` — cxx control-flow cite block.
    pub fn cxx_next_value_of_uv(&mut self) {
        // 
        // gp_Pnt2d ShapeAnalysis_Surface::NextValueOfUV(const gp_Pnt2d& p2dPrev,
        //                                               const gp_Pnt&   P3D,
        //                                               const double    preci,
        //                                               const double    maxpreci)
        // {
        //   GeomAdaptor_Surface& SurfAdapt = *Adaptor3d();
        //   GeomAbs_SurfaceType  surftype  = SurfAdapt.GetType();
        // 
        //   switch (surftype)
        //   {
        //     case GeomAbs_BezierSurface:
        //     case GeomAbs_BSplineSurface:
        //     case GeomAbs_SurfaceOfExtrusion:
        //     case GeomAbs_SurfaceOfRevolution:
        //     case GeomAbs_OffsetSurface:
        // 
        //     {
        //       if (surftype == GeomAbs_BSplineSurface)
        //       {
        //         occ::handle<Geom_BSplineSurface> aBSpline = SurfAdapt.BSpline();
        // 
        //         // Check near to knot position ~ near to C0 points on U isoline.
        //         if (SurfAdapt.UContinuity() == GeomAbs_C0)
        //         {
        //           int aMinIndex = aBSpline->FirstUKnotIndex();
        //           int aMaxIndex = aBSpline->LastUKnotIndex();
        //           for (int anIdx = aMinIndex; anIdx <= aMaxIndex; ++anIdx)
        //           {
        //             double aKnot = aBSpline->UKnot(anIdx);
        //             if (std::abs(aKnot - p2dPrev.X()) < Precision::Confusion())
        //             {
        //               return ValueOfUV(P3D, preci);
        //             }
        //           }
        //         }
        // 
        //         // Check near to knot position ~ near to C0 points on U isoline.
        //         if (SurfAdapt.VContinuity() == GeomAbs_C0)
        //         {
        //           int aMinIndex = aBSpline->FirstVKnotIndex();
        //           int aMaxIndex = aBSpline->LastVKnotIndex();
        //           for (int anIdx = aMinIndex; anIdx <= aMaxIndex; ++anIdx)
        //           {
        //             double aKnot = aBSpline->VKnot(anIdx);
        //             if (std::abs(aKnot - p2dPrev.Y()) < Precision::Confusion())
        //             {
        //               return ValueOfUV(P3D, preci);
        //             }
        //           }
        //         }
        //       }
        // 
        //       gp_Pnt2d sol;
        //       int      res = SurfaceNewton(p2dPrev, P3D, preci, sol);
        //       if (res != 0)
        //       {
        //         double gap = P3D.Distance(Value(sol));
        //         if (res == 2 || //: q6 abv 19 Mar 99: protect against strange attractors
        //             (maxpreci > 0. && gap - maxpreci > Precision::Confusion()))
        //         { //: q1: check with maxpreci
        //           double U = sol.X(), V = sol.Y();
        //           myGap = UVFromIso(P3D, preci, U, V);
        //           //	  gp_Pnt2d p = ValueOfUV ( P3D, preci );
        //           if (gap >= myGap)
        //           {
        //             return gp_Pnt2d(U, V);
        //           }
        //         }
        //         myGap = gap;
        //         return sol;
        //       }
        //     }
        //     break;
        //     default:
        //       break;
        //   }
        //   return ValueOfUV(P3D, preci);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::ValueOfUV` — cxx control-flow cite block.
    pub fn cxx_value_of_uv(&mut self) {
        // 
        // gp_Pnt2d ShapeAnalysis_Surface::ValueOfUV(const gp_Pnt& P3D, const double preci)
        // {
        //   GeomAdaptor_Surface& SurfAdapt = *Adaptor3d();
        //   double               S = 0., T = 0.;
        //   myGap         = -1.;  // devra etre calcule
        //   bool computed = true; // a priori
        // 
        //   double uf, ul, vf, vl;
        //   Bounds(uf, ul, vf, vl); // modified by rln on 12/11/97 mySurf-> is deleted
        // 
        //   { //: c9 abv 3 Mar 98: UKI60107-1 #350: to prevent 'catch' from catching exception raising below
        //     //: it
        //     try
        //     { // ajout CKY 30-DEC-1997 (cf ProStep TR6 r_89-ug)
        //       OCC_CATCH_SIGNALS
        //       GeomAbs_SurfaceType surftype = SurfAdapt.GetType();
        //       switch (surftype)
        //       {
        // 
        //         case GeomAbs_Plane: {
        //           gp_Pln Plane = SurfAdapt.Plane();
        //           ElSLib::Parameters(Plane, P3D, S, T);
        //           break;
        //         }
        //         case GeomAbs_Cylinder: {
        //           gp_Cylinder Cylinder = SurfAdapt.Cylinder();
        //           ElSLib::Parameters(Cylinder, P3D, S, T);
        //           S += ShapeAnalysis::AdjustByPeriod(S, 0.5 * (uf + ul), 2 * M_PI);
        //           break;
        //         }
        //         case GeomAbs_Cone: {
        //           gp_Cone Cone = SurfAdapt.Cone();
        //           ElSLib::Parameters(Cone, P3D, S, T);
        //           S += ShapeAnalysis::AdjustByPeriod(S, 0.5 * (uf + ul), 2 * M_PI);
        //           break;
        //         }
        //         case GeomAbs_Sphere: {
        //           gp_Sphere Sphere = SurfAdapt.Sphere();
        //           ElSLib::Parameters(Sphere, P3D, S, T);
        //           S += ShapeAnalysis::AdjustByPeriod(S, 0.5 * (uf + ul), 2 * M_PI);
        //           break;
        //         }
        //         case GeomAbs_Torus: {
        //           gp_Torus Torus = SurfAdapt.Torus();
        //           ElSLib::Parameters(Torus, P3D, S, T);
        //           S += ShapeAnalysis::AdjustByPeriod(S, 0.5 * (uf + ul), 2 * M_PI);
        //           T += ShapeAnalysis::AdjustByPeriod(T, 0.5 * (vf + vl), 2 * M_PI);
        //           break;
        //         }
        //         case GeomAbs_BezierSurface:
        //         case GeomAbs_BSplineSurface:
        //         case GeomAbs_SurfaceOfExtrusion:
        //         case GeomAbs_SurfaceOfRevolution:
        //         case GeomAbs_OffsetSurface: //: d0 abv 3 Mar 98: UKI60107-1 #350
        //         {
        //           S = (uf + ul) / 2;
        //           T = (vf + vl) / 2; // yaura aumoins qqchose
        //                              // pdn to fix hangs PRO17015
        //           if ((surftype == GeomAbs_SurfaceOfExtrusion) && Precision::IsInfinite(uf)
        //               && Precision::IsInfinite(ul))
        //           {
        //             // conic case
        //             gp_Pnt2d prev(S, T);
        //             gp_Pnt2d solution;
        //             if (SurfaceNewton(prev, P3D, preci, solution) != 0)
        //             {
        // #ifdef OCCT_DEBUG
        //               std::cout << "Newton found point on conic extrusion" << std::endl;
        // #endif
        //               return solution;
        //             }
        // #ifdef OCCT_DEBUG
        //             std::cout << "Newton failed point on conic extrusion" << std::endl;
        // #endif
        //             uf = -500;
        //             ul = 500;
        //           }
        // 
        //           RestrictBounds(uf, ul, vf, vl);
        // 
        //           //: 30 by abv 2.12.97: speed optimization
        //           // code is taken from GeomAPI_ProjectPointOnSurf
        //           if (!myExtOK)
        //           {
        //             //      double du = std::abs(ul-uf)/100;  double dv = std::abs(vl-vf)/100;
        //             //      if (IsUClosed()) du = 0;  if (IsVClosed()) dv = 0;
        //             //  Forcer appel a IsU-VClosed
        //             if (myUCloseVal < 0)
        //             {
        //               IsUClosed();
        //             }
        //             if (myVCloseVal < 0)
        //             {
        //               IsVClosed();
        //             }
        //             double du = 0., dv = 0.;
        //             // extension of the surface range is limited to non-offset surfaces as the latter
        //             // can throw exception (e.g. Geom_UndefinedValue) when computing value - see id23943
        //             if (!mySurf->IsKind(STANDARD_TYPE(Geom_OffsetSurface)))
        //             {
        //               // modified by rln during fixing CSR # BUC60035 entity #D231
        //               du = std::min(myUDelt, SurfAdapt.UResolution(preci));
        //               dv = std::min(myVDelt, SurfAdapt.VResolution(preci));
        //             }
        //             constexpr double Tol = Precision::PConfusion();
        //             myExtPS.SetFlag(Extrema_ExtFlag_MIN);
        //             myExtPS.Initialize(SurfAdapt, uf - du, ul + du, vf - dv, vl + dv, Tol, Tol);
        //             myExtOK = true;
        //           }
        //           myExtPS.Perform(P3D);
        //           int nPSurf = (myExtPS.IsDone() ? myExtPS.NbExt() : 0);
        // 
        //           if (nPSurf > 0)
        //           {
        //             double dist2Min = myExtPS.SquareDistance(1);
        //             int    indMin   = 1;
        //             for (int sol = 2; sol <= nPSurf; sol++)
        //             {
        //               double dist2 = myExtPS.SquareDistance(sol);
        //               if (dist2Min > dist2)
        //               {
        //                 dist2Min = dist2;
        //                 indMin   = sol;
        //               }
        //             }
        //             myExtPS.Point(indMin).Parameter(S, T);
        //             // PTV 26.06.2002 WORKAROUND protect OCC486. Remove after fix bug.
        //             // file CEA_cuve-V5.igs Entityes 244, 259, 847, 925
        //             // if project point3D on SurfaceOfRevolution Extreme recompute 2d point, but
        //             // returns an old distance from 3d to solution :-(
        //             gp_Pnt aCheckPnt = SurfAdapt.Value(S, T);
        //             dist2Min         = P3D.SquareDistance(aCheckPnt);
        //             // end of WORKAROUND
        //             double disSurf = sqrt(dist2Min); //, disCurv =1.e10;
        // 
        //             // Test de projection merdeuse sur les bords :
        //             double UU = S, VV = T,
        //                    DistMinOnIso =
        //                      RealLast(); // myGap;
        //                                  //	ForgetNewton(P3D, mySurf, preci, UU, VV, DistMinOnIso);
        // 
        //             // test added by rln on 08/12/97
        //             //	DistMinOnIso = UVFromIso (P3D, preci, UU, VV);
        //             bool possLockal = false; //: study S4030 (optimizing)
        //             if (disSurf > preci)
        //             {
        //               gp_Pnt2d pp(UU, VV);
        //               if (SurfaceNewton(pp, P3D, preci, pp) != 0)
        //               { //: q2 abv 16 Mar 99: PRO7226 #412920
        //                 double dist = P3D.Distance(Value(pp));
        //                 if (dist < disSurf)
        //                 {
        //                   disSurf = dist;
        //                   S = UU = pp.X();
        //                   T = VV = pp.Y();
        //                 }
        //               }
        //               if (disSurf < 10 * preci)
        //               {
        //                 if (mySurf->Continuity() != GeomAbs_C0)
        //                 {
        //                   constexpr double Tol = Precision::Confusion();
        //                   gp_Vec           D1U, D1V;
        //                   gp_Pnt           pnt;
        //                   SurfAdapt.D1(UU, VV, pnt, D1U, D1V);
        //                   gp_Vec b = D1U.Crossed(D1V);
        //                   gp_Vec a(pnt, P3D);
        //                   double ab   = a.Dot(b);
        //                   double nrm2 = b.SquareMagnitude();
        //                   if (nrm2 > 1e-10)
        //                   {
        //                     double dist = a.SquareMagnitude() - (ab * ab) / nrm2;
        //                     possLockal  = (dist < Tol * Tol);
        //                   }
        //                 }
        //               }
        //               if (!possLockal)
        //               {
        //                 DistMinOnIso = UVFromIso(P3D, preci, UU, VV);
        //               }
        //             }
        // 
        //             if (disSurf > DistMinOnIso)
        //             {
        //               // On prend les parametres UU et VV;
        //               S     = UU;
        //               T     = VV;
        //               myGap = DistMinOnIso;
        //             }
        //             else
        //             {
        //               myGap = disSurf;
        //             }
        // 
        //             // On essaie Intersection Droite Passant par P3D / Surface
        //             //	if ((myGap > preci)&&(!possLockal) ) {
        //             //	  double SS, TT;
        //             //	  disCurv = FindUV(P3D, mySurf, S, T, SS, TT);
        //             //	  if (disCurv < preci || disCurv < myGap) {
        //             //	    S = SS;
        //             //	    T = TT;
        //             //	  }
        //             //	}
        //           }
        //           else
        //           {
        // #ifdef OCCT_DEBUG
        //             std::cout << "Warning: ShapeAnalysis_Surface::ValueOfUV(): Extrema failed, doing Newton"
        //                       << std::endl;
        // #endif
        //             // on essai sur les bords
        //             double UU = S,
        //                    VV = T; //, DistMinOnIso;
        //                            //	ForgetNewton(P3D, mySurf, preci, UU, VV, DistMinOnIso);
        //             myGap = UVFromIso(P3D, preci, UU, VV);
        //             //	if (DistMinOnIso > preci) {
        //             //	  double SS, TT;
        //             //	  double disCurv = FindUV(P3D, mySurf, UU, VV, SS, TT);
        //             //	  if (disCurv < preci) {
        //             //	    S = SS;
        //             //	    T = TT;
        //             //	  }
        //             //	}
        //             //	else {
        //             S = UU;
        //             T = VV;
        //             //	}
        //           }
        //         }
        //         break;
        // 
        //         default:
        //           computed = false;
        //           break;
        //       }
        // 
        //     } // end Try ValueOfUV (CKY 30-DEC-1997)
        // 
        //     catch (Standard_Failure const& anException)
        //     {
        // #ifdef OCCT_DEBUG
        //       //   Pas de raison mais qui sait. Mieux vaut retourner un truc faux que stopper
        //       //   L ideal serait d avoir un status ... mais qui va l interroger ?
        //       //   Avec ce status, on saurait que ce point est a sauter et voila tout
        //       //   En attendant, on met une valeur "pas idiote" mais surement fausse ...
        //       // szv#4:S4163:12Mar99 optimized
        //       //: s5
        //       std::cout << "\nWarning: ShapeAnalysis_Surface::ValueOfUV(): Exception: ";
        //       anException.Print(std::cout);
        //       std::cout << std::endl;
        // #endif
        //       (void)anException;
        //       S = (Precision::IsInfinite(uf)) ? 0 : (uf + ul) / 2.;
        //       T = (Precision::IsInfinite(vf)) ? 0 : (vf + vl) / 2.;
        //     }
        //   } //: c9
        //     // szv#4:S4163:12Mar99 waste raise
        //     // if (!computed) throw Standard_NoSuchObject("PCurveLib_ProjectPointOnSurf::ValueOfUV untreated
        //     // surface type");
        //   if (computed)
        //   {
        //     if (myGap <= 0)
        //     {
        //       myGap = P3D.Distance(SurfAdapt.Value(S, T));
        //     }
        //   }
        //   else
        //   {
        //     myGap = -1.;
        //     S     = 0.;
        //     T     = 0.;
        //   }
        //   return gp_Pnt2d(S, T);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::UVFromIso` — cxx control-flow cite block.
    pub fn cxx_uvfrom_iso(&mut self) {
        // 
        // double ShapeAnalysis_Surface::UVFromIso(const gp_Pnt& P3d, const double preci, double& U, double& V)
        // {
        //   //  Projection qui considere les isos ... comme suit :
        //   //  Les 4 bords, plus les isos en U et en V
        //   //  En effet, souvent, un des deux est bon ...
        //   double theMin = RealLast();
        // 
        //   gp_Pnt pntres;
        //   double Cf, Cl, UU, VV;
        // 
        //   //  Initialisation des recherches : point deja trouve (?)
        //   UU            = U;
        //   VV            = V;
        //   gp_Pnt depart = myAdSur->Value(U, V);
        //   theMin        = depart.Distance(P3d);
        // 
        //   if (theMin < preci / 10)
        //   {
        //     return theMin; // c etait deja OK
        //   }
        //   ComputeBoxes();
        //   if (myIsoUF.IsNull() || myIsoUL.IsNull() || myIsoVF.IsNull() || myIsoVL.IsNull())
        //   {
        //     // no isolines
        //     // no more precise computation
        //     return theMin;
        //   }
        //   try
        //   { // RAJOUT
        //     OCC_CATCH_SIGNALS
        //     // pdn Create BndBox containing point;
        //     Bnd_Box aPBox;
        //     aPBox.Set(P3d);
        // 
        //     // std::cout<<"Adaptor3d()->Surface().GetType() =
        //     // "<<Adaptor3d()->Surface().GetType()<<std::endl;
        // 
        //     // modified by rln on 04/12/97 in order to use these variables later
        //     bool                    UV  = true;
        //     double                  par = 0., other = 0., dist = 0.;
        //     occ::handle<Geom_Curve> iso;
        //     Adaptor3d_IsoCurve      anIsoCurve(Adaptor3d());
        //     for (int num = 0; num < 6; num++)
        //     {
        // 
        //       UV = (num < 3); // 0-1-2 : iso-U  3-4-5 : iso-V
        //       if (!(Adaptor3d()->GetType() == GeomAbs_OffsetSurface))
        //       {
        //         const Bnd_Box* anIsoBox = nullptr;
        //         switch (num)
        //         {
        //           case 0:
        //             par      = myUF;
        //             iso      = myIsoUF;
        //             anIsoBox = &myBndUF;
        //             break;
        //           case 1:
        //             par      = myUL;
        //             iso      = myIsoUL;
        //             anIsoBox = &myBndUL;
        //             break;
        //           case 2:
        //             par = U;
        //             iso = UIso(U);
        //             break;
        //           case 3:
        //             par      = myVF;
        //             iso      = myIsoVF;
        //             anIsoBox = &myBndVF;
        //             break;
        //           case 4:
        //             par      = myVL;
        //             iso      = myIsoVL;
        //             anIsoBox = &myBndVL;
        //             break;
        //           case 5:
        //             par = V;
        //             iso = VIso(V);
        //             break;
        //           default:
        //             break;
        //         }
        // 
        //         //    On y va la-dessus
        //         if (!Precision::IsInfinite(par) && !iso.IsNull())
        //         {
        //           if (anIsoBox && anIsoBox->Distance(aPBox) > theMin)
        //           {
        //             continue;
        //           }
        // 
        //           Cf = iso->FirstParameter();
        //           Cl = iso->LastParameter();
        // 
        //           RestrictBounds(Cf, Cl);
        //           dist = ShapeAnalysis_Curve().Project(iso, P3d, preci, pntres, other, Cf, Cl, false);
        //           if (dist < theMin)
        //           {
        //             theMin = dist;
        //             //: q6	if (UV) VV = other;  else UU = other;
        //             //  Selon une isoU, on calcule le meilleur V; et lycee de Versailles
        //             UU = (UV ? par : other);
        //             VV = (UV ? other : par); //: q6: uncommented
        //           }
        //         }
        //       }
        // 
        //       else
        //       {
        //         Adaptor3d_Curve*  anAdaptor = nullptr;
        //         GeomAdaptor_Curve aGeomCurve;
        // 
        //         const Bnd_Box* anIsoBox = nullptr;
        //         switch (num)
        //         {
        //           case 0:
        //             par = myUF;
        //             aGeomCurve.Load(myIsoUF);
        //             anAdaptor = &aGeomCurve;
        //             anIsoBox  = &myBndUF;
        //             break;
        //           case 1:
        //             par = myUL;
        //             aGeomCurve.Load(myIsoUL);
        //             anAdaptor = &aGeomCurve;
        //             anIsoBox  = &myBndUL;
        //             break;
        //           case 2:
        //             par = U;
        //             anIsoCurve.Load(GeomAbs_IsoU, U);
        //             anAdaptor = &anIsoCurve;
        //             break;
        //           case 3:
        //             par = myVF;
        //             aGeomCurve.Load(myIsoVF);
        //             anAdaptor = &aGeomCurve;
        //             anIsoBox  = &myBndVF;
        //             break;
        //           case 4:
        //             par = myVL;
        //             aGeomCurve.Load(myIsoVL);
        //             anAdaptor = &aGeomCurve;
        //             anIsoBox  = &myBndVL;
        //             break;
        //           case 5:
        //             par = V;
        //             anIsoCurve.Load(GeomAbs_IsoV, V);
        //             anAdaptor = &anIsoCurve;
        //             break;
        //           default:
        //             break;
        //         }
        //         if (anIsoBox && anIsoBox->Distance(aPBox) > theMin)
        //         {
        //           continue;
        //         }
        //         dist = ShapeAnalysis_Curve().Project(*anAdaptor, P3d, preci, pntres, other);
        //         if (dist < theMin)
        //         {
        //           theMin = dist;
        //           UU     = (UV ? par : other);
        //           VV     = (UV ? other : par); //: q6: uncommented
        //         }
        //       }
        //     }
        // 
        //     // added by rln on 04/12/97 iterational process
        //     double PrevU = U, PrevV = V;
        //     int    MaxIters = 5, Iters = 0;
        //     if (!(Adaptor3d()->GetType() == GeomAbs_OffsetSurface))
        //     {
        //       while (((PrevU != UU) || (PrevV != VV)) && (Iters < MaxIters) && (theMin > preci))
        //       {
        //         PrevU = UU;
        //         PrevV = VV;
        //         if (UV)
        //         {
        //           par = UU;
        //           iso = UIso(UU);
        //         }
        //         else
        //         {
        //           par = VV;
        //           iso = VIso(VV);
        //         }
        //         if (!iso.IsNull())
        //         {
        //           Cf = iso->FirstParameter();
        //           Cl = iso->LastParameter();
        //           RestrictBounds(Cf, Cl);
        //           dist = ShapeAnalysis_Curve().Project(iso, P3d, preci, pntres, other, Cf, Cl, false);
        //           if (dist < theMin)
        //           {
        //             theMin = dist;
        //             if (UV)
        //             {
        //               VV = other;
        //             }
        //             else
        //             {
        //               UU = other;
        //             }
        //           }
        //         }
        //         UV = !UV;
        //         if (UV)
        //         {
        //           par = UU;
        //           iso = UIso(UU);
        //         }
        //         else
        //         {
        //           par = VV;
        //           iso = VIso(VV);
        //         }
        //         if (!iso.IsNull())
        //         {
        //           Cf = iso->FirstParameter();
        //           Cl = iso->LastParameter();
        //           RestrictBounds(Cf, Cl);
        //           dist = ShapeAnalysis_Curve().Project(iso, P3d, preci, pntres, other, Cf, Cl, false);
        //           if (dist < theMin)
        //           {
        //             theMin = dist;
        //             if (UV)
        //             {
        //               VV = other;
        //             }
        //             else
        //             {
        //               UU = other;
        //             }
        //           }
        //         }
        //         UV = !UV;
        //         Iters++;
        //       }
        //     }
        // 
        //     else
        //     {
        //       while (((PrevU != UU) || (PrevV != VV)) && (Iters < MaxIters) && (theMin > preci))
        //       {
        //         PrevU = UU;
        //         PrevV = VV;
        //         if (UV)
        //         {
        //           par = UU;
        //           anIsoCurve.Load(GeomAbs_IsoU, UU);
        //         }
        //         else
        //         {
        //           par = VV;
        //           anIsoCurve.Load(GeomAbs_IsoV, VV);
        //         }
        //         Cf = anIsoCurve.FirstParameter();
        //         Cl = anIsoCurve.LastParameter();
        //         RestrictBounds(Cf, Cl);
        //         dist = ShapeAnalysis_Curve().Project(anIsoCurve, P3d, preci, pntres, other);
        //         if (dist < theMin)
        //         {
        //           theMin = dist;
        //           if (UV)
        //           {
        //             VV = other;
        //           }
        //           else
        //           {
        //             UU = other;
        //           }
        //         }
        //         UV = !UV;
        //         if (UV)
        //         {
        //           par = UU;
        //           anIsoCurve.Load(GeomAbs_IsoU, UU);
        //         }
        //         else
        //         {
        //           par = VV;
        //           anIsoCurve.Load(GeomAbs_IsoV, VV);
        //         }
        //         Cf = anIsoCurve.FirstParameter();
        //         Cl = anIsoCurve.LastParameter();
        //         RestrictBounds(Cf, Cl);
        //         dist = ShapeAnalysis_Curve().ProjectAct(anIsoCurve, P3d, preci, pntres, other);
        //         if (dist < theMin)
        //         {
        //           theMin = dist;
        //           if (UV)
        //           {
        //             VV = other;
        //           }
        //           else
        //           {
        //             UU = other;
        //           }
        //         }
        //         UV = !UV;
        //         Iters++;
        //       }
        //     }
        // 
        //     U = UU;
        //     V = VV;
        // 
        //   } // fin try RAJOUT
        //   catch (Standard_Failure const& anException)
        //   {
        // #ifdef OCCT_DEBUG
        //     //: s5
        //     std::cout << "\nWarning: ShapeAnalysis_Curve::UVFromIso(): Exception: ";
        //     anException.Print(std::cout);
        //     std::cout << std::endl;
        // #endif
        //     (void)anException;
        //     theMin = RealLast(); // theMin de depart
        //   }
        //   return theMin;
        // }
        let _ = self;
    }
}
