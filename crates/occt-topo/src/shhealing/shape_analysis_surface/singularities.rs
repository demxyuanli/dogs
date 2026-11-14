//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use super::ShapeAnalysisSurface;

impl ShapeAnalysisSurface {
    /// `ShapeAnalysis_Surface::ComputeSingularities` — cxx control-flow cite block.
    pub fn cxx_compute_singularities(&mut self) {
        // 
        // void ShapeAnalysis_Surface::ComputeSingularities()
        // {
        //   // rln S4135
        //   if (myNbDeg >= 0)
        //   {
        //     return;
        //   }
        //   //: 51 abv 22 Dec 97: allow forcing:  if (myNbDeg >= 0) return;
        //   // CKY 27-FEV-98 : en appel direct on peut forcer. En appel interne on optimise
        //   if (mySurf.IsNull())
        //   {
        //     return;
        //   }
        // 
        //   double su1, sv1, su2, sv2;
        //   //  mySurf->Bounds(su1, su2, sv1, sv2);
        //   Bounds(su1, su2, sv1, sv2); // modified by rln on 12/11/97 mySurf-> is deleted
        // 
        //   myNbDeg = 0; //: r3
        // 
        //   if (mySurf->IsKind(STANDARD_TYPE(Geom_ConicalSurface)))
        //   {
        //     occ::handle<Geom_ConicalSurface> conicS = occ::down_cast<Geom_ConicalSurface>(mySurf);
        //     double                           vApex  = -conicS->RefRadius() / std::sin(conicS->SemiAngle());
        //     myPreci[0]                              = 0;
        //     myP3d[0]                                = conicS->Apex();
        //     myFirstP2d[0].SetCoord(su1, vApex);
        //     myLastP2d[0].SetCoord(su2, vApex);
        //     myFirstPar[0] = su1;
        //     myLastPar[0]  = su2;
        //     myUIsoDeg[0]  = false;
        //     myNbDeg       = 1;
        //   }
        //   else if (mySurf->IsKind(STANDARD_TYPE(Geom_ToroidalSurface)))
        //   {
        //     occ::handle<Geom_ToroidalSurface> toroidS = occ::down_cast<Geom_ToroidalSurface>(mySurf);
        //     double                            minorR  = toroidS->MinorRadius();
        //     double                            majorR  = toroidS->MajorRadius();
        //     // szv#4:S4163:12Mar99 warning - possible div by zero
        //     double Ang = std::acos(std::min(1., majorR / minorR));
        //     myPreci[0] = myPreci[1] = std::max(0., majorR - minorR);
        //     myP3d[0]                = mySurf->Value(0., M_PI - Ang);
        //     myFirstP2d[0].SetCoord(su1, M_PI - Ang);
        //     myLastP2d[0].SetCoord(su2, M_PI - Ang);
        //     myP3d[1] = mySurf->Value(0., M_PI + Ang);
        //     myFirstP2d[1].SetCoord(su2, M_PI + Ang);
        //     myLastP2d[1].SetCoord(su1, M_PI + Ang);
        //     myFirstPar[0] = myFirstPar[1] = su1;
        //     myLastPar[0] = myLastPar[1] = su2;
        //     myUIsoDeg[0] = myUIsoDeg[1] = false;
        //     myNbDeg                     = (majorR > minorR ? 1 : 2);
        //   }
        //   else if (mySurf->IsKind(STANDARD_TYPE(Geom_SphericalSurface)))
        //   {
        //     myPreci[0] = myPreci[1] = 0;
        //     myP3d[0]                = mySurf->Value(su1, sv2); // Northern pole is first
        //     myP3d[1]                = mySurf->Value(su1, sv1);
        //     myFirstP2d[0].SetCoord(su2, sv2);
        //     myLastP2d[0].SetCoord(su1, sv2);
        //     myFirstP2d[1].SetCoord(su1, sv1);
        //     myLastP2d[1].SetCoord(su2, sv1);
        //     myFirstPar[0] = myFirstPar[1] = su1;
        //     myLastPar[0] = myLastPar[1] = su2;
        //     myUIsoDeg[0] = myUIsoDeg[1] = false;
        //     myNbDeg                     = 2;
        //   }
        //   else if ((mySurf->IsKind(STANDARD_TYPE(Geom_BoundedSurface)))
        //            || (mySurf->IsKind(STANDARD_TYPE(Geom_SurfaceOfRevolution))) || //: b2 abv 18 Feb 98
        //            (mySurf->IsKind(STANDARD_TYPE(Geom_OffsetSurface))))
        //   { // rln S4135
        // 
        //     // rln S4135 //:r3
        //     myP3d[0] = myAdSur->Value(su1, 0.5 * (sv1 + sv2));
        //     myFirstP2d[0].SetCoord(su1, sv2);
        //     myLastP2d[0].SetCoord(su1, sv1);
        // 
        //     myP3d[1] = myAdSur->Value(su2, 0.5 * (sv1 + sv2));
        //     myFirstP2d[1].SetCoord(su2, sv1);
        //     myLastP2d[1].SetCoord(su2, sv2);
        // 
        //     myP3d[2] = myAdSur->Value(0.5 * (su1 + su2), sv1);
        //     myFirstP2d[2].SetCoord(su1, sv1);
        //     myLastP2d[2].SetCoord(su2, sv1);
        // 
        //     myP3d[3] = myAdSur->Value(0.5 * (su1 + su2), sv2);
        //     myFirstP2d[3].SetCoord(su2, sv2);
        //     myLastP2d[3].SetCoord(su1, sv2);
        // 
        //     myFirstPar[0] = myFirstPar[1] = sv1;
        //     myLastPar[0] = myLastPar[1] = sv2;
        //     myUIsoDeg[0] = myUIsoDeg[1] = true;
        // 
        //     myFirstPar[2] = myFirstPar[3] = su1;
        //     myLastPar[2] = myLastPar[3] = su2;
        //     myUIsoDeg[2] = myUIsoDeg[3] = false;
        // 
        //     gp_Pnt Corner1 = myAdSur->Value(su1, sv1);
        //     gp_Pnt Corner2 = myAdSur->Value(su1, sv2);
        //     gp_Pnt Corner3 = myAdSur->Value(su2, sv1);
        //     gp_Pnt Corner4 = myAdSur->Value(su2, sv2);
        // 
        //     myPreci[0] = std::max(Corner1.Distance(Corner2),
        //                           std::max(myP3d[0].Distance(Corner1), myP3d[0].Distance(Corner2)));
        //     myPreci[1] = std::max(Corner3.Distance(Corner4),
        //                           std::max(myP3d[1].Distance(Corner3), myP3d[1].Distance(Corner4)));
        //     myPreci[2] = std::max(Corner1.Distance(Corner3),
        //                           std::max(myP3d[2].Distance(Corner1), myP3d[2].Distance(Corner3)));
        //     myPreci[3] = std::max(Corner2.Distance(Corner4),
        //                           std::max(myP3d[3].Distance(Corner2), myP3d[3].Distance(Corner4)));
        // 
        //     myNbDeg = 4;
        //   }
        //   SortSingularities();
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::HasSingularities` — cxx control-flow cite block.
    pub fn cxx_has_singularities(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::HasSingularities(const double preci)
        // {
        //   return NbSingularities(preci) > 0;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::NbSingularities` — cxx control-flow cite block.
    pub fn cxx_nb_singularities(&mut self) {
        // 
        // int ShapeAnalysis_Surface::NbSingularities(const double preci)
        // {
        //   if (myNbDeg < 0)
        //   {
        //     ComputeSingularities();
        //   }
        //   int Nb = 0;
        //   for (int i = 1; i <= myNbDeg; i++)
        //   {
        //     if (myPreci[i - 1] <= preci)
        //     {
        //       Nb++;
        //     }
        //   }
        //   return Nb;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::Singularity` — cxx control-flow cite block.
    pub fn cxx_singularity(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::Singularity(const int num,
        //                                         double&   preci,
        //                                         gp_Pnt&   P3d,
        //                                         gp_Pnt2d& firstP2d,
        //                                         gp_Pnt2d& lastP2d,
        //                                         double&   firstpar,
        //                                         double&   lastpar,
        //                                         bool&     uisodeg)
        // {
        //   //  ATTENTION, les champs sont des tableaux C, n0s partent de 0. num part de 1
        //   if (myNbDeg < 0)
        //   {
        //     ComputeSingularities();
        //   }
        //   if (num < 1 || num > myNbDeg)
        //   {
        //     return false;
        //   }
        //   P3d      = myP3d[num - 1];
        //   preci    = myPreci[num - 1];
        //   firstP2d = myFirstP2d[num - 1];
        //   lastP2d  = myLastP2d[num - 1];
        //   firstpar = myFirstPar[num - 1];
        //   lastpar  = myLastPar[num - 1];
        //   uisodeg  = myUIsoDeg[num - 1];
        //   return true;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::IsDegenerated` — cxx control-flow cite block.
    pub fn cxx_is_degenerated(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::IsDegenerated(const gp_Pnt& P3d, const double preci)
        // {
        //   if (myNbDeg < 0)
        //   {
        //     ComputeSingularities();
        //   }
        //   for (int i = 0; i < myNbDeg && myPreci[i] <= preci; i++)
        //   {
        //     myGap = myP3d[i].Distance(P3d);
        //     // rln S4135
        //     if (myGap <= preci)
        //     {
        //       return true;
        //     }
        //   }
        //   return false;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::DegeneratedValues` — cxx control-flow cite block.
    pub fn cxx_degenerated_values(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::DegeneratedValues(const gp_Pnt& P3d,
        //                                               const double  preci,
        //                                               gp_Pnt2d&     firstP2d,
        //                                               gp_Pnt2d&     lastP2d,
        //                                               double&       firstPar,
        //                                               double&       lastPar,
        //                                               const bool /*forward* /)
        // {
        //   if (myNbDeg < 0)
        //   {
        //     ComputeSingularities();
        //   }
        //   // #77 rln S4135: returning singularity which has minimum gap between singular point and input 3D
        //   // point
        //   int    indMin = -1;
        //   double gapMin = RealLast();
        //   for (int i = 0; i < myNbDeg && myPreci[i] <= preci; i++)
        //   {
        //     myGap = myP3d[i].Distance(P3d);
        //     // rln S4135
        //     if (myGap <= preci)
        //     {
        //       if (gapMin > myGap)
        //       {
        //         gapMin = myGap;
        //         indMin = i;
        //       }
        //     }
        //   }
        //   if (indMin >= 0)
        //   {
        //     myGap    = gapMin;
        //     firstP2d = myFirstP2d[indMin];
        //     lastP2d  = myLastP2d[indMin];
        //     firstPar = myFirstPar[indMin];
        //     lastPar  = myLastPar[indMin];
        //     return true;
        //   }
        //   return false;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::ProjectDegenerated` — cxx control-flow cite block.
    pub fn cxx_project_degenerated(&mut self) {
        // 
        // bool ShapeAnalysis_Surface::ProjectDegenerated(const gp_Pnt&   P3d,
        //                                                const double    preci,
        //                                                const gp_Pnt2d& neighbour,
        //                                                gp_Pnt2d&       result)
        // {
        //   if (myNbDeg < 0)
        //   {
        //     ComputeSingularities();
        //   }
        //   // added by rln on 03/12/97
        //   //: c1 abv 23 Feb 98: preci (3d) -> Resolution (2d)
        //   // #77 rln S4135
        //   int    indMin = -1;
        //   double gapMin = RealLast();
        //   for (int i = 0; i < myNbDeg && myPreci[i] <= preci; i++)
        //   {
        //     double gap2 = myP3d[i].SquareDistance(P3d);
        //     if (gap2 > preci * preci)
        //     {
        //       gap2 = std::min(gap2, myP3d[i].SquareDistance(Value(result)));
        //     }
        //     // rln S4135
        //     if (gap2 <= preci * preci && gapMin > gap2)
        //     {
        //       gapMin = gap2;
        //       indMin = i;
        //     }
        //   }
        //   if (indMin < 0)
        //   {
        //     return false;
        //   }
        //   myGap = std::sqrt(gapMin);
        //   if (!myUIsoDeg[indMin])
        //   {
        //     result.SetX(neighbour.X());
        //   }
        //   else
        //   {
        //     result.SetY(neighbour.Y());
        //   }
        //   return true;
        // }
        // 
        // // pdn %12 11.02.99 PRO9234 entity 15402
        let _ = self;
    }

    pub fn cxx_sort_singularities(&mut self) {
        // 
        // void ShapeAnalysis_Surface::SortSingularities()
        // {
        //   for (int i = 0; i < myNbDeg - 1; i++)
        //   {
        //     double minPreci = myPreci[i];
        //     int    minIndex = i;
        //     for (int j = i + 1; j < myNbDeg; j++)
        //     {
        //       if (minPreci > myPreci[j])
        //       {
        //         minPreci = myPreci[j];
        //         minIndex = j;
        //       }
        //     }
        //     if (minIndex != i)
        //     {
        //       myPreci[minIndex]    = myPreci[i];
        //       myPreci[i]           = minPreci;
        //       gp_Pnt tmpP3d        = myP3d[minIndex];
        //       myP3d[minIndex]      = myP3d[i];
        //       myP3d[i]             = tmpP3d;
        //       gp_Pnt2d tmpP2d      = myFirstP2d[minIndex];
        //       myFirstP2d[minIndex] = myFirstP2d[i];
        //       myFirstP2d[i]        = tmpP2d;
        //       tmpP2d               = myLastP2d[minIndex];
        //       myLastP2d[minIndex]  = myLastP2d[i];
        //       myLastP2d[i]         = tmpP2d;
        //       double tmpPar        = myFirstPar[minIndex];
        //       myFirstPar[minIndex] = myFirstPar[i];
        //       myFirstPar[i]        = tmpPar;
        //       tmpPar               = myLastPar[minIndex];
        //       myLastPar[minIndex]  = myLastPar[i];
        //       myLastPar[i]         = tmpPar;
        //       bool tmpUIsoDeg      = myUIsoDeg[minIndex];
        //       myUIsoDeg[minIndex]  = myUIsoDeg[i];
        //       myUIsoDeg[i]         = tmpUIsoDeg;
        //     }
        //   }
        // }
        let _ = self;
    }
}
