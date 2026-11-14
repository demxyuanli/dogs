//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use super::ShapeAnalysisSurface;

impl ShapeAnalysisSurface {
    /// `ShapeAnalysis_Surface::ShapeAnalysis_Surface` — cxx control-flow cite block.
    pub fn cxx_shape_analysis_surface(&mut self) {
        // 
        // ShapeAnalysis_Surface::ShapeAnalysis_Surface(const occ::handle<Geom_Surface>& S)
        //     : mySurf(S),
        //       myExtOK(false), //: 30
        //       myNbDeg(-1),
        //       myIsos(false),
        //       myIsoBoxes(false),
        //       myGap(0.),
        //       myUDelt(0.01),
        //       myVDelt(0.01),
        //       myUCloseVal(-1),
        //       myVCloseVal(-1)
        // {
        //   // Bug 33895: Prevent crash when surface is null
        //   if (mySurf.IsNull())
        //   {
        //     Message::SendWarning("ShapeAnalysis_Surface: Cannot create with null surface");
        //     assert(!mySurf.IsNull());
        //     return;
        //   }
        //   mySurf->Bounds(myUF, myUL, myVF, myVL);
        //   myAdSur = new GeomAdaptor_Surface(mySurf);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::Init` — cxx control-flow cite block.
    pub fn cxx_init(&mut self) {
        // 
        // void ShapeAnalysis_Surface::Init(const occ::handle<Geom_Surface>& theSurface)
        // {
        //   if (mySurf == theSurface)
        //   {
        //     return;
        //   }
        //   // Bug 33895: Prevent crash when surface is null
        //   if (theSurface.IsNull())
        //   {
        //     Message::SendWarning("ShapeAnalysis_Surface: Cannot initialize with null surface");
        //     assert(!theSurface.IsNull());
        //     return;
        //   }
        //   myExtOK     = false; //: 30
        //   mySurf      = theSurface;
        //   myNbDeg     = -1;
        //   myUCloseVal = myVCloseVal = -1;
        //   myGap                     = 0.;
        //   mySurf->Bounds(myUF, myUL, myVF, myVL);
        //   myAdSur    = new GeomAdaptor_Surface(mySurf);
        //   myIsos     = false;
        //   myIsoBoxes = false;
        //   myIsoUF.Nullify();
        //   myIsoUL.Nullify();
        //   myIsoVF.Nullify();
        //   myIsoVL.Nullify();
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::Adaptor3d` — cxx control-flow cite block.
    pub fn cxx_adaptor3d(&mut self) {
        // 
        // const occ::handle<GeomAdaptor_Surface>& ShapeAnalysis_Surface::Adaptor3d()
        // {
        //   return myAdSur;
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::SetDomain` — cxx control-flow cite block.
    pub fn cxx_set_domain(&mut self) {
        // 
        // void ShapeAnalysis_Surface::SetDomain(const double U1,
        //                                       const double U2,
        //                                       const double V1,
        //                                       const double V2)
        // {
        //   myUF = U1;
        //   myUL = U2;
        //   myVF = V1;
        //   myVL = V2;
        // }
        // 
        // void ShapeAnalysis_Surface::ComputeBoxes()
        // {
        //   if (myIsoBoxes)
        //   {
        //     return;
        //   }
        //   myIsoBoxes = true;
        //   ComputeBoundIsos();
        //   if (!myIsoUF.IsNull())
        //   {
        //     BndLib_Add3dCurve::Add(GeomAdaptor_Curve(myIsoUF), Precision::Confusion(), myBndUF);
        //   }
        //   if (!myIsoUL.IsNull())
        //   {
        //     BndLib_Add3dCurve::Add(GeomAdaptor_Curve(myIsoUL), Precision::Confusion(), myBndUL);
        //   }
        //   if (!myIsoVF.IsNull())
        //   {
        //     BndLib_Add3dCurve::Add(GeomAdaptor_Curve(myIsoVF), Precision::Confusion(), myBndVF);
        //   }
        //   if (!myIsoVL.IsNull())
        //   {
        //     BndLib_Add3dCurve::Add(GeomAdaptor_Curve(myIsoVL), Precision::Confusion(), myBndVL);
        //   }
        // }
        // 
        // const Bnd_Box& ShapeAnalysis_Surface::GetBoxUF()
        // {
        //   ComputeBoxes();
        //   return myBndUF;
        // }
        // 
        // const Bnd_Box& ShapeAnalysis_Surface::GetBoxUL()
        // {
        //   ComputeBoxes();
        //   return myBndUL;
        // }
        // 
        // const Bnd_Box& ShapeAnalysis_Surface::GetBoxVF()
        // {
        //   ComputeBoxes();
        //   return myBndVF;
        // }
        // 
        // const Bnd_Box& ShapeAnalysis_Surface::GetBoxVL()
        // {
        //   ComputeBoxes();
        //   return myBndVL;
        // }
        let _ = self;
    }
}
