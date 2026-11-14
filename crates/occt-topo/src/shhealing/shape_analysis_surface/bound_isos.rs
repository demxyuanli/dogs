//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use super::ShapeAnalysisSurface;

impl ShapeAnalysisSurface {
    /// `ShapeAnalysis_Surface::ComputeBoundIsos` — cxx control-flow cite block.
    pub fn cxx_compute_bound_isos(&mut self) {
        // 
        // void ShapeAnalysis_Surface::ComputeBoundIsos()
        // {
        //   if (myIsos)
        //   {
        //     return;
        //   }
        //   myIsos  = true;
        //   myIsoUF = ComputeIso(mySurf, true, myUF);
        //   myIsoUL = ComputeIso(mySurf, true, myUL);
        //   myIsoVF = ComputeIso(mySurf, false, myVF);
        //   myIsoVL = ComputeIso(mySurf, false, myVL);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::UIso` — cxx control-flow cite block.
    pub fn cxx_uiso(&mut self) {
        // 
        // occ::handle<Geom_Curve> ShapeAnalysis_Surface::UIso(const double U)
        // {
        //   if (U == myUF)
        //   {
        //     ComputeBoundIsos();
        //     return myIsoUF;
        //   }
        //   if (U == myUL)
        //   {
        //     ComputeBoundIsos();
        //     return myIsoUL;
        //   }
        //   return ComputeIso(mySurf, true, U);
        // }
        let _ = self;
    }

    /// `ShapeAnalysis_Surface::VIso` — cxx control-flow cite block.
    pub fn cxx_viso(&mut self) {
        // 
        // occ::handle<Geom_Curve> ShapeAnalysis_Surface::VIso(const double V)
        // {
        //   if (V == myVF)
        //   {
        //     ComputeBoundIsos();
        //     return myIsoVF;
        //   }
        //   if (V == myVL)
        //   {
        //     ComputeBoundIsos();
        //     return myIsoVL;
        //   }
        //   return ComputeIso(mySurf, false, V);
        // }
        let _ = self;
    }
}
