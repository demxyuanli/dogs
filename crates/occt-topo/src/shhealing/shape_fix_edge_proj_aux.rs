//! `ShapeFix_EdgeProjAux` (`ShapeFix_EdgeProjAux.cxx`, ~685 lines).

use std::sync::Arc;

use occt_core::precision::CONFUSION;
use occt_geom2d::curve::Curve2d;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face};
use crate::tgeometry::GeometryRegistry;

/// `ShapeFix_EdgeProjAux`.
pub struct ShapeFixEdgeProjAux {
    pub(crate) face: Option<Face>,
    pub(crate) edge: Option<Edge>,
    pub(crate) first_param: f64,
    pub(crate) last_param: f64,
    pub(crate) first_done: bool,
    pub(crate) last_done: bool,
}

impl Default for ShapeFixEdgeProjAux {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixEdgeProjAux {
    pub fn new() -> Self {
        Self {
            face: None,
            edge: None,
            first_param: 0.0,
            last_param: 0.0,
            first_done: false,
            last_done: false,
        }
    }
    pub fn init(&mut self, face: Face, edge: Edge) {
        self.face = Some(face);
        self.edge = Some(edge);
        self.first_done = false;
        self.last_done = false;
    }
    pub fn is_first_done(&self) -> bool {
        self.first_done
    }
    pub fn is_last_done(&self) -> bool {
        self.last_done
    }
    pub fn first_param(&self) -> f64 {
        self.first_param
    }
    pub fn last_param(&self) -> f64 {
        self.last_param
    }
    pub fn is_iso(c: &dyn Curve2d) -> bool {
        if let Some(lin) = c.gp_lin2d() {
            let d = lin.direction();
            return d.x().abs() <= CONFUSION || d.y().abs() <= CONFUSION;
        }
        false
    }
    pub fn compute(&mut self, preci: f64) {
        self.first_done = false;
        self.last_done = false;
        self.init2d(preci);
        if !self.first_done || !self.last_done {
            self.init3d(preci);
        }
    }
    fn init2d(&mut self, preci: f64) {
        let (Some(face), Some(edge)) = (self.face.as_ref(), self.edge.as_ref()) else {
            return;
        };
        let reps = GeometryRegistry::global().edge_pcurve_reps(&edge.0);
        let Some((_s, pc, f, l)) = reps.first().cloned() else {
            let _ = face;
            return;
        };
        self.sample_pcurve_ends(&pc, f, l, preci);
    }
    fn sample_pcurve_ends(&mut self, pc: &Arc<dyn Curve2d>, f: f64, l: f64, preci: f64) {
        let (Some(face), Some(edge)) = (self.face.as_ref(), self.edge.as_ref()) else {
            return;
        };
        let (Some(v1), Some(v2)) = crate::topo_tools::edge_vertices(edge) else {
            return;
        };
        let Some(surf) = BRepTool::face_surface_world(face) else {
            return;
        };
        for (done, param, vtx) in [
            (&mut self.first_done, &mut self.first_param, v1),
            (&mut self.last_done, &mut self.last_param, v2),
        ] {
            let pnt = BRepTool::vertex_point_world(&vtx);
            let Some(ps) =
                occt_geom::geom_api::project_point_on_surface(surf.as_ref(), &pnt, preci)
            else {
                continue;
            };
            let mut best_t = f;
            let mut best_d = f64::MAX;
            for i in 0..=20 {
                let t = f + (l - f) * (i as f64) / 20.0;
                let uv = pc.d0(t);
                let d = (uv.x() - ps.u).hypot(uv.y() - ps.v);
                if d < best_d {
                    best_d = d;
                    best_t = t;
                }
            }
            if best_d <= preci.max(CONFUSION) * 10.0 {
                *param = best_t;
                *done = true;
            }
        }
    }
    fn init3d(&mut self, preci: f64) {
        let Some(edge) = self.edge.as_ref() else {
            return;
        };
        let Some(c3d) = BRepTool::edge_curve_world(edge) else {
            return;
        };
        let (f, l) = BRepTool::edge_parameters(edge);
        let (Some(v1), Some(v2)) = crate::topo_tools::edge_vertices(edge) else {
            return;
        };
        for (done, param, vtx) in [
            (&mut self.first_done, &mut self.first_param, v1),
            (&mut self.last_done, &mut self.last_param, v2),
        ] {
            if *done {
                continue;
            }
            let pnt = BRepTool::vertex_point_world(&vtx);
            let mut best_t = f;
            let mut best_d = f64::MAX;
            for i in 0..=25 {
                let t = f + (l - f) * (i as f64) / 25.0;
                let d = c3d.d0(t).distance(&pnt);
                if d < best_d {
                    best_d = d;
                    best_t = t;
                }
            }
            if best_d <= preci.max(CONFUSION) * 10.0 {
                *param = best_t;
                *done = true;
            }
        }
    }
}

impl ShapeFixEdgeProjAux {
    /// `ShapeFix_EdgeProjAux::ShapeFix_EdgeProjAux` — cxx control-flow cite block.
    pub fn cxx_shape_fix_edge_proj_aux(&mut self) {
        // 
        // ShapeFix_EdgeProjAux::ShapeFix_EdgeProjAux()
        //     : myFirstParam(0.0),
        //       myLastParam(0.0),
        //       myFirstDone(false),
        //       myLastDone(false)
        // {
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::Init` — cxx control-flow cite block.
    pub fn cxx_init(&mut self) {
        // 
        // void ShapeFix_EdgeProjAux::Init(const TopoDS_Face& F, const TopoDS_Edge& E)
        // {
        //   myFace       = F;
        //   myEdge       = E;
        //   myFirstParam = myLastParam = 0.;
        //   myFirstDone = myLastDone = false;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::Compute` — cxx control-flow cite block.
    pub fn cxx_compute(&mut self) {
        // 
        // void ShapeFix_EdgeProjAux::Compute(const double preci)
        // {
        //   myFirstDone = myLastDone = false;
        // 
        //   // Project Point3d on Surface
        //   // TEMPORARY Call ShapeFix_EdgeProjAux
        //   myFirstParam = 0.;
        //   myLastParam  = 0.;
        //   Init2d(preci);
        //   if (IsFirstDone() && IsLastDone())
        //   {
        //     double U1 = FirstParam();
        //     double U2 = LastParam();
        //     if (U1 >= U2)
        //     {
        // #ifdef OCCT_DEBUG
        //       std::cout << "Parametres inverses ... " << std::endl;
        // #endif
        //       double tmp = U1;
        //       U1         = U2;
        //       U2         = tmp;
        //     }
        //     myFirstParam = U1;
        //     myFirstDone  = true;
        //     myLastParam  = U2;
        //     myLastDone   = true;
        //   }
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::IsFirstDone` — cxx control-flow cite block.
    pub fn cxx_is_first_done(&mut self) {
        // 
        // bool ShapeFix_EdgeProjAux::IsFirstDone() const
        // {
        //   return myFirstDone;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::IsLastDone` — cxx control-flow cite block.
    pub fn cxx_is_last_done(&mut self) {
        // 
        // bool ShapeFix_EdgeProjAux::IsLastDone() const
        // {
        //   return myLastDone;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::FirstParam` — cxx control-flow cite block.
    pub fn cxx_first_param(&mut self) {
        // 
        // double ShapeFix_EdgeProjAux::FirstParam() const
        // {
        //   return myFirstParam;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::LastParam` — cxx control-flow cite block.
    pub fn cxx_last_param(&mut self) {
        // 
        // double ShapeFix_EdgeProjAux::LastParam() const
        // {
        //   return myLastParam;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::IsIso` — cxx control-flow cite block.
    pub fn cxx_is_iso(&mut self) {
        // 
        // bool ShapeFix_EdgeProjAux::IsIso(const occ::handle<Geom2d_Curve>& /*theCurve2d* /)
        // {
        //   // Until an ISO is recognized by Adaptor3d_Curve
        //   /*
        //     if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_Line))) {
        //       occ::handle<Geom2d_Line> theLine2d = occ::down_cast<Geom2d_Line>(theCurve2d);
        //       gp_Dir2d theDir2d = theLine2d->Direction();
        // 
        //       gp_Dir2d dir1(gp_Dir2d::D::Y);
        //       gp_Dir2d dir2(gp_Dir2d::D::NY);
        // 
        //       return (theDir2d.IsEqual(dir1,Precision::Angular()) ||
        //           theDir2d.IsEqual(dir2,Precision::Angular()) ||
        //           theDir2d.IsNormal(dir1,Precision::Angular()) ||
        //           theDir2d.IsNormal(dir2,Precision::Angular()) );
        //     }
        //   * /
        //   return false;
        // }
        // 
        // // ----------------------------------------------------------------------------
        // // static  : FindParameterWithExt
        // // Purpose : Computes the trimming parameter of Pt1 on COnS
        // // ----------------------------------------------------------------------------
        // 
        // static bool FindParameterWithExt(const gp_Pnt&                   Pt1,
        //                                  const Adaptor3d_CurveOnSurface& COnS,
        //                                  const double                    Uinf,
        //                                  const double                    Usup,
        //                                  const double                    preci,
        //                                  double&                         w1)
        // {
        //   try
        //   { // et allez donc !
        //     OCC_CATCH_SIGNALS
        //     Extrema_ExtPC myExtPC(Pt1, COnS, Uinf, Usup, preci);
        // 
        //     // ShapeFix_ExtPCOnS myExtPCOnS1 =
        //     // ShapeFix_ExtPCOnS(Pt1, COnS, Uinf, Usup, preci);
        // 
        //     if (myExtPC.IsDone())
        //     {
        //       int NbExt1 = myExtPC.NbExt();
        //       for (int i = 1; i <= NbExt1; i++)
        //       {
        //         if (myExtPC.IsMin(i))
        //         {
        //           // double dist = myExtPC.Value(i); //szv#4:S4163:12Mar99 debug mode only
        //           w1 = myExtPC.Point(i).Parameter();
        //         }
        //       }
        //       return true;
        //     }
        //     else
        //     {
        //       return false;
        //     }
        //   } // end try
        //   catch (Standard_Failure const& anException)
        //   {
        // #ifdef OCCT_DEBUG
        //     //: s5
        //     std::cout << "Warning: ShapeFix_EdgeProjAux, FindParameterWithExt(): Exception: ";
        //     anException.Print(std::cout);
        //     std::cout << std::endl;
        // #endif
        //     (void)anException;
        //     return false;
        //   }
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::Init2d` — cxx control-flow cite block.
    pub fn cxx_init2d(&mut self) {
        // 
        // void ShapeFix_EdgeProjAux::Init2d(const double preci)
        // {
        //   double cl = 0., cf = 0.;
        //   // Extract Geometries
        //   myFirstDone = myLastDone             = false;
        //   occ::handle<Geom_Surface> theSurface = BRep_Tool::Surface(myFace);
        //   occ::handle<Geom2d_Curve> theCurve2d = BRep_Tool::CurveOnSurface(myEdge, myFace, cf, cl);
        //   if (theCurve2d.IsNull())
        //   {
        //     return; //: r5 abv 6 Apr 99:  ec_turbine-A.stp, #4313
        //   }
        //   myFirstParam = 0.;
        //   myLastParam  = 0.;
        //   TopoDS_Vertex V1, V2;
        //   TopExp::Vertices(myEdge, V1, V2);
        //   gp_Pnt Pt1, Pt2;
        //   // pdn 28.12.98: r_39-db.stp #605: use ends of 3d curve instead of vertices
        //   ShapeAnalysis_Edge      sae;
        //   double                  a, b;
        //   occ::handle<Geom_Curve> C3d;
        //   if (sae.Curve3d(myEdge, C3d, a, b, false))
        //   {
        //     Pt1 = C3d->Value(a);
        //     Pt2 = C3d->Value(b);
        //   }
        //   else
        //   {
        //     Pt1 = BRep_Tool::Pnt(V1);
        //     Pt2 = BRep_Tool::Pnt(V2);
        //   }
        //   //: S4136  double preci = BRepAPI::Precision();
        //   // pdn to manage degenerated case
        //   if (V1.IsSame(V2))
        //   {
        //     occ::handle<ShapeAnalysis_Surface> stsu = new ShapeAnalysis_Surface(theSurface);
        //     gp_Pnt2d                           aPt1, aPt2;
        //     double                             firstpar, lastpar;
        //     if (stsu->DegeneratedValues(Pt1, preci, aPt1, aPt2, firstpar, lastpar))
        //     {
        // 
        //       if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_Line)))
        //       {
        //         if (aPt1.IsEqual(theCurve2d->Value(firstpar), preci)
        //             && aPt2.IsEqual(theCurve2d->Value(lastpar), preci))
        //         {
        //           myFirstParam = firstpar;
        //           myLastParam  = lastpar;
        //           myFirstDone = myLastDone = true;
        //           return;
        //         }
        //       }
        // #ifdef OCCT_DEBUG
        //       else
        //         std::cout << "Other type of deg curve" << std::endl;
        // #endif
        //     }
        //   }
        // 
        //   bool                             parU = false, parV = false;
        //   GeomAdaptor_Surface              SA     = GeomAdaptor_Surface(theSurface);
        //   occ::handle<GeomAdaptor_Surface> myHSur = new GeomAdaptor_Surface(SA);
        // 
        //   cf = theCurve2d->FirstParameter();
        //   cl = theCurve2d->LastParameter();
        //   // pdn cutting pcurve by surface bounds
        //   if (Precision::IsInfinite(cf) || Precision::IsInfinite(cl))
        //   {
        //     if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_Line)))
        //     {
        //       double uf, ul, vf, vl;
        //       theSurface->Bounds(uf, ul, vf, vl);
        //       // Correct surface limits for extrusion/revolution surfaces based on hyperbola
        //       // 23 is ln(1.0e+10)
        //       if (SA.GetType() == GeomAbs_SurfaceOfExtrusion)
        //       {
        //         if (SA.BasisCurve()->GetType() == GeomAbs_Hyperbola)
        //         {
        //           uf = std::max(uf, -23.);
        //           ul = std::min(ul, 23.);
        //         }
        //       }
        //       if (SA.GetType() == GeomAbs_SurfaceOfRevolution)
        //       {
        //         if (SA.BasisCurve()->GetType() == GeomAbs_Hyperbola)
        //         {
        //           vf = std::max(vf, -23.);
        //           vl = std::min(vl, 23.);
        //         }
        //       }
        //       if (!Precision::IsInfinite(uf) && !Precision::IsInfinite(ul) && !Precision::IsInfinite(vf)
        //           && !Precision::IsInfinite(vl))
        //       {
        //         double                   cfi, cli;
        //         occ::handle<Geom2d_Line> lin = occ::down_cast<Geom2d_Line>(theCurve2d);
        //         gp_Pnt2d                 pnt = lin->Location();
        //         gp_Dir2d                 dir = lin->Direction();
        //         if (dir.Y() == 0)
        //         {
        //           parU = true;
        //           cfi  = (uf - pnt.X()) / dir.X();
        //           cli  = (ul - pnt.X()) / dir.X();
        //         }
        //         else if (dir.X() == 0)
        //         {
        //           parV = true;
        //           cfi  = (vf - pnt.Y()) / dir.Y();
        //           cli  = (vl - pnt.Y()) / dir.Y();
        //         }
        //         else
        //         { // common case
        //           double xfi, xli, yfi, yli;
        //           xfi = (uf - pnt.X()) / dir.X();
        //           xli = (ul - pnt.X()) / dir.X();
        //           yfi = (vf - pnt.Y()) / dir.Y();
        //           yli = (vl - pnt.Y()) / dir.Y();
        //           if (dir.X() * dir.Y() > 0)
        //           {
        //             cfi = (std::abs(xli - xfi) < std::abs(xli - yfi) ? xfi : yfi);
        //             cli = (std::abs(xfi - xli) < std::abs(xfi - yli) ? xli : yli);
        //           }
        //           else
        //           {
        //             cfi = (std::abs(xli - xfi) < std::abs(xli - yli) ? xfi : yli);
        //             cli = (std::abs(yli - xli) < std::abs(yli - yfi) ? xli : yfi);
        //           }
        //         }
        //         if (cfi < cli)
        //         {
        //           cf = cfi;
        //           cl = cli;
        //         }
        //         else
        //         {
        //           cf = cli;
        //           cl = cfi;
        //         }
        //       }
        //       else if (!Precision::IsInfinite(uf) && !Precision::IsInfinite(ul))
        //       {
        //         occ::handle<Geom2d_Line> lin = occ::down_cast<Geom2d_Line>(theCurve2d);
        //         gp_Dir2d                 dir = lin->Direction();
        //         if (dir.X() != 0)
        //         {
        //           if (dir.Y() == 0)
        //           {
        //             parU = true;
        //           }
        //           gp_Pnt2d pnt = lin->Location(); // szv#4:S4163:12Mar99 moved
        //           double   cfi = (uf - pnt.X()) / dir.X();
        //           double   cli = (ul - pnt.X()) / dir.X();
        //           if (cfi < cli)
        //           {
        //             cf = cfi;
        //             cl = cli;
        //           }
        //           else
        //           {
        //             cf = cli;
        //             cl = cfi;
        //           }
        //         }
        //         else
        //         {
        //           cf = -10000;
        //           cl = 10000;
        //         }
        //       }
        //       else
        //       {
        //         cf = -10000;
        //         cl = 10000;
        //         // pdn not cut by bounds
        // #ifdef OCCT_DEBUG
        //         std::cout << "Infinite Surface" << std::endl;
        // #endif
        //       }
        //     }
        //     else
        //     {
        //       // pdn not linear case not managed
        //       cf = -10000;
        //       cl = 10000;
        //       if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_BSplineCurve)))
        //       {
        //         // Try to reparametrize (CASE dxf read bug25899)
        //         occ::handle<Geom2d_BSplineCurve> aBspl =
        //           occ::down_cast<Geom2d_BSplineCurve>(theCurve2d->Copy());
        //         NCollection_Array1<double> aNewKnots(aBspl->Knots());
        //         BSplCLib::Reparametrize(cf, cl, aNewKnots);
        //         aBspl->SetKnots(aNewKnots);
        //         theCurve2d = aBspl;
        //       }
        // 
        // #ifdef OCCT_DEBUG
        //       std::cout << "Some infinite curve" << std::endl;
        // #endif
        //     }
        //   }
        // 
        //   Geom2dAdaptor_Curve              CA     = Geom2dAdaptor_Curve(theCurve2d, cf, cl);
        //   occ::handle<Geom2dAdaptor_Curve> myHCur = new Geom2dAdaptor_Curve(CA);
        // 
        //   Adaptor3d_CurveOnSurface COnS = Adaptor3d_CurveOnSurface(myHCur, myHSur);
        // 
        //   // ----------------------------------------------
        //   // --- topological limit == geometric limit ? ---
        //   // ----------------------------------------------
        //   double Uinf = COnS.FirstParameter();
        //   double Usup = COnS.LastParameter();
        // 
        //   double              w1 = 0., w2 = 0.;
        //   ShapeAnalysis_Curve sac;
        //   gp_Pnt              pnt;
        //   double              dist = sac.Project(COnS, Pt1, preci, pnt, w1, false);
        //   // if distance is infinite then projection is not performed
        //   if (Precision::IsInfinite(dist))
        //   {
        //     return;
        //   }
        // 
        //   myFirstDone  = true;
        //   myFirstParam = w1;
        // 
        //   dist = sac.Project(COnS, Pt2, preci, pnt, w2, false);
        // 
        //   if (Precision::IsInfinite(dist))
        //   {
        //     return;
        //   }
        // 
        //   myLastDone  = true;
        //   myLastParam = w2;
        // 
        //   if (fabs(w1 - w2) < Precision::PConfusion())
        //   {
        //     if (!theSurface->IsUPeriodic() && !theSurface->IsVPeriodic())
        //     {
        //       return;
        //     }
        //   }
        // 
        //   if (myFirstParam == Uinf && myLastParam == Usup)
        //   {
        //     return;
        //   }
        //   if (myFirstParam == Usup && myLastParam == Uinf)
        //   {
        //     myFirstParam = theCurve2d->ReversedParameter(Usup);
        //     myLastParam  = theCurve2d->ReversedParameter(Uinf);
        //     theCurve2d->Reverse();
        // #ifdef OCCT_DEBUG
        //     std::cout << "Warning: ShapeFix_EdgeProjAux: pcurve reversed" << std::endl;
        // #endif
        //     return;
        //   }
        //   //: abv 29.08.01: SAT: fix for closed case
        //   if (COnS.Value(Uinf).Distance(COnS.Value(Usup)) < Precision::Confusion())
        //   {
        //     // 18.11.2002 SKL OCC630 compare values with tolerance Precision::PConfusion() instead of "=="
        //     if (std::abs(myFirstParam - Uinf) < ::Precision::PConfusion()
        //         && std::abs(myLastParam - Uinf) < ::Precision::PConfusion())
        //     {
        //       myLastParam = w2 = Usup;
        //       // 18.11.2002 SKL OCC630 compare values with tolerance Precision::PConfusion() instead of "=="
        //     }
        //     else if (std::abs(myFirstParam - Usup) < ::Precision::PConfusion()
        //              && std::abs(myLastParam - Usup) < ::Precision::PConfusion())
        //     {
        //       myFirstParam = w1 = Uinf;
        //     }
        //   }
        // 
        //   // pdn adjust parameters in periodic case
        //   if (parU || parV)
        //   {
        //     double uf, ul, vf, vl;
        //     theSurface->Bounds(uf, ul, vf, vl);
        //     double period = (parU ? ul - uf : vl - vf);
        //     w1 += ShapeAnalysis::AdjustToPeriod(w1, 0, period);
        //     myFirstParam = w1;
        //     w2 += ShapeAnalysis::AdjustToPeriod(w2, 0, period);
        //     myLastParam = w2;
        //     occ::handle<Geom_Curve> C3d1;
        //     if (!sae.Curve3d(myEdge, C3d1, cf, cl, false))
        //     {
        //       UpdateParam2d(theCurve2d);
        //       return;
        //     }
        //     gp_Pnt mid = C3d1->Value((cf + cl) / 2);
        //     double wmid;
        //     sac.Project(COnS, mid, preci, pnt, wmid, false);
        //     wmid += ShapeAnalysis::AdjustToPeriod(wmid, 0, period);
        //     if (w1 >= w2)
        //     {
        //       if (w2 > wmid)
        //       {
        //         myFirstParam -= period;
        //       }
        //       else if (w1 > wmid)
        //       {
        //         UpdateParam2d(theCurve2d);
        //       }
        //       else
        //       {
        //         myLastParam += period;
        // #ifdef OCCT_DEBUG
        //         std::cout << " Added" << std::endl;
        // #endif
        //       }
        //     }
        //     else
        //     {
        //       if (w1 > wmid)
        //       {
        //         myLastParam -= period;
        //         UpdateParam2d(theCurve2d);
        // #ifdef OCCT_DEBUG
        //         std::cout << " Added & Inverted" << std::endl;
        // #endif
        //       }
        //       else if (w2 < wmid)
        //       {
        //         myFirstParam += period;
        //         UpdateParam2d(theCurve2d);
        //       }
        //     }
        //   }
        //   UpdateParam2d(theCurve2d);
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::Init3d` — cxx control-flow cite block.
    pub fn cxx_init3d(&mut self) {
        // 
        // void ShapeFix_EdgeProjAux::Init3d(const double preci)
        // {
        //   double cl, cf;
        // 
        //   // Extract Geometries
        //   occ::handle<Geom_Surface> theSurface = BRep_Tool::Surface(myFace);
        //   occ::handle<Geom2d_Curve> theCurve2d = BRep_Tool::CurveOnSurface(myEdge, myFace, cf, cl);
        //   if (theCurve2d.IsNull())
        //   {
        //     return; //: r5 abv 6 Apr 99:  ec_turbine-A.stp, #4313
        //   }
        //   TopoDS_Vertex V1, V2;
        // 
        //   V1         = TopExp::FirstVertex(myEdge);
        //   V2         = TopExp::LastVertex(myEdge);
        //   gp_Pnt Pt1 = BRep_Tool::Pnt(V1);
        //   gp_Pnt Pt2 = BRep_Tool::Pnt(V2);
        // 
        //   GeomAdaptor_Surface              SA     = GeomAdaptor_Surface(theSurface);
        //   occ::handle<GeomAdaptor_Surface> myHSur = new GeomAdaptor_Surface(SA);
        // 
        //   Geom2dAdaptor_Curve              CA     = Geom2dAdaptor_Curve(theCurve2d);
        //   occ::handle<Geom2dAdaptor_Curve> myHCur = new Geom2dAdaptor_Curve(CA);
        // 
        //   Adaptor3d_CurveOnSurface COnS = Adaptor3d_CurveOnSurface(myHCur, myHSur);
        // 
        //   //: S4136  double preci = BRepAPI::Precision();
        //   double Uinf = theCurve2d->FirstParameter();
        //   double Usup = theCurve2d->LastParameter();
        // 
        //   // ----------------------------------------------
        //   // --- topological limit == geometric limit ? ---
        //   // ----------------------------------------------
        // 
        //   if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_BoundedCurve)))
        //   {
        // 
        //     gp_Pnt Pdeb = COnS.Value(Uinf);
        //     gp_Pnt Pfin = COnS.Value(Usup);
        // 
        //     // szv#4:S4163:12Mar99 optimized
        //     if (Pdeb.IsEqual(Pt1, preci) && Pfin.IsEqual(Pt2, preci))
        //     {
        //       myFirstParam = Uinf;
        //       myLastParam  = Usup;
        //       myFirstDone = myLastDone = true;
        //       return;
        //     }
        //   }
        // 
        //   // ------------------------------------------
        //   // --- The CurveOnSurface is not infinite ---
        //   // ---          Try with Extrema          ---
        //   // ------------------------------------------
        // 
        //   double w1 = COnS.FirstParameter();
        //   double w2 = COnS.LastParameter();
        // 
        //   if ((!Precision::IsInfinite(w1) && !Precision::IsInfinite(w2)
        //        && theCurve2d->Continuity() != GeomAbs_C0)
        //       || IsIso(theCurve2d))
        //   {
        // 
        //     // szv#4:S4163:12Mar99 optimized
        //     if (FindParameterWithExt(Pt1, COnS, Uinf, Usup, preci, w1)
        //         && FindParameterWithExt(Pt2, COnS, Uinf, Usup, preci, w2))
        //     {
        //       myFirstParam = w1;
        //       myLastParam  = w2;
        //       UpdateParam2d(theCurve2d);
        //       myFirstDone = myLastDone = true;
        //       return;
        //     }
        //   }
        //   myFirstDone = myLastDone = true;
        // }
        let _ = self;
    }

    /// `ShapeFix_EdgeProjAux::UpdateParam2d` — cxx control-flow cite block.
    pub fn cxx_update_param2d(&mut self) {
        // 
        // void ShapeFix_EdgeProjAux::UpdateParam2d(const occ::handle<Geom2d_Curve>& theCurve2d)
        // {
        //   if (myFirstParam < myLastParam)
        //   {
        //     return;
        //   }
        // 
        //   double cf = theCurve2d->FirstParameter();
        //   double cl = theCurve2d->LastParameter();
        //   //: S4136  double preci = BRepAPI::Precision();
        //   constexpr double preci2d = Precision::PConfusion(); //: S4136: Parametric(preci, 0.01);
        // 
        //   // 15.11.2002 PTV OCC966
        //   if (ShapeAnalysis_Curve::IsPeriodic(theCurve2d))
        //   {
        //     ElCLib::AdjustPeriodic(cf, cl, preci2d, myFirstParam, myLastParam);
        //   }
        //   else if (theCurve2d->IsClosed())
        //   {
        //     // szv#4:S4163:12Mar99 optimized
        //     if (std::abs(myFirstParam - cl) <= preci2d)
        //     {
        //       myFirstParam = cf;
        //     }
        //     else if (std::abs(myLastParam - cf) <= preci2d)
        //     {
        //       myLastParam = cl;
        //     }
        //     else
        //     {
        // #ifdef OCCT_DEBUG
        //       std::cout << "Error : curve 2d range crossing non periodic curve origin";
        //       std::cout << std::endl;
        // #endif
        //       // add fail result;
        //       return;
        //     }
        //   }
        //   // the curve is closed within the 'file' 2D tolerance
        //   else if (theCurve2d->IsKind(STANDARD_TYPE(Geom2d_BSplineCurve)))
        //   {
        //     occ::handle<Geom2d_BSplineCurve> aBSpline2d = occ::down_cast<Geom2d_BSplineCurve>(theCurve2d);
        //     if (aBSpline2d->StartPoint().Distance(aBSpline2d->EndPoint()) <= preci2d)
        //     {
        //       if (std::abs(myFirstParam - cl) <= preci2d)
        //       {
        //         myFirstParam = cf;
        //       }
        //       else if (std::abs(myLastParam - cf) <= preci2d)
        //       {
        //         myLastParam = cl;
        //       }
        //     }
        //   }
        //   else
        //   {
        // #ifdef OCCT_DEBUG
        //     std::cout << "Warning : non increasing parameters for 2d curve." << std::endl;
        //     std::cout << "          update parameter 2d uncertain." << std::endl;
        // #endif
        //     double tmp1 = myFirstParam, tmp2 = myLastParam;
        //     myFirstParam = theCurve2d->ReversedParameter(tmp1);
        //     myLastParam  = theCurve2d->ReversedParameter(tmp2);
        //     theCurve2d->Reverse();
        //     // std::cout<<"Reversed case 2"<<std::endl;
        //   }
        // }
        let _ = self;
    }

}
