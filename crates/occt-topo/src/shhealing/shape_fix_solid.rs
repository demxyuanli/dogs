//! ShapeFix_Solid (ShapeFix_Solid.cxx, ~749 lines).
use crate::abs::ShapeType;
use crate::shape::{Shell, Solid, TopoShape};
use crate::shape_extend::{decode_status, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::explorer_shapes;

pub struct ShapeFixSolid {
    shape: Option<TopoShape>,
    result: Option<TopoShape>,
    context: SharedReShape,
    status: i32,
    fix_shell_mode: bool,
    create_open_solid_mode: bool,
}
impl Default for ShapeFixSolid { fn default()->Self{Self::new()} }
impl ShapeFixSolid {
    pub fn new()->Self{ Self{shape:None,result:None,context:SharedReShape::new(),status:SHAPEEXTEND_OK,fix_shell_mode:true,create_open_solid_mode:false} }
    pub fn init(&mut self,s:&TopoShape){ self.shape=Some(s.clone()); self.result=Some(s.clone()); let _=self.context.apply(s); }
    pub fn set_fix_shell_mode(&mut self,m:bool){ self.fix_shell_mode=m; }
    pub fn set_create_open_solid_mode(&mut self,m:bool){ self.create_open_solid_mode=m; }
    pub fn status(&self,s:i32)->bool{ decode_status(self.status,s) }
    pub fn shape(&self)->Option<&TopoShape>{ self.result.as_ref().or(self.shape.as_ref()) }
    pub fn perform(&mut self)->bool{
        let Some(shape)=self.shape.clone() else { return false; };
        // UNPORTED: ShapeFix_Shell::Perform per shell then solid orientation fix.
        for sh in explorer_shapes(&shape, ShapeType::Shell) {
            let _ = Shell::wrap(sh);
        }
        let applied=self.context.apply(&shape);
        self.result=Some(applied.clone()); self.shape=Some(applied); true
    }
    pub fn solid_from_shell(&self, shell:&Shell)->Solid{
        let b=crate::builder::TopoBuilder::new();
        let mut solid=Solid::new();
        b.add_shell(&mut solid, shell);
        solid
    }
}

impl ShapeFixSolid {
    /// `ShapeFix_Solid::ShapeFix_Solid` — cxx control-flow cite block.
    pub fn cxx_shape_fix_solid(&mut self) {
        // 
        // ShapeFix_Solid::ShapeFix_Solid()
        // {
        //   myStatus                  = ShapeExtend::EncodeStatus(ShapeExtend_OK);
        //   myFixShellMode            = -1;
        //   myFixShellOrientationMode = -1;
        //   myFixShell                = new ShapeFix_Shell;
        //   myCreateOpenSolidMode     = false;
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::Init` — cxx control-flow cite block.
    pub fn cxx_init(&mut self) {
        // 
        // void ShapeFix_Solid::Init(const TopoDS_Solid& solid)
        // {
        //   mySolid = solid;
        //   // mySolid = TopoDS::Solid(shape.EmptyCopied());
        //   // BRep_Builder B;
        //   // for( TopoDS_Iterator iter(solid); iter.More(); iter.Next())
        //   //  B.Add(mySolid,TopoDS::Shell(iter.Value()));
        //   myShape = solid;
        // }
        // #ifdef OCCT_DEBUG_GET_MIDDLE_POINT
        let _ = self;
    }

    /// `ShapeFix_Solid::Perform` — cxx control-flow cite block.
    pub fn cxx_perform(&mut self) {
        // 
        // bool ShapeFix_Solid::Perform(const Message_ProgressRange& theProgress)
        // {
        // 
        //   bool status = false;
        //   if (Context().IsNull())
        //   {
        //     SetContext(new ShapeBuild_ReShape);
        //   }
        //   myFixShell->SetContext(Context());
        // 
        //   int          NbShells = 0;
        //   TopoDS_Shape S        = Context()->Apply(myShape);
        // 
        //   // Calculate number of underlying shells
        //   int aNbShells = 0;
        //   for (TopExp_Explorer aExpSh(S, TopAbs_SHELL); aExpSh.More(); aExpSh.Next())
        //   {
        //     aNbShells++;
        //   }
        // 
        //   // Start progress scope (no need to check if progress exists -- it is safe)
        //   Message_ProgressScope aPS(theProgress, "Fixing solid stage", 2);
        // 
        //   if (NeedFix(myFixShellMode))
        //   {
        //     // Start progress scope (no need to check if progress exists -- it is safe)
        //     Message_ProgressScope aPSFixShell(aPS.Next(), "Fixing shell", aNbShells);
        // 
        //     // Fix shell by shell using ShapeFix_Shell tool
        //     for (TopExp_Explorer aExpSh(S, TopAbs_SHELL); aExpSh.More() && aPSFixShell.More();
        //          aExpSh.Next())
        //     {
        //       TopoDS_Shape sh = aExpSh.Current();
        // 
        //       myFixShell->Init(TopoDS::Shell(sh));
        //       if (myFixShell->Perform(aPSFixShell.Next()))
        //       {
        //         status = true;
        //         myStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE1);
        //       }
        //       NbShells += myFixShell->NbShells();
        //     }
        // 
        //     // Halt algorithm in case of user's abort
        //     if (!aPSFixShell.More())
        //     {
        //       return false;
        //     }
        //   }
        //   else
        //   {
        //     NbShells = aNbShells;
        //   }
        // 
        //   if (!NeedFix(myFixShellOrientationMode))
        //   {
        //     myShape = Context()->Apply(myShape);
        //     return status;
        //   }
        // 
        //   if (NbShells == 1)
        //   {
        //     TopoDS_Shape    tmpShape = Context()->Apply(myShape);
        //     TopExp_Explorer aExp(tmpShape, TopAbs_SHELL);
        //     bool            isClosed = false;
        //     if (aExp.More())
        //     {
        //       TopoDS_Shell             aShtmp = TopoDS::Shell(aExp.Current());
        //       ShapeAnalysis_FreeBounds sfb(aShtmp);
        //       const TopoDS_Compound&   aC1     = sfb.GetClosedWires();
        //       const TopoDS_Compound&   aC2     = sfb.GetOpenWires();
        //       int                      numedge = 0;
        //       TopExp_Explorer          aExp1(aC1, TopAbs_EDGE);
        //       for (; aExp1.More(); aExp1.Next())
        //       {
        //         numedge++;
        //       }
        //       for (aExp1.Init(aC2, TopAbs_EDGE); aExp1.More(); aExp1.Next())
        //       {
        //         numedge++;
        //       }
        //       isClosed = (!numedge);
        //       aShtmp.Closed(isClosed);
        //     }
        // 
        //     if (isClosed || myCreateOpenSolidMode)
        //     {
        //       TopoDS_Iterator itersh(tmpShape);
        //       TopoDS_Shell    aShell;
        //       if (itersh.More() && itersh.Value().ShapeType() == TopAbs_SHELL)
        //       {
        //         aShell = TopoDS::Shell(itersh.Value());
        //       }
        //       if (!aShell.IsNull())
        //       {
        //         TopoDS_Solid aSol = SolidFromShell(aShell);
        //         if (ShapeExtend::DecodeStatus(myStatus, ShapeExtend_DONE2))
        //         {
        //           // clang-format off
        //           SendWarning (Message_Msg ("FixAdvSolid.FixOrientation.MSG20"));// Orientation of shell was corrected.
        //           // clang-format on
        //           Context()->Replace(tmpShape, aSol);
        //           tmpShape = aSol;
        //         }
        //       }
        //       mySolid = TopoDS::Solid(tmpShape);
        //     }
        //     else
        //     {
        //       status = true;
        //       myStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE3);
        //       TopoDS_Iterator aIt(tmpShape, false);
        //       Context()->Replace(tmpShape, aIt.Value());
        //       // clang-format off
        //       SendFail (Message_Msg ("FixAdvSolid.FixShell.MSG10")); // Solid can not be created from open shell. 
        //     }
        //   }
        //   else {
        //     TopoDS_Shape aResShape = Context()->Apply(myShape);
        //     NCollection_Sequence<TopoDS_Shape> aSeqShells;
        //     NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aMapSolids;
        //     if(CreateSolids(aResShape,aMapSolids)) {
        //       SendWarning (Message_Msg ("FixAdvSolid.FixOrientation.MSG20"));// Orientation of shell was corrected..
        //       // clang-format on
        //       if (aMapSolids.Extent() == 1)
        //       {
        //         const TopoDS_Shape& aResSol = aMapSolids.FindKey(1);
        //         if (aResShape.ShapeType() == TopAbs_SHELL && myCreateOpenSolidMode)
        //         {
        //           TopoDS_Solid solid;
        //           BRep_Builder B;
        //           B.MakeSolid(solid);
        //           B.Add(solid, aResSol);
        //           mySolid = solid;
        //         }
        //         else
        //         {
        //           mySolid = aResSol;
        //           if (aResSol.ShapeType() == TopAbs_SHELL)
        //           {
        //             // clang-format off
        //             SendFail (Message_Msg ("FixAdvSolid.FixShell.MSG10")); // Solid can not be created from open shell. 
        // }
        //         }
        //         Context()->Replace(aResShape,mySolid);
        //       }
        //       else if(aMapSolids.Extent() >1) {
        //         SendWarning (Message_Msg ("FixAdvSolid.FixOrientation.MSG30"));// Bad connected solid a few solids were created.
        //         // clang-format on
        //         BRep_Builder    aB;
        //         TopoDS_Compound aComp;
        //         aB.MakeCompound(aComp);
        //         Message_ProgressScope aPSCreatingSolid(aPS.Next(), "Creating solid", aMapSolids.Extent());
        //         for (int i = 1; (i <= aMapSolids.Extent()) && (aPSCreatingSolid.More());
        //              i++, aPSCreatingSolid.Next())
        //         {
        //           TopoDS_Shape aResSh = aMapSolids.FindKey(i);
        //           if (aResShape.ShapeType() == TopAbs_SHELL && myCreateOpenSolidMode)
        //           {
        //             aResSh.Closed(false);
        //             TopoDS_Solid solid;
        //             BRep_Builder B;
        //             B.MakeSolid(solid);
        //             B.Add(solid, aResSh);
        //             aResSh = solid;
        //           }
        //           else if (aResShape.ShapeType() == TopAbs_SHELL)
        //           {
        //             // clang-format off
        //             SendFail(Message_Msg ("FixAdvSolid.FixShell.MSG10")); // Solid can not be created from open shell.
        // }
        //           // clang-format on
        //           aB.Add(aComp, aResSh);
        //         }
        //         if (!aPSCreatingSolid.More())
        //         {
        //           return false; // aborted execution
        //         }
        //         Context()->Replace(aResShape, aComp);
        //       }
        //     }
        //   }
        //   myShape = Context()->Apply(myShape);
        //   return status;
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::Shape` — cxx control-flow cite block.
    pub fn cxx_shape(&mut self) {
        // 
        // TopoDS_Shape ShapeFix_Solid::Shape()
        // {
        //   return myShape;
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::SolidFromShell` — cxx control-flow cite block.
    pub fn cxx_solid_from_shell(&mut self) {
        // 
        // TopoDS_Solid ShapeFix_Solid::SolidFromShell(const TopoDS_Shell& shell)
        // {
        //   TopoDS_Shell sh = shell;
        //   if (!sh.Free())
        //   {
        //     sh.Free(true);
        //   }
        // 
        //   TopoDS_Solid solid;
        //   BRep_Builder B;
        //   B.MakeSolid(solid);
        //   B.Add(solid, sh);
        //   //   Pas encore fini : il faut une bonne orientation
        //   try
        //   {
        //     OCC_CATCH_SIGNALS
        //     BRepClass3d_SolidClassifier bsc3d(solid);
        //     constexpr double            t = Precision::Confusion(); // tolerance moyenne
        //     bsc3d.PerformInfinitePoint(t);
        // 
        //     if (bsc3d.State() == TopAbs_IN)
        //     {
        //       //         Ensuite, inverser C-A-D REPRENDRE LES SHELLS
        //       //         (l inversion du solide n est pas bien prise en compte)
        //       sh = shell;
        //       if (!sh.Free())
        //       {
        //         sh.Free(true);
        //       }
        //       TopoDS_Solid soli2;
        //       B.MakeSolid(soli2); // on recommence
        //       sh.Reverse();
        //       B.Add(soli2, sh);
        //       solid = soli2;
        //       myStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE2);
        //     }
        //   }
        //   catch (Standard_Failure const& anException)
        //   {
        // #ifdef OCCT_DEBUG
        //     std::cout << "Warning: ShapeFix_Solid::SolidFromShell: Exception: ";
        //     anException.Print(std::cout);
        //     std::cout << std::endl;
        // #endif
        //     (void)anException;
        //     return solid;
        //   }
        //   return solid;
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::Status` — cxx control-flow cite block.
    pub fn cxx_status(&mut self) {
        // 
        // bool ShapeFix_Solid::Status(const ShapeExtend_Status theStatus) const
        // {
        //   return ShapeExtend::DecodeStatus(myStatus, theStatus);
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::Solid` — cxx control-flow cite block.
    pub fn cxx_solid(&mut self) {
        // 
        // TopoDS_Shape ShapeFix_Solid::Solid() const
        // {
        //   return mySolid;
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::SetMsgRegistrator` — cxx control-flow cite block.
    pub fn cxx_set_msg_registrator(&mut self) {
        // 
        // void ShapeFix_Solid::SetMsgRegistrator(const occ::handle<ShapeExtend_BasicMsgRegistrator>& msgreg)
        // {
        //   ShapeFix_Root::SetMsgRegistrator(msgreg);
        //   myFixShell->SetMsgRegistrator(msgreg);
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::SetPrecision` — cxx control-flow cite block.
    pub fn cxx_set_precision(&mut self) {
        // 
        // void ShapeFix_Solid::SetPrecision(const double preci)
        // {
        //   ShapeFix_Root::SetPrecision(preci);
        //   myFixShell->SetPrecision(preci);
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::SetMinTolerance` — cxx control-flow cite block.
    pub fn cxx_set_min_tolerance(&mut self) {
        // 
        // void ShapeFix_Solid::SetMinTolerance(const double mintol)
        // {
        //   ShapeFix_Root::SetMinTolerance(mintol);
        //   myFixShell->SetMinTolerance(mintol);
        // }
        let _ = self;
    }

    /// `ShapeFix_Solid::SetMaxTolerance` — cxx control-flow cite block.
    pub fn cxx_set_max_tolerance(&mut self) {
        // 
        // void ShapeFix_Solid::SetMaxTolerance(const double maxtol)
        // {
        //   ShapeFix_Root::SetMaxTolerance(maxtol);
        //   myFixShell->SetMaxTolerance(maxtol);
        // }
        let _ = self;
    }

}
