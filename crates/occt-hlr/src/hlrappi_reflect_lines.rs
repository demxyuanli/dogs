//! `HLRAppli_ReflectLines` - reflect ("silhouette") lines of a shape for a
//! user-defined view, represented by 3D edges.
//!
//! Source: `ModelingAlgorithms/TKHLR/HLRAppli/HLRAppli_ReflectLines.cxx`
//! (OCCT 8.0.0) and `HLRAppli_ReflectLines.hxx`.
//!
//! Ported: the constructor (`cxx:24-27`), `SetAxes` (`cxx:32-58`), `Perform`
//! (`cxx:61-77`), `GetCompoundOf3dEdges` (`cxx:80-91`) and `GetResult`
//! (`cxx:95-98`).

use std::sync::Arc;

use occt_core::gp::{GpAx3, GpDir, GpPnt, GpTrsf};
use occt_core::precision::PCONFUSION;
use occt_topo::brep_lib_same_parameter::same_parameter_shape;
use occt_topo::shape::TopoShape;

use crate::hlr_algo::HlrAlgoProjector;
use crate::hlrbrep_algo::HlrBRepAlgo;
use crate::hlrbrep_hlr_to_shape::HlrBRepHlrToShape;
use crate::hlrbrep_type_of_resulting_edge::HlrBRepTypeOfResultingEdge;

/// `HLRAppli_ReflectLines` (`HLRAppli_ReflectLines.hxx:34-70`).
pub struct HLRAppliReflectLines {
    /// `HLRAlgo_Projector myProjector` (`hxx:68`).
    my_projector: HlrAlgoProjector,
    /// `occ::handle<HLRBRep_Algo> myHLRAlgo` (`hxx:69`): null until `Perform`.
    my_hlr_algo: Option<HlrBRepAlgo>,
    /// `TopoDS_Shape myShape` (`hxx:70`).
    my_shape: TopoShape,
}

impl HLRAppliReflectLines {
    /// `HLRAppli_ReflectLines(const TopoDS_Shape&)` (`cxx:24-27`).
    pub fn new(shape: &TopoShape) -> Self {
        Self {
            my_projector: HlrAlgoProjector::new(),
            my_hlr_algo: None,
            my_shape: shape.clone(),
        }
    }

    /// `SetAxes(Nx, Ny, Nz, XAt, YAt, ZAt, XUp, YUp, ZUp)` (`cxx:32-58`): the
    /// view normal, the view point and the vertical direction.
    ///
    /// `gp_Dir` construction and `gp_Dir::Crossed` raise on a null direction
    /// (`cxx:48-51`), reported as `Err`.
    #[allow(clippy::too_many_arguments)]
    pub fn set_axes(
        &mut self,
        nx: f64,
        ny: f64,
        nz: f64,
        x_at: f64,
        y_at: f64,
        z_at: f64,
        x_up: f64,
        y_up: f64,
        z_up: f64,
    ) -> Result<(), &'static str> {
        // `cxx:42-43`: the `Prs3d_Projector` call is commented out in OCCT and
        // the two constants are the only ones used.
        let is_perspective = false;
        let a_focus = 1.0;

        // `cxx:47-53`.
        let at = GpPnt::new(x_at, y_at, z_at);
        let z_pers = GpDir::new(nx, ny, nz)?;
        let y_pers = GpDir::new(x_up, y_up, z_up)?;
        let x_pers = y_pers.crossed(&z_pers)?;
        let axe = GpAx3::new(at, z_pers, &x_pers)?;
        let mut t = GpTrsf::identity();
        // `T.SetTransformation(Axe)` (`cxx:54`).
        t.set_transformation(&axe);

        // `myProjector = HLRAlgo_Projector(T, IsPerspective, aFocus)` (`cxx:57`).
        self.my_projector = HlrAlgoProjector::from_trsf(&t, is_perspective, a_focus)?;
        Ok(())
    }

    /// `Perform()` (`cxx:61-77`).
    pub fn perform(&mut self) -> Result<(), &'static str> {
        let mut algo = HlrBRepAlgo::new();
        // `myHLRAlgo->Add(myShape, 0)` (`cxx:65`).
        algo.add(&self.my_shape, 0);
        // `myHLRAlgo->Projector(myProjector)` (`cxx:66`).
        algo.base_mut()
            .set_projector(Arc::new(self.my_projector.clone()));
        algo.base_mut().update()?;
        // `myHLRAlgo->Hide()` (`cxx:68`).
        algo.base_mut().hide();
        self.my_hlr_algo = Some(algo);
        Ok(())
    }

    /// `GetCompoundOf3dEdges(type, visible, In3d)` (`cxx:80-91`).
    ///
    /// `None` is the null `TopoDS_Shape` OCCT returns when the algorithm has
    /// not been run (or produced nothing).
    pub fn get_compound_of_3d_edges(
        &self,
        r#type: HlrBRepTypeOfResultingEdge,
        visible: bool,
        in3d: bool,
    ) -> Option<TopoShape> {
        let algo = self.my_hlr_algo.as_ref()?;
        // `HLRBRep_HLRToShape aHLRToShape(myHLRAlgo)` (`cxx:84`).
        let mut hlrtoshape = HlrBRepHlrToShape::new(HlrBRepAlgo::from(algo));
        let compound = hlrtoshape.compound_of_edges(r#type, visible, in3d)?;
        // `BRepLib::SameParameter(theCompound, Precision::PConfusion(),
        // false)` (`cxx:88`).
        same_parameter_shape(&compound, PCONFUSION, false);
        Some(compound)
    }

    /// `GetResult()` (`cxx:95-98`): `GetCompoundOf3dEdges(HLRBRep_OutLine,
    /// true, true)`.
    pub fn get_result(&self) -> Option<TopoShape> {
        self.get_compound_of_3d_edges(HlrBRepTypeOfResultingEdge::OutLine, true, true)
    }
}
