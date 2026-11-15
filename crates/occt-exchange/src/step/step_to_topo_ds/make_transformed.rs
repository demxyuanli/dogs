//! `StepToTopoDS_MakeTransformed`
//! (`StepToTopoDS_MakeTransformed.cxx` / `.hxx`).

use occt_core::gp::{GpAx2, GpAx3, GpTrsf, TrsfForm};
use occt_core::toploc::TopLocLocation;
use occt_topo::shape::TopoShape;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    Axis2Placement3d, CartesianTransformationOperator3d, StepGeomHandle,
};
use crate::step::step_to_geom::{make_axis2_placement, make_transformation3d};

/// `StepToTopoDS_MakeTransformed` (`hxx:35-80`).
#[derive(Debug, Clone)]
pub struct MakeTransformed {
    /// `theTrsf` (`hxx:79`).
    trsf: GpTrsf,
}

impl Default for MakeTransformed {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeTransformed {
    /// `StepToTopoDS_MakeTransformed()` (`cxx:39`).
    pub fn new() -> Self {
        Self {
            trsf: GpTrsf::identity(),
        }
    }

    /// `Compute(Origin, Target, factors)` (`cxx:43-73`).
    pub fn compute_axis2(
        &mut self,
        origin: &Axis2Placement3d,
        target: &Axis2Placement3d,
        factors: &StepDataFactors,
    ) -> bool {
        self.trsf = GpTrsf::identity();
        let Some(orig) = make_axis2_placement(origin, factors) else {
            return false;
        };
        let Some(targ) = make_axis2_placement(target, factors) else {
            return false;
        };
        self.compute_ax2_pair(&orig.ax2(), &targ.ax2())
    }

    /// `Compute` after both placements are already `gp_Ax2`
    /// (`cxx:67-72`).
    pub fn compute_ax2_pair(&mut self, origin: &GpAx2, target: &GpAx2) -> bool {
        self.trsf = GpTrsf::identity();
        let ax3_orig = ax2_to_ax3(origin);
        let ax3_targ = ax2_to_ax3(target);
        // `cxx:71`: `theTrsf.SetTransformation(ax3Targ, ax3Orig)`.
        self.trsf
            .set_transformation_from_to(&ax3_targ, &ax3_orig);
        true
    }

    /// Store a precomputed `gp_Trsf` (record-path CTO3D).
    pub fn set_transformation(&mut self, t: GpTrsf) {
        self.trsf = t;
    }

    /// `Compute(Operator, factors)` (`cxx:77-82`).
    pub fn compute_operator(
        &mut self,
        operator: &CartesianTransformationOperator3d,
        factors: &StepDataFactors,
    ) -> bool {
        make_transformation3d(operator, &mut self.trsf, factors)
    }

    /// Compute from typed handles when the target is either axis2 or CTO3D
    /// (`TranslateMappedItem` arms `cxx:118-134`).
    pub fn compute_from_handles(
        &mut self,
        origin: Option<&StepGeomHandle>,
        target: Option<&StepGeomHandle>,
        factors: &StepDataFactors,
    ) -> bool {
        if let (Some(o), Some(t)) = (origin, target) {
            if let (Some(orig), Some(targ)) = (o.as_axis2_placement3d(), t.as_axis2_placement3d())
            {
                return self.compute_axis2(orig, targ, factors);
            }
        }
        if let Some(t) = target {
            if let Some(op) = t.as_cartesian_transformation_operator3d() {
                return self.compute_operator(op, factors);
            }
        }
        false
    }

    /// `Transformation()` (`cxx:86-89`).
    pub fn transformation(&self) -> &GpTrsf {
        &self.trsf
    }

    /// `Transform(shape)` (`cxx:93-102`): `shape.Move(TopLoc_Location(theTrsf))`.
    /// Returns false when the transform is identity.
    pub fn transform_shape(&self, shape: &mut TopoShape) -> bool {
        if self.trsf.form() == TrsfForm::Identity {
            return false;
        }
        let loc = TopLocLocation::composed(&self.trsf, TopLocLocation::identity());
        shape.move_location(&loc);
        true
    }
}

fn ax2_to_ax3(a: &GpAx2) -> GpAx3 {
    GpAx3 {
        axis: a.axis,
        vxdir: a.vxdir,
        vydir: a.vydir,
    }
}
