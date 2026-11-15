//! `GeomToStep_MakeCartesianTransformationOperator`
//! (`GeomToStep_MakeCartesianTransformationOperator.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpMat, GpPnt, GpTrsf, GpXyz};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::cartesian_point::MakeCartesianPoint;
use super::direction::MakeDirection;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeCartesianTransformationOperator`.
#[derive(Debug, Clone)]
pub struct MakeCartesianTransformationOperator {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeCartesianTransformationOperator {
    /// `GeomToStep_MakeCartesianTransformationOperator(theTrsf, factors)`
    /// (`cxx:24-49`).
    pub fn from_trsf(the_trsf: &GpTrsf, factors: &StepDataFactors) -> Self {
        let mut an_inv = the_trsf.clone();
        let _ = an_inv.invert();
        let a_scale = an_inv.scale_factor();
        let an_inv_mat = an_inv.h_vectorial_part();

        let a_mat = the_trsf.h_vectorial_part();
        // `aTranslation = anInvTrsf.TranslationPart().Multiplied(aMat); Reverse`
        let mut a_translation = multiply_xyz_mat(&an_inv.translation_part(), &a_mat);
        a_translation = GpXyz::new(-a_translation.x(), -a_translation.y(), -a_translation.z());

        let mk_point = MakeCartesianPoint::from_point(
            &GpPnt::new(a_translation.x(), a_translation.y(), a_translation.z()),
            length_scale(factors),
        );
        let mk_dir1 = MakeDirection::from_xyz(an_inv_mat.row(1));
        let mk_dir2 = MakeDirection::from_xyz(an_inv_mat.row(2));
        let mk_dir3 = MakeDirection::from_xyz(an_inv_mat.row(3));

        let mut op = StepGeomItem::new("CARTESIAN_TRANSFORMATION_OPERATOR_3D");
        if let Some(d1) = mk_dir1.value() {
            op.push_ref(d1);
        }
        if let Some(d2) = mk_dir2.value() {
            op.push_ref(d2);
        }
        if let Some(d3) = mk_dir3.value() {
            op.push_ref(d3);
        }
        if let Some(loc) = mk_point.value() {
            op.push_ref(loc);
        }
        op.reals.push(a_scale);

        Self {
            root: GeomToStepRoot { done: true },
            value: Some(Arc::new(op)),
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}

fn multiply_xyz_mat(v: &GpXyz, mat: &GpMat) -> GpXyz {
    mat.multiplied(v)
}
