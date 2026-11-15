//! `StepToGeom::MakeAxis2Placement` (`StepToGeom.cxx:169-212`).

use occt_core::gp::dir::DirAxis;
use occt_core::gp::{GpAx2, GpDir};
use occt_core::ANGULAR;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Axis2Placement3d;

use super::cartesian_point::make_cartesian_point;
use super::direction::make_direction;

/// Thin wrapper mirroring `Geom_Axis2Placement` for call sites that want Ax2.
#[derive(Debug, Clone, Copy)]
pub struct Axis2Placement {
    ax2: GpAx2,
}

impl Axis2Placement {
    pub fn ax2(&self) -> GpAx2 {
        self.ax2
    }
}

/// `StepToGeom::MakeAxis2Placement` (`cxx:169-212`).
pub fn make_axis2_placement(
    sa: &Axis2Placement3d,
    factors: &StepDataFactors,
) -> Option<Axis2Placement> {
    let pgp = make_cartesian_point(&sa.location, factors)?;

    // Default Z when Axis is absent or MakeDirection fails (`cxx:180-188`).
    let mut ngp = GpDir::from_axis(DirAxis::Z);
    if sa.has_axis() {
        if let Some(axis) = &sa.axis {
            if let Some(d) = make_direction(axis) {
                ngp = d;
            }
        }
    }

    let mut is_default_direction_used = true;
    let mut gp_ax2 = GpAx2::from_axis(pgp, ngp);
    if sa.has_ref_direction() {
        if let Some(refd) = &sa.ref_direction {
            if let Some(d) = make_direction(refd) {
                let vxgp = d;
                // `cxx:198`: `!Ngp.IsParallel(Vxgp, Precision::Angular())`.
                if !ngp.is_parallel_tol(&vxgp, ANGULAR) {
                    if let Ok(ax) = GpAx2::new(pgp, ngp, vxgp) {
                        gp_ax2 = ax;
                        is_default_direction_used = false;
                    }
                }
            }
        }
    }
    if is_default_direction_used {
        gp_ax2 = GpAx2::from_axis(pgp, ngp);
    }
    Some(Axis2Placement { ax2: gp_ax2 })
}
