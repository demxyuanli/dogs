//! `StepToGeom::MakeTransformation3d` (`StepToGeom.cxx:2153-2214`).

use occt_core::gp::dir::DirAxis;
use occt_core::gp::{GpAx3, GpDir, GpTrsf};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::CartesianTransformationOperator3d;

use super::cartesian_point::make_cartesian_point;
use super::direction::make_direction;

/// `StepToGeom::MakeTransformation3d` (`cxx:2153-2214`).
///
/// Returns `true` and writes `ct` when LocalOrigin decodes; otherwise `false`.
pub fn make_transformation3d(
    scto: &CartesianTransformationOperator3d,
    ct: &mut GpTrsf,
    factors: &StepDataFactors,
) -> bool {
    let Some(pgp) = make_cartesian_point(&scto.local_origin, factors) else {
        return false;
    };

    // Default X / Y when Axis1 / Axis2 absent or MakeDirection fails (`cxx:2165-2185`).
    let mut d1 = GpDir::from_axis(DirAxis::X);
    if let Some(a1) = &scto.axis1 {
        if let Some(d) = make_direction(a1) {
            d1 = d;
        }
    }

    let mut d2 = GpDir::from_axis(DirAxis::Y);
    if let Some(a2) = &scto.axis2 {
        if let Some(d) = make_direction(a2) {
            d2 = d;
        }
    }

    let mut is_default_direction_used = true;
    let mut d3 = GpDir::from_axis(DirAxis::Z);
    if let Some(a3) = &scto.axis3 {
        if let Some(d) = make_direction(a3) {
            d3 = d;
            is_default_direction_used = false;
        }
    }
    if is_default_direction_used {
        d3 = d1
            .crossed(&d2)
            .unwrap_or_else(|_| GpDir::from_axis(DirAxis::Z));
    }

    // `gp_Ax3(Pgp, D3, D1)` (`cxx:2204`) — CrossCross when D1 is not normal to D3.
    let result = GpAx3::from_point_dir_x(pgp, d3, &d1).unwrap_or_else(|_| {
        let ydir = d3
            .crossed(&d1)
            .unwrap_or_else(|_| GpDir::from_axis(DirAxis::Y));
        let xdir = ydir
            .crossed(&d3)
            .unwrap_or_else(|_| GpDir::from_axis(DirAxis::X));
        GpAx3 {
            axis: occt_core::gp::GpAx1::new(pgp, d3),
            vxdir: xdir,
            vydir: ydir,
        }
    });

    ct.set_transformation(&result);
    if let Some(s) = scto.scale {
        let _ = ct.set_scale_factor(s);
    }
    // `cxx:2210`: `CT = CT.Inverted()`.
    if ct.invert().is_err() {
        return false;
    }
    true
}
