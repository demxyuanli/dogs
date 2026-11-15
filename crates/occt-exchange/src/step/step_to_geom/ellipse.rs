//! `StepToGeom::MakeEllipse` (`StepToGeom.cxx:1537-1564`).

use occt_core::gp::GpElips;
use occt_geom::GeomEllipse;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Ellipse;

use super::axis2_from_step;

/// `StepToGeom::MakeEllipse` (`cxx:1537-1564`).
pub fn make_ellipse(sc: &Ellipse, factors: &StepDataFactors) -> Option<GeomEllipse> {
    let ax2 = axis2_from_step(&sc.position, factors)?;
    let mut a = ax2;
    let lf = factors.length_factor;
    let major_r = sc.semi_axis1 * lf;
    let minor_r = sc.semi_axis2 * lf;
    if major_r - minor_r >= 0.0 {
        Some(GeomEllipse::new(GpElips::new(a, major_r, minor_r)))
    } else {
        // `cxx:1557-1561`: swap radii and turn X by `XDirection ^ Direction`.
        if let Ok(xd) = a.x_direction().crossed(&a.direction()) {
            a.set_x_direction(xd);
        }
        Some(GeomEllipse::new(GpElips::new(a, minor_r, major_r)))
    }
}
