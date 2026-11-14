//! `computePeriodicity` (`ProjLib_ComputeApproxOnPolarSurface.cxx:88-141`).

use occt_core::precision::PCONFUSION;

use crate::surface::Surface;

/// `computePeriodicity` (`cxx:88-141`): U/V periods for polar projection,
/// cleared when a rectangular trim shrinks the parametric domain.
pub(super) fn compute_periodicity(surf: &dyn Surface) -> (f64, f64) {
    let mut u_period = 0.0;
    let mut v_period = 0.0;

    if surf.is_u_periodic() {
        u_period = surf.u_period();
    } else if surf.is_u_closed() {
        let (a, b) = surf.u_range();
        u_period = b - a;
    }
    if u_period.abs() > PCONFUSION {
        let (trim_f, trim_l) = surf.u_range();
        let (base_f, base_l) = base_u_bounds(surf);
        if (base_f - trim_f).abs() + (base_l - trim_l).abs() > PCONFUSION {
            u_period = 0.0;
        }
    }

    if surf.is_v_periodic() {
        v_period = surf.v_period();
    } else if surf.is_v_closed() {
        let (a, b) = surf.v_range();
        v_period = b - a;
    }
    if v_period.abs() > PCONFUSION {
        let (trim_f, trim_l) = surf.v_range();
        let (base_f, base_l) = base_v_bounds(surf);
        if (base_f - trim_f).abs() + (base_l - trim_l).abs() > PCONFUSION {
            v_period = 0.0;
        }
    }

    (u_period, v_period)
}

fn base_u_bounds(surf: &dyn Surface) -> (f64, f64) {
    if let Some(basis) = surf.rectangular_trimmed_basis() {
        return basis.u_range();
    }
    surf.u_range()
}

fn base_v_bounds(surf: &dyn Surface) -> (f64, f64) {
    if let Some(basis) = surf.rectangular_trimmed_basis() {
        return basis.v_range();
    }
    surf.v_range()
}
