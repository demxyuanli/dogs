//! `StepToGeom::MakeBSplineSurface` (`StepToGeom.cxx:970-1166`).

use occt_core::gp::GpPnt;
use occt_core::precision;
use occt_geom::bspline_surface::GeomBSplineSurface;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::BSplineSurfaceWithKnots;

use super::cartesian_point::make_cartesian_point;

fn unique_knots_mults(knots: &[f64], mults: &[usize]) -> Option<(Vec<f64>, Vec<i32>)> {
    if knots.is_empty() || mults.is_empty() {
        return None;
    }
    let mut uk: Vec<f64> = Vec::new();
    let mut um: Vec<i32> = Vec::new();
    for (i, &k) in knots.iter().enumerate() {
        let m = mults.get(i).copied().unwrap_or(1) as i32;
        if let Some(&last) = uk.last() {
            if k - last <= precision::epsilon(last.abs()) {
                *um.last_mut().unwrap() += m;
                continue;
            }
        }
        uk.push(k);
        um.push(m);
    }
    if uk.is_empty() {
        return None;
    }
    Some((uk, um))
}

fn should_be_periodic(n_poles: usize, degree: usize, mults: &[i32]) -> bool {
    let sum: i32 = mults.iter().sum();
    if sum == (n_poles as i32 + degree as i32 + 1) {
        false
    } else {
        mults.first() == mults.last() && (sum - mults[0]) == n_poles as i32
    }
}

/// `StepToGeom::MakeBSplineSurface` (`cxx:970-1166`).
pub fn make_bspline_surface(
    ss: &BSplineSurfaceWithKnots,
    factors: &StepDataFactors,
) -> Option<GeomBSplineSurface> {
    let nu = ss.control_points.len();
    if nu == 0 {
        return None;
    }
    let nv = ss.control_points[0].len();
    if nv == 0 || ss.control_points.iter().any(|r| r.len() != nv) {
        return None;
    }

    let mut poles: Vec<Vec<GpPnt>> = Vec::with_capacity(nu);
    for row in &ss.control_points {
        let mut prow = Vec::with_capacity(nv);
        for p in row {
            prow.push(make_cartesian_point(p, factors)?);
        }
        poles.push(prow);
    }

    let (u_knots, u_mults) = unique_knots_mults(&ss.u_knots, &ss.u_multiplicities)?;
    let (v_knots, v_mults) = unique_knots_mults(&ss.v_knots, &ss.v_multiplicities)?;

    // U / V periodic descriptors (`cxx:1090-1129`).
    let u_periodic = should_be_periodic(nu, ss.u_degree, &u_mults);
    let v_periodic = should_be_periodic(nv, ss.v_degree, &v_mults);

    let flat_u =
        occt_core::bspl::banded_interp::knot_sequence(&u_knots, &u_mults, ss.u_degree as i32);
    let flat_v =
        occt_core::bspl::banded_interp::knot_sequence(&v_knots, &v_mults, ss.v_degree as i32);

    let mut surf = if let Some(ref w) = ss.weights {
        if w.len() != nu || w.iter().any(|r| r.len() != nv) {
            return None;
        }
        GeomBSplineSurface::rational(poles, w.clone(), flat_u, flat_v, ss.u_degree, ss.v_degree)
            .ok()?
    } else {
        GeomBSplineSurface::new(poles, flat_u, flat_v, ss.u_degree, ss.v_degree).ok()?
    };

    // Prefer STEP unique-mult periodic flags (`cxx:1101-1129`).
    surf.set_u_periodic_flag(u_periodic);
    surf.set_v_periodic_flag(v_periodic);
    let _ = (ss.u_closed, ss.v_closed);
    Some(surf)
}
