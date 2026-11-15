//! `StepToGeom::MakeBSplineCurve` / `MakeBSplineCurveCommon`
//! (`StepToGeom.cxx:751-945`).

use occt_core::gp::GpPnt;
use occt_core::precision;
use occt_geom::bspline_curve::MAX_DEGREE;
use occt_geom::{Curve, GeomBSplineCurve};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::BSplineCurveWithKnots;

use super::cartesian_point::make_cartesian_point;

/// Pole-independent knot surgery shared by 3D/2D (`cxx:776-894`).
struct BsplineDescriptor {
    uknots: Vec<f64>,
    umults: Vec<i32>,
    pole_range: std::ops::Range<usize>,
    should_be_periodic: bool,
}

fn bspline_descriptor(
    degree: usize,
    n_poles: usize,
    mults: &[usize],
    knots: &[f64],
) -> Option<BsplineDescriptor> {
    // Unique knots + summed multiplicities (`cxx:784-821`).
    let mut uknots: Vec<f64> = Vec::new();
    let mut umults: Vec<i32> = Vec::new();
    for (i, &k) in knots.iter().enumerate() {
        let m = mults.get(i).copied().unwrap_or(1) as i32;
        if let Some(&last) = uknots.last() {
            if k - last <= precision::epsilon(last.abs()) {
                *umults.last_mut().unwrap() += m;
                continue;
            }
        }
        uknots.push(k);
        umults.push(m);
    }
    if uknots.len() <= 1 {
        return None;
    }

    // Clamp multiplicities above degree+1 (`cxx:823-845`).
    let deg1 = degree as i32 + 1;
    let n_unique = umults.len();
    let mut first_diff = 0usize;
    let mut last_diff = 0usize;
    for i in 0..n_unique {
        if umults[i] > deg1 {
            if i == 0 {
                first_diff = (umults[i] - deg1) as usize;
            }
            if i == n_unique - 1 {
                last_diff = (umults[i] - deg1) as usize;
            }
            umults[i] = deg1;
        }
    }

    let diff = first_diff + last_diff;
    let n_unique_poles = n_poles.checked_sub(diff).filter(|n| *n > 0)?;

    // Periodic-looking descriptor (`cxx:873-894`) vs original pole count.
    let summary: i32 = umults.iter().sum();
    let should_be_periodic = summary != (n_poles as i32 + degree as i32 + 1)
        && umults[0] == umults[n_unique - 1]
        && (summary - umults[0]) == n_poles as i32;

    Some(BsplineDescriptor {
        uknots,
        umults,
        pole_range: first_diff..first_diff + n_unique_poles,
        should_be_periodic,
    })
}

/// `StepToGeom::MakeBSplineCurve` (`cxx:934-945` → Common `cxx:751-927`).
pub fn make_bspline_curve(
    sc: &BSplineCurveWithKnots,
    factors: &StepDataFactors,
) -> Option<GeomBSplineCurve> {
    if sc.degree < 1 || sc.degree > MAX_DEGREE {
        return None;
    }
    let mut poles: Vec<GpPnt> = Vec::with_capacity(sc.control_points.len());
    for p in &sc.control_points {
        poles.push(make_cartesian_point(p, factors)?);
    }
    let n_poles = poles.len();
    let d = bspline_descriptor(sc.degree, n_poles, &sc.knot_multiplicities, &sc.knots)?;

    let weights = match &sc.weights {
        Some(w) if w.len() >= d.pole_range.end => Some(w[d.pole_range.clone()].to_vec()),
        Some(_) => return None,
        None => None,
    };
    let poles = poles[d.pole_range.clone()].to_vec();
    let (uknots, umults) = (d.uknots, d.umults);

    let mut curve = if d.should_be_periodic {
        if occt_core::bspl::knots::nb_poles(sc.degree as i32, true, &umults) as usize != poles.len()
        {
            return None;
        }
        let flat =
            occt_core::bspl::knots::knot_sequence_periodic(&uknots, &umults, sc.degree as i32);
        GeomBSplineCurve::from_parts(poles, weights, flat, sc.degree, true)
    } else {
        let flat = occt_core::bspl::banded_interp::knot_sequence(&uknots, &umults, sc.degree as i32);
        match weights {
            Some(w) => GeomBSplineCurve::rational(poles, w, flat, sc.degree).ok()?,
            None => GeomBSplineCurve::new(poles, flat, sc.degree).ok()?,
        }
    };

    // Force periodicity on closed curves (`cxx:920-926`).
    if sc.closed_curve && sc.degree > 1 {
        let sp = curve.d0(curve.first_parameter());
        let ep = curve.d0(curve.last_parameter());
        if sp.square_distance(&ep) <= precision::COMPUTATIONAL {
            curve.set_periodic();
        }
    }
    Some(curve)
}
