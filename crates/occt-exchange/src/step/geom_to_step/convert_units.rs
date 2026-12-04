//! `GeomConvert_Units` write arm (`GeomConvert_Units.cxx:38-163`).

use std::sync::Arc;

use occt_core::gp::{GpDir2d, GpPnt2d, GpTrsf2d};
use occt_geom::Surface;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};
use occt_geom2d::line::Geom2dLine;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use super::super::control::write_params::StepDataFactors;
use super::length_scale;

/// `MakeStepFace.cxx:370-386` — trim hyperbola/parabola on angular surfaces,
/// then convert Trimmed/Bezier to BSpline before `RadianToDegree`.
pub fn prepare_pcurve_for_step(
    c2d: Arc<dyn Curve2d>,
    surf: &dyn Surface,
    first: f64,
    last: f64,
) -> Arc<dyn Curve2d> {
    let mut c2d = c2d;
    let angular = surf.gp_sphere().is_some()
        || surf.gp_cylinder().is_some()
        || surf.gp_cone().is_some()
        || surf.gp_torus().is_some();
    if angular && (c2d.gp_hypr2d().is_some() || c2d.gp_parab2d().is_some()) {
        // Exact Hyperbola/Parabola on angular surface → trim (`cxx:370-379`).
        if c2d.trimmed_basis().is_none() && !c2d.is_bspline2d() && !c2d.is_bezier2d() {
            c2d = Arc::new(Geom2dTrimmedCurve::new(c2d, first, last));
        }
    }
    if c2d.trimmed_basis().is_some() || c2d.is_bezier2d() {
        if let Some(bs) = curve_to_bspline_curve_bspl(c2d.as_ref(), DEFAULT_PARAMETERISATION) {
            return Arc::new(bs);
        }
    }
    c2d
}

/// `GeomConvert_Units::RadianToDegree` (`cxx:38-163`).
///
/// Scales pcurve UV from OCCT parameter space into STEP write units before
/// `GeomToStep_MakeCurve`. Angle axes use [`StepDataFactors::factor_radian_degree`];
/// length axes use `1 / LengthFactor`.
pub fn radian_to_degree(
    c2d: &dyn Curve2d,
    surf: &dyn Surface,
    factors: &StepDataFactors,
) -> Arc<dyn Curve2d> {
    // `MakeStepFace.cxx:393-400`: RTS peels to BasisSurface.
    let owned;
    let surf = match surf.rectangular_trimmed_basis() {
        Some(b) => {
            owned = b;
            owned.as_ref()
        }
        None => surf,
    };

    let length_fact = 1.0 / length_scale(factors);
    let angle_fact = factors.factor_radian_degree();

    let (u_fact, v_fact) = if surf.gp_sphere().is_some() || surf.gp_torus().is_some() {
        (angle_fact, angle_fact)
    } else if surf.gp_cylinder().is_some() {
        (angle_fact, length_fact)
    } else if surf.is_surface_of_revolution() {
        (angle_fact, 1.0)
    } else if let Some((_, semi)) = surf.cone_ref() {
        (angle_fact, length_fact * semi.cos())
    } else if surf.gp_pln().is_some() {
        // Plane Circle/Ellipse: `SetScale(origin, LengthFact)` (`cxx:81-87`).
        if c2d.gp_circ2d().is_some() || c2d.gp_elips2d().is_some() {
            let mut t = GpTrsf2d::default();
            if t.set_scale(&GpPnt2d::new(0.0, 0.0), length_fact).is_err() {
                return Arc::from(c2d.clone_dyn());
            }
            let mut scaled = c2d.clone_dyn();
            scaled.transform(&t);
            return Arc::from(scaled);
        }
        (length_fact, length_fact)
    } else {
        return Arc::from(c2d.clone_dyn());
    };

    if (u_fact - 1.0).abs() <= 1e-15 && (v_fact - 1.0).abs() <= 1e-15 {
        return Arc::from(c2d.clone_dyn());
    }

    // `cxx:95-108`: Line location/direction scaled; `gp_Dir2d` renormalizes.
    if let Some(l) = c2d.gp_lin2d() {
        let loc = GpPnt2d::new(l.pos.loc.x() * u_fact, l.pos.loc.y() * v_fact);
        let Ok(dir) = GpDir2d::new(l.pos.vdir.x * u_fact, l.pos.vdir.y * v_fact) else {
            return Arc::from(c2d.clone_dyn());
        };
        return Arc::new(Geom2dLine::from_pnt_dir(loc, dir));
    }

    // Circle/Ellipse on angular surfaces → BSpline then pole affinity
    // (`cxx:111-116`).
    if c2d.gp_circ2d().is_some() || c2d.gp_elips2d().is_some() {
        if let Some(bs) = curve_to_bspline_curve_bspl(c2d, DEFAULT_PARAMETERISATION) {
            if let Some(scaled) = scale_bspline_owned(bs, u_fact, v_fact) {
                return scaled;
            }
        }
        return Arc::from(c2d.clone_dyn());
    }
    // Parabola / Hyperbola: unchanged (`cxx:117-130`).
    if c2d.gp_parab2d().is_some() || c2d.gp_hypr2d().is_some() {
        return Arc::from(c2d.clone_dyn());
    }

    if let Some(scaled) = scale_bspline_poles(c2d, u_fact, v_fact) {
        return scaled;
    }
    Arc::from(c2d.clone_dyn())
}

/// `cxx:138-152` — affinity on BSpline poles (`SetPole`).
fn scale_bspline_poles(c2d: &dyn Curve2d, u_fact: f64, v_fact: f64) -> Option<Arc<dyn Curve2d>> {
    let b = c2d.bspline_copy2d()?;
    scale_bspline_owned(b, u_fact, v_fact)
}

fn scale_bspline_owned(
    b: Geom2dBSplineCurve,
    u_fact: f64,
    v_fact: f64,
) -> Option<Arc<dyn Curve2d>> {
    let xs: Vec<f64> = b.xs.iter().map(|x| x * u_fact).collect();
    let ys: Vec<f64> = b.ys.iter().map(|y| y * v_fact).collect();
    let flat = b.flat_knots().to_vec();
    Geom2dBSplineCurve::from_flat(xs, ys, b.weights, flat, b.degree, b.periodic)
        .ok()
        .map(|c| Arc::new(c) as Arc<dyn Curve2d>)
}
