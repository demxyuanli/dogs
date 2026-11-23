//! `StepToGeom::MakeSweptSurface` / LinearExtrusion / Revolution
//! (`StepToGeom.cxx:2007-2096`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::gp::{GpAx2, GpDir, GpLin};
use occt_core::precision::{ANGULAR, CONFUSION};
use occt_geom::{
    Curve, GeomCircle, GeomEllipse, GeomSurfaceOfLinearExtrusion, GeomSurfaceOfRevolution,
    GeomTrimmedCurveBasis, Surface,
};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{SurfaceOfLinearExtrusion, SurfaceOfRevolution};

use super::axis1::make_axis1_placement;
use super::curve::{make_curve, CurveInput};
use super::vector::make_vector_with_magnitude;

/// `StepToGeom::MakeSurfaceOfLinearExtrusion` (`cxx:2007-2029`).
pub fn make_surface_of_linear_extrusion(
    ss: &SurfaceOfLinearExtrusion,
    factors: &StepDataFactors,
) -> Option<Arc<dyn Surface>> {
    let c_input = CurveInput::from_handle(&ss.swept_curve)?;
    let c = make_curve(&c_input, factors)?;
    let v = make_vector_with_magnitude(&ss.extrusion_axis, factors)?;
    let d = GpDir::from_vec(&v).ok()?;
    // Degenerate: Geom_Line parallel to extrusion (`cxx:2021-2024`).
    if c.is_line() && !c.is_geom_trimmed() {
        if let Ok(line_dir) = GpDir::from_vec(&c.d1(0.0).1) {
            if line_dir.is_parallel_tol(&d, ANGULAR) {
                return None;
            }
        }
    }
    Some(Arc::new(GeomSurfaceOfLinearExtrusion::new(c, d)) as Arc<dyn Surface>)
}

/// `StepToGeom::MakeSurfaceOfRevolution` (`cxx:2037-2074`).
pub fn make_surface_of_revolution(
    ss: &SurfaceOfRevolution,
    factors: &StepDataFactors,
) -> Option<Arc<dyn Surface>> {
    let c_input = CurveInput::from_handle(&ss.swept_curve)?;
    let mut c = make_curve(&c_input, factors)?;
    let a = make_axis1_placement(&ss.axis_position, factors)?;

    // OCC952: circle/ellipse with centre on axis (`cxx:2049-2069`).
    let is_circ = c.gp_circ().is_some();
    let is_elips = c.gp_ellipse().is_some();
    if is_circ || is_elips {
        let (pc, norm, x_axis) = if let Some(circ) = c.gp_circ() {
            (
                circ.location(),
                *circ.axis().direction(),
                *circ.x_axis().direction(),
            )
        } else if let Some(el) = c.gp_ellipse() {
            (
                el.location(),
                *el.axis().direction(),
                *el.x_axis().direction(),
            )
        } else {
            return Some(Arc::new(GeomSurfaceOfRevolution::new(c, a)) as Arc<dyn Surface>);
        };
        let rl = GpLin::new(a.clone());
        if rl.distance(&pc) < CONFUSION {
            let dirline = a.direction();
            if dirline.is_normal_tol(&norm, ANGULAR)
                && (dirline.is_parallel_tol(&x_axis, ANGULAR) || is_circ)
            {
                let axnew = GpAx2::new(pc, norm, dirline.reversed()).ok()?;
                if let Some(mut circ) = c.gp_circ() {
                    circ.set_position(&axnew);
                    // `cxx:2078-2082`: `Geom_TrimmedCurve(C, 0, PI)`.
                    c = Arc::new(
                        GeomTrimmedCurveBasis::with_sense(
                            Arc::new(GeomCircle::new(circ)),
                            0.0,
                            PI,
                            true,
                        )
                        .ok()?,
                    ) as Arc<dyn Curve>;
                } else if let Some(mut el) = c.gp_ellipse() {
                    el.set_position(axnew);
                    c = Arc::new(
                        GeomTrimmedCurveBasis::with_sense(
                            Arc::new(GeomEllipse::new(el)),
                            0.0,
                            PI,
                            true,
                        )
                        .ok()?,
                    ) as Arc<dyn Curve>;
                }
            }
        }
    }

    Some(Arc::new(GeomSurfaceOfRevolution::new(c, a)) as Arc<dyn Surface>)
}
