//! `ShapeUpgrade_SplitCurve2dContinuity`
//! (`ShapeUpgrade_SplitCurve2dContinuity.cxx`, ~227 lines).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::PCONFUSION;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};

use super::split_curve2d::SplitCurve2d;

fn cont_level(criterion: GeomAbsShape) -> i32 {
    match criterion {
        GeomAbsShape::C0 => 0,
        GeomAbsShape::C1 => 1,
        GeomAbsShape::C2 => 2,
        GeomAbsShape::C3 => 3,
        GeomAbsShape::CN => 4,
        _ => 1,
    }
}

fn geom_abs_as_u8(s: GeomAbsShape) -> u8 {
    match s {
        GeomAbsShape::C0 => 0,
        GeomAbsShape::G1 => 1,
        GeomAbsShape::C1 => 2,
        GeomAbsShape::G2 => 3,
        GeomAbsShape::C2 => 4,
        GeomAbsShape::C3 => 5,
        GeomAbsShape::CN => 6,
    }
}

/// `ShapeUpgrade_SplitCurve2dContinuity` — configures [`SplitCurve2d`] Continuity
/// `Compute` (`cxx:77-227`).
#[derive(Clone)]
pub struct SplitCurve2dContinuity {
    inner: SplitCurve2d,
}

impl Default for SplitCurve2dContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve2dContinuity {
    /// `ShapeUpgrade_SplitCurve2dContinuity()` (`cxx:34-39`).
    pub fn new() -> Self {
        let mut inner = SplitCurve2d::new();
        inner.enable_continuity(GeomAbsShape::C1, PCONFUSION);
        Self { inner }
    }

    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.inner.set_continuity_criterion(criterion);
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.inner.set_continuity_tolerance(tol);
    }

    pub fn into_split_curve2d(self) -> SplitCurve2d {
        self.inner
    }

    pub fn as_split_curve2d(&self) -> &SplitCurve2d {
        &self.inner
    }

    pub fn as_split_curve2d_mut(&mut self) -> &mut SplitCurve2d {
        &mut self.inner
    }
}

/// Continuity `Compute` for a configured [`SplitCurve2d`] (`cxx:77-227`).
pub(crate) fn compute_continuity_2d(tool: &mut SplitCurve2d) {
    let Some(criterion) = tool.continuity_criterion() else {
        tool.base_mut().compute();
        return;
    };
    let tolerance = tool.continuity_tolerance();
    let my_cont = cont_level(criterion);
    let crit_u8 = geom_abs_as_u8(criterion);

    let Some(curve) = tool.curve().cloned() else {
        return;
    };
    if curve.continuity() < crit_u8 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE2);
    }
    if tool.split_values().len() > 2 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE1);
    }
    let precision = PCONFUSION;
    let first = *tool.split_values().first().unwrap_or(&0.0);
    let last = *tool.split_values().last().unwrap_or(&0.0);

    if curve.trimmed_basis().is_some() {
        let Some(basis) = curve.trimmed_basis() else {
            return;
        };
        let mut spc = SplitCurve2dContinuity::new();
        spc.set_criterion(criterion);
        spc.set_tolerance(tolerance);
        let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
        spc.as_split_curve2d_mut().init(bas, first, last);
        spc.as_split_curve2d_mut()
            .set_split_values(tool.split_values());
        spc.as_split_curve2d_mut().compute();
        let vals = spc.as_split_curve2d().split_values().to_vec();
        *tool.base_mut().split_values_mut() = vals;
        tool.base_mut()
            .or_status(spc.as_split_curve2d().take_status());
        return;
    }

    if curve.offset_basis().is_some() {
        let bas_criterion = match criterion {
            GeomAbsShape::C1 => GeomAbsShape::C2,
            GeomAbsShape::C2 => GeomAbsShape::C3,
            GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
            _ => GeomAbsShape::C2,
        };
        let Some(basis) = curve.offset_basis() else {
            return;
        };
        let mut spc = SplitCurve2dContinuity::new();
        spc.set_criterion(bas_criterion);
        spc.set_tolerance(tolerance);
        let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
        spc.as_split_curve2d_mut().init(bas, first, last);
        spc.as_split_curve2d_mut()
            .set_split_values(tool.split_values());
        spc.as_split_curve2d_mut().compute();
        let vals = spc.as_split_curve2d().split_values().to_vec();
        *tool.base_mut().split_values_mut() = vals;
        tool.base_mut()
            .or_status(spc.as_split_curve2d().take_status());
        return;
    }

    let Some(mut bs) = curve.bspline_copy2d() else {
        return;
    };
    raise_knots_2d(tool, &mut bs, my_cont, tolerance, precision, first);
    tool.set_curve(Arc::new(bs));
    if tool.split_values().len() > 2 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE1);
    }
}

fn raise_knots_2d(
    tool: &mut SplitCurve2d,
    bs: &mut Geom2dBSplineCurve,
    my_cont: i32,
    tolerance: f64,
    precision: f64,
    mut first: f64,
) {
    let (knots, mults) = bs.distinct_knots_and_mults();
    if knots.len() <= 2 {
        return;
    }
    tool.base_mut().nb_curves = 1;
    let degree = bs.degree() as i32;
    let first_ind = occt_core::bspl::locate::first_u_knot_index(degree, &mults) + 1;
    let last_ind = occt_core::bspl::locate::last_u_knot_index(degree, &mults) - 1;
    let mut iknot = first_ind;
    let mut j = 2usize;
    while j <= tool.split_values().len() {
        let last = tool.split_values()[j - 1];
        while iknot <= last_ind {
            let idx = (iknot - 1) as usize;
            if idx >= knots.len() {
                break;
            }
            let valknot = knots[idx];
            if valknot <= first + precision {
                iknot += 1;
                continue;
            }
            if valknot >= last - precision {
                break;
            }
            let continuity = degree - mults[idx];
            if continuity < my_cont {
                let mut new_mult = degree - my_cont;
                if new_mult < 0 {
                    new_mult = 0;
                }
                let mut corrected = bs
                    .remove_knot(iknot, new_mult, tolerance)
                    .unwrap_or(false);
                if corrected && new_mult > 0 {
                    let (_, mults2) = bs.distinct_knots_and_mults();
                    let c2 = degree - mults2.get(idx).copied().unwrap_or(0);
                    corrected = c2 >= my_cont;
                }
                if corrected {
                    tool.base_mut().or_status(SHAPEEXTEND_DONE3);
                } else {
                    let u = knots[idx];
                    tool.base_mut().split_values_mut().insert(j - 1, u);
                    j += 1;
                    tool.base_mut().nb_curves += 1;
                }
            }
            iknot += 1;
        }
        first = last;
        j += 1;
    }
}
