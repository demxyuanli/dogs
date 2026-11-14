//! `ShapeUpgrade_SplitCurve3dContinuity`
//! (`ShapeUpgrade_SplitCurve3dContinuity.cxx`, ~243 lines).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::Curve;

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};

use super::split_curve3d::SplitCurve3d;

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

/// `ShapeUpgrade_SplitCurve3dContinuity`.
#[derive(Clone)]
pub struct SplitCurve3dContinuity {
    inner: SplitCurve3d,
}

impl Default for SplitCurve3dContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve3dContinuity {
    /// `ShapeUpgrade_SplitCurve3dContinuity()` (`cxx:35-40`).
    pub fn new() -> Self {
        let mut inner = SplitCurve3d::new();
        inner.enable_continuity(GeomAbsShape::C1, CONFUSION);
        Self { inner }
    }

    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.inner.set_continuity_criterion(criterion);
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.inner.set_continuity_tolerance(tol);
    }

    pub fn into_split_curve3d(self) -> SplitCurve3d {
        self.inner
    }

    pub fn as_split_curve3d(&self) -> &SplitCurve3d {
        &self.inner
    }

    pub fn as_split_curve3d_mut(&mut self) -> &mut SplitCurve3d {
        &mut self.inner
    }

    /// `GetCurve` (`cxx:240-243`).
    pub fn get_curve(&self) -> Option<&Arc<dyn Curve>> {
        self.inner.curve()
    }
}

/// Continuity `Compute` (`cxx:78-236`).
pub(crate) fn compute_continuity_3d(tool: &mut SplitCurve3d) {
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
    let precision = PCONFUSION;
    let first = *tool.split_values().first().unwrap_or(&0.0);
    let last = *tool.split_values().last().unwrap_or(&0.0);

    if curve.continuity() < crit_u8 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE2);
    }
    if tool.split_values().len() > 2 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE1);
    }

    if curve.is_geom_trimmed() {
        if let Some((basis, _, _)) = curve.untrimmed_basis() {
            let mut spc = SplitCurve3dContinuity::new();
            spc.set_criterion(criterion);
            spc.set_tolerance(tolerance);
            spc.as_split_curve3d_mut().init(basis, first, last);
            spc.as_split_curve3d_mut()
                .set_split_values(tool.split_values());
            spc.as_split_curve3d_mut().compute();
            let vals = spc.as_split_curve3d().split_values().to_vec();
            *tool.base_mut().split_values_mut() = vals;
            tool.base_mut()
                .or_status(spc.as_split_curve3d().take_status());
            return;
        }
    }

    if let Some((basis, _)) = curve.offset_curve() {
        let bas_criterion = match criterion {
            GeomAbsShape::C1 => GeomAbsShape::C2,
            GeomAbsShape::C2 => GeomAbsShape::C3,
            GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
            _ => GeomAbsShape::C2,
        };
        let mut spc = SplitCurve3dContinuity::new();
        spc.set_criterion(bas_criterion);
        spc.set_tolerance(tolerance);
        spc.as_split_curve3d_mut().init(basis, first, last);
        spc.as_split_curve3d_mut()
            .set_split_values(tool.split_values());
        spc.as_split_curve3d_mut().compute();
        let vals = spc.as_split_curve3d().split_values().to_vec();
        *tool.base_mut().split_values_mut() = vals;
        tool.base_mut()
            .or_status(spc.as_split_curve3d().take_status());
        return;
    }

    let Some(bs_ref) = curve.as_bspline_curve() else {
        return;
    };
    let mut bs = bs_ref.clone();
    raise_knots_3d(tool, &mut bs, my_cont, tolerance, precision, first);
    tool.set_curve(Arc::new(bs));
    if tool.split_values().len() > 2 {
        tool.base_mut().set_status(SHAPEEXTEND_DONE1);
    }
}

fn raise_knots_3d(
    tool: &mut SplitCurve3d,
    bs: &mut GeomBSplineCurve,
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
    let mut last_ind = occt_core::bspl::locate::last_u_knot_index(degree, &mults) - 1;
    let mut j = 2usize;
    while j <= tool.split_values().len() {
        let last = tool.split_values()[j - 1];
        let mut iknot = first_ind;
        while iknot <= last_ind {
            let idx = (iknot - 1) as usize;
            if idx >= knots.len() {
                break;
            }
            let valknot = {
                let (k2, _) = bs.distinct_knots_and_mults();
                if idx >= k2.len() {
                    break;
                }
                k2[idx]
            };
            if valknot <= first + precision {
                iknot += 1;
                continue;
            }
            if valknot > last - precision {
                break;
            }
            let (_, mults_now) = bs.distinct_knots_and_mults();
            let continuity = degree - mults_now.get(idx).copied().unwrap_or(0);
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
                    if new_mult == 0 {
                        last_ind = occt_core::bspl::locate::last_u_knot_index(
                            degree,
                            &bs.distinct_knots_and_mults().1,
                        ) - 1;
                        iknot -= 1;
                    }
                } else {
                    let (k2, _) = bs.distinct_knots_and_mults();
                    let u = k2[idx];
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
