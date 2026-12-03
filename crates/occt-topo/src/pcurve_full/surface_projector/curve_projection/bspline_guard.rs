use super::*;

/// `extractBSplineCurve` (`cxx:230-241`): unwrap nested `Geom_TrimmedCurve`s
/// and keep the basis when it is a `Geom_BSplineCurve` (`down_cast`).
pub(super) fn extract_bspline_basis(curve: &dyn Curve) -> Option<Arc<dyn Curve>> {
    let mut cur: Arc<dyn Curve> = Arc::from(curve.clone_dyn());
    while let Some(basis) = cur.trim_basis() {
        cur = basis;
    }
    if cur.bspline_poles().is_some() {
        Some(cur)
    } else {
        None
    }
}

/// `isBSplineCurveInvalid` (`cxx:428-517`): `true` when the 3D curve is a
/// B-spline whose parameterization speed `|dP/dt|` varies by more than
/// `aMaxQuotientCoeff = 1500` across the knot intervals it spans (and the
/// slowest interval still moves faster than `Precision::Confusion`). The
/// caller then routes the projection through `ProjLib` (`PerformByProjLib`)
/// instead of the sampled approximation, which cannot represent a curve whose
/// parameterization is that uneven.
pub(super) fn is_bspline_curve_invalid(curve: &dyn Curve, first: f64, last: f64) -> bool {
    let Some(bs) = extract_bspline_basis(curve) else {
        return false;
    };
    // `NbKnots()` / `Knot(i)` index the *distinct* knots, while the trait hands
    // back the flattened array where a distinct knot repeats `Multiplicity`
    // times; collapse the repeats first (`cxx:446-449`).
    let mut knots: Vec<f64> = Vec::new();
    if let Some(flat) = bs.bspline_knots() {
        for k in flat {
            if knots.last().map_or(true, |p: &f64| *p != *k) {
                knots.push(*k);
            }
        }
    }
    let nb_knots = knots.len();

    // `cxx:441-451`: advance to the first knot strictly past `theFirst`.
    let mut first_param = first;
    let mut last_param = last;
    let mut an_idx = 1usize;
    while an_idx <= nb_knots && first_param < last {
        if knots[an_idx - 1] > first {
            break;
        }
        an_idx += 1;
    }

    // `cxx:456-508`: per knot interval, measure the 3D length and the smallest
    // parameterization speed on a uniform sample.
    let mut min_par_speed = occt_core::INFINITE;
    let mut knot_coeffs: Vec<f64> = Vec::new();
    while an_idx <= nb_knots && first_param < last {
        last_param = last.min(knots[an_idx - 1]);
        let mut nb_int_pnts = 23usize;
        if an_idx > 1 {
            let len_thres = 1e-2;
            let len_ratio =
                (last_param - first_param) / (knots[an_idx - 1] - knots[an_idx - 2]);
            if len_ratio < len_thres {
                nb_int_pnts = (len_ratio / len_thres * (nb_int_pnts as f64)) as usize;
                if nb_int_pnts < 2 {
                    nb_int_pnts = 2;
                }
            }
        }
        let step = (last_param - first_param) / ((nb_int_pnts - 1) as f64);
        let mut p3d1 = curve.d0(first_param);
        let mut length3d = 0.0f64;
        for int_idx in 1..nb_int_pnts {
            let param = first_param + step * (int_idx as f64);
            let p3d2 = curve.d0(param);
            let dist = p3d2.distance(&p3d1);
            length3d += dist;
            p3d1 = p3d2;
            min_par_speed = min_par_speed.min(dist / step);
        }
        let coeff = length3d / (last_param - first_param);
        if coeff.abs() > occt_core::RESOLUTION {
            knot_coeffs.push(coeff);
        }
        first_param = last_param;
        an_idx += 1;
    }

    // `cxx:509-517`.
    let mut evenly_coeff = 0.0f64;
    if !knot_coeffs.is_empty() {
        let max = knot_coeffs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let min = knot_coeffs.iter().copied().fold(f64::INFINITY, f64::min);
        evenly_coeff = max / min;
    }
    let max_quotient_coeff = 1500.0;
    evenly_coeff > max_quotient_coeff && min_par_speed > occt_core::CONFUSION
}

/// `PerformByProjLib` (`cxx:779-838`): project with `ProjLib_ProjectedCurve`
/// over `GeomAdaptor_Curve(theC3D, theFirst, theLast)` and map `GetType()` to
/// the matching `Geom2d_*` handle. Unlike `GeomProjLib::Curve2d` there is no
/// trailing `Geom2d_TrimmedCurve` re-clamp: the projector's own parameter
/// range is what OCCT stores.
pub(super) fn perform_by_projlib(
    curve: &dyn Curve,
    surf: &dyn Surface,
    first: f64,
    last: f64,
) -> Option<Arc<dyn Curve2d>> {
    let s: Arc<dyn Surface> = Arc::from(surf.clone_dyn());
    let basis: Arc<dyn Curve> = Arc::from(curve.clone_dyn());
    // `GeomAdaptor_Curve(theC3D, theFirst, theLast)` only narrows the range.
    let c: Arc<dyn Curve> = if curve.first_parameter() == first && curve.last_parameter() == last {
        basis
    } else {
        Arc::new(occt_geom::trimmed::GeomTrimmedCurveBasis::new(basis, first, last))
    };
    let proj = occt_geom::projlib::ProjectedCurve::with_surface_curve(s, c);
    // `cxx:798-820`.
    let out: Option<Arc<dyn Curve2d>> = match proj.get_type() {
        occt_core::kernel::geomabs::CurveType::Line => proj
            .line()
            .ok()
            .map(|l| Arc::new(Geom2dLine::new(*l.position())) as Arc<dyn Curve2d>),
        occt_core::kernel::geomabs::CurveType::Circle => proj
            .circle()
            .ok()
            .map(|c| Arc::new(occt_geom2d::Geom2dCircle::new(c)) as Arc<dyn Curve2d>),
        occt_core::kernel::geomabs::CurveType::Ellipse => proj
            .ellipse()
            .ok()
            .map(|e| Arc::new(occt_geom2d::Geom2dEllipse::new(e)) as Arc<dyn Curve2d>),
        occt_core::kernel::geomabs::CurveType::Parabola => proj
            .parabola()
            .ok()
            .map(|p| Arc::new(occt_geom2d::Geom2dParabola::new(p)) as Arc<dyn Curve2d>),
        occt_core::kernel::geomabs::CurveType::Hyperbola => proj
            .hyperbola()
            .ok()
            .map(|h| Arc::new(occt_geom2d::Geom2dHyperbola::new(h)) as Arc<dyn Curve2d>),
        occt_core::kernel::geomabs::CurveType::BSplineCurve => {
            proj.bspline().map(|b| b as Arc<dyn Curve2d>)
        }
        // `cxx:816-820`: `default: break` leaves `theC2D` null.
        _ => None,
    };
    // `cxx:822-826`: a null result is `ShapeExtend_FAIL2`; the caller falls
    // through to the sampled approximation.
    out
}
