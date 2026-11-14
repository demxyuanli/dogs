//! `ShapeConstruct::JoinCurves` 3d/2d (`ShapeConstruct.cxx:531-687`) and the
//! `ShapeConstruct_Curve::ConvertToBSpline` helpers those arms call
//! (`ShapeConstruct_Curve.cxx:172-365`).

use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::gp::{GpAx2, GpPln, GpPnt, GpPnt2d};
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::approx::{ApproxCurve2d, ApproxCurve3d};
use occt_geom::convert_bspl::{bspline_copy, curve_to_bspline_curve, CompCurveToBSplineCurve};
use occt_geom::geom_api::to_2d;
use occt_geom::geom_lib::to_3d;
use occt_geom::{Curve, GeomBSplineCurve, GeomTrimmedCurve};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::curve_to_bspline_curve_bspl;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::Orientation;

/// `GetCurveCopy` (`ShapeConstruct.cxx:466-478`) for 3d curves.
fn get_curve_copy_3d(
    curve: &Arc<dyn Curve>,
    first: &mut f64,
    last: &mut f64,
    orient: Orientation,
) -> Arc<dyn Curve> {
    if orient == Orientation::Reversed {
        let cf = *first;
        *first = curve.reversed_parameter(*last);
        *last = curve.reversed_parameter(cf);
        Arc::from(curve.reversed())
    } else {
        Arc::from(curve.clone_dyn())
    }
}

/// `GetCurveCopy` for 2d curves (`cxx:466-478`).
fn get_curve_copy_2d(
    curve: &Arc<dyn Curve2d>,
    first: &mut f64,
    last: &mut f64,
    orient: Orientation,
) -> Arc<dyn Curve2d> {
    if orient == Orientation::Reversed {
        let cf = *first;
        *first = curve.reversed_parameter(*last);
        *last = curve.reversed_parameter(cf);
        Arc::from(curve.reversed())
    } else {
        Arc::from(curve.clone_dyn())
    }
}

/// `SegmentCurve` (`cxx:482-496`) for a 3d B-spline.
fn segment_curve_3d(curve: &mut GeomBSplineCurve, first: f64, last: f64) {
    if curve.first_parameter() < first - PCONFUSION || curve.last_parameter() > last + PCONFUSION {
        let (a, b) = if curve.is_periodic() {
            (first, last)
        } else {
            (
                curve.first_parameter().max(first),
                curve.last_parameter().min(last),
            )
        };
        let _ = curve.segment(a, b, PCONFUSION);
    }
}

/// `SegmentCurve` for a 2d B-spline (`cxx:482-496`).
fn segment_curve_2d(curve: &mut Geom2dBSplineCurve, first: f64, last: f64) {
    if curve.first_parameter() < first - PCONFUSION || curve.last_parameter() > last + PCONFUSION {
        let (a, b) = if curve.is_periodic() {
            (first, last)
        } else {
            (
                curve.first_parameter().max(first),
                curve.last_parameter().min(last),
            )
        };
        let _ = curve.segment(a, b, PCONFUSION);
    }
}

/// `GetReversedParameters` (`cxx:500-526`).
fn get_reversed_parameters_dist(
    d11: f64,
    d21: f64,
    d12: f64,
    d22: f64,
    is_rev1: &mut bool,
    is_rev2: &mut bool,
) {
    *is_rev1 = false;
    *is_rev2 = false;
    let dmin1 = d11.min(d21);
    let dmin2 = d12.min(d22);
    if (dmin1 - dmin2).abs() <= CONFUSION || dmin2 > dmin1 {
        *is_rev1 = d11 < d21;
    } else if dmin2 < dmin1 {
        *is_rev1 = d12 < d22;
        *is_rev2 = true;
    }
}

/// `ShapeConstruct_Curve::ConvertToBSpline` 3d (`cxx:172-265`).
pub fn convert_curve_to_bspline(
    c: &dyn Curve,
    first: f64,
    last: f64,
    prec: f64,
) -> Option<GeomBSplineCurve> {
    let mut bspl: Option<GeomBSplineCurve> = None;
    if c.bspline_poles().is_some() {
        bspl = bspline_copy(c).ok();
    } else if c.bezier_poles().is_some() || c.gp_line().is_some() || c.is_line() {
        let tc = GeomTrimmedCurve::new(Arc::from(c.clone_dyn()), first, last);
        bspl = curve_to_bspline_curve(&tc, ParameterisationType::TgtThetaOver2).ok();
    }
    if let Some(bs) = bspl {
        let mut fbsp = bs.first_parameter();
        let mut lbsp = bs.last_parameter();
        let mut segment = false;
        if first > fbsp + PCONFUSION {
            fbsp = first;
            segment = true;
        }
        if last < lbsp - PCONFUSION {
            lbsp = last;
            segment = true;
        }
        if !segment {
            return Some(bs);
        }
        let mut copy = bs.clone();
        if copy.segment(fbsp, lbsp, PCONFUSION).is_ok() {
            return Some(copy);
        }
        bspl = Some(bs);
    }
    let newc: Arc<dyn Curve> = match bspl {
        Some(bs) => Arc::new(bs),
        None => Arc::from(c.clone_dyn()),
    };
    let trimmed: Arc<dyn Curve> = Arc::new(GeomTrimmedCurve::new(newc, first, last));
    let conv = ApproxCurve3d::new(trimmed, prec, Shape::C1, 1000, 9).ok()?;
    if conv.is_done() || conv.has_result() {
        return conv.curve().cloned();
    }
    None
}

/// `ShapeConstruct_Curve::ConvertToBSpline` 2d (`cxx:270-365`).
pub fn convert_curve2d_to_bspline(
    c: &dyn Curve2d,
    first: f64,
    last: f64,
    prec: f64,
) -> Option<Geom2dBSplineCurve> {
    let mut bspl: Option<Geom2dBSplineCurve> = None;
    if c.is_bspline2d() {
        bspl = c.bspline_copy2d();
    } else if c.is_bezier2d() || c.is_line() {
        let tc = Geom2dTrimmedCurve::new(Arc::from(c.clone_dyn()), first, last);
        bspl = curve_to_bspline_curve_bspl(&tc, ParameterisationType::TgtThetaOver2);
    }
    if let Some(bs) = bspl {
        let mut fbsp = bs.first_parameter();
        let mut lbsp = bs.last_parameter();
        let mut segment = false;
        if first > fbsp + PCONFUSION {
            fbsp = first;
            segment = true;
        }
        if last < lbsp - PCONFUSION {
            lbsp = last;
            segment = true;
        }
        if !segment {
            return Some(bs);
        }
        let mut copy = bs.clone();
        if copy.segment(fbsp, lbsp, PCONFUSION).is_ok() {
            return Some(copy);
        }
        bspl = Some(bs);
    }
    let newc: Arc<dyn Curve2d> = match bspl {
        Some(bs) => Arc::new(bs),
        None => Arc::from(c.clone_dyn()),
    };
    let conv = ApproxCurve2d::new(newc, first, last, prec, prec, Shape::C1, 9, 1000).ok()?;
    if conv.is_done() || conv.has_result() {
        return conv.curve().cloned();
    }
    None
}

/// `ShapeConstruct::JoinCurves` 3d (`cxx:531-592`).
///
/// Mutates `first1`/`last1`/`first2`/`last2` when orientation reverses the
/// copies (`GetCurveCopy`).
pub fn join_curves_3d(
    ac3d1: &Arc<dyn Curve>,
    ac3d2: &Arc<dyn Curve>,
    orient1: Orientation,
    orient2: Orientation,
    first1: &mut f64,
    last1: &mut f64,
    first2: &mut f64,
    last2: &mut f64,
    is_rev1: &mut bool,
    is_rev2: &mut bool,
) -> Option<Arc<dyn Curve>> {
    let c3d1 = get_curve_copy_3d(ac3d1, first1, last1, orient1);
    let c3d2 = get_curve_copy_3d(ac3d2, first2, last2, orient2);
    let mut bsplc1 = convert_curve_to_bspline(c3d1.as_ref(), *first1, *last1, CONFUSION)?;
    let mut bsplc2 = convert_curve_to_bspline(c3d2.as_ref(), *first2, *last2, CONFUSION)?;
    segment_curve_3d(&mut bsplc1, *first1, *last1);
    segment_curve_3d(&mut bsplc2, *first2, *last2);

    let nb1 = bsplc1.nb_poles();
    let nb2 = bsplc2.nb_poles();
    if nb1 == 0 || nb2 == 0 {
        return None;
    }
    let pp11 = *bsplc1.pole(0);
    let pp12 = *bsplc1.pole(nb1 - 1);
    let pp21 = *bsplc2.pole(0);
    let pp22 = *bsplc2.pole(nb2 - 1);
    get_reversed_parameters_dist(
        pp11.distance(&pp21),
        pp12.distance(&pp21),
        pp11.distance(&pp22),
        pp22.distance(&pp12),
        is_rev1,
        is_rev2,
    );
    if *is_rev1 {
        Curve::reverse(&mut bsplc1);
    }
    if *is_rev2 {
        Curve::reverse(&mut bsplc2);
    }
    let nb1 = bsplc1.nb_poles();
    let mid = GpPnt::new(
        0.5 * (bsplc1.pole(nb1 - 1).x() + bsplc2.pole(0).x()),
        0.5 * (bsplc1.pole(nb1 - 1).y() + bsplc2.pole(0).y()),
        0.5 * (bsplc1.pole(nb1 - 1).z() + bsplc2.pole(0).z()),
    );
    bsplc1.set_pole(nb1 - 1, mid);
    bsplc2.set_pole(0, mid);
    let mut connect = CompCurveToBSplineCurve::from_bspline(bsplc1, ParameterisationType::TgtThetaOver2);
    // `Add(..., After=true, WithRatio=false, MinM=0)` (`cxx:587`).
    if !connect
        .add(&bsplc2, CONFUSION, true, false, 0)
        .ok()?
    {
        return None;
    }
    let out = connect.into_curve()?;
    Some(Arc::new(out))
}

/// `ShapeConstruct::JoinCurves` 2d (`cxx:597-687`).
pub fn join_curves_2d(
    a_c2d1: &Arc<dyn Curve2d>,
    a_c2d2: &Arc<dyn Curve2d>,
    orient1: Orientation,
    orient2: Orientation,
    first1: &mut f64,
    last1: &mut f64,
    first2: &mut f64,
    last2: &mut f64,
    is_rev1: &mut bool,
    is_rev2: &mut bool,
    is_error: bool,
) -> Option<Arc<dyn Curve2d>> {
    let c2d1 = get_curve_copy_2d(a_c2d1, first1, last1, orient1);
    let c2d2 = get_curve_copy_2d(a_c2d2, first2, last2, orient2);
    let mut bsplc12d = convert_curve2d_to_bspline(c2d1.as_ref(), *first1, *last1, CONFUSION)?;
    let mut bsplc22d = convert_curve2d_to_bspline(c2d2.as_ref(), *first2, *last2, CONFUSION)?;
    segment_curve_2d(&mut bsplc12d, *first1, *last1);
    segment_curve_2d(&mut bsplc22d, *first2, *last2);

    let nb1 = bsplc12d.nb_poles();
    let nb2 = bsplc22d.nb_poles();
    if nb1 == 0 || nb2 == 0 {
        return None;
    }
    let pp112d = bsplc12d.pole(1)?;
    let pp122d = bsplc12d.pole(nb1)?;
    let pp212d = bsplc22d.pole(1)?;
    let pp222d = bsplc22d.pole(nb2)?;
    get_reversed_parameters_dist(
        pp112d.distance(&pp212d),
        pp122d.distance(&pp212d),
        pp112d.distance(&pp222d),
        pp222d.distance(&pp122d),
        is_rev1,
        is_rev2,
    );
    if *is_rev1 {
        Curve2d::reverse(&mut bsplc12d);
    }
    if *is_rev2 {
        Curve2d::reverse(&mut bsplc22d);
    }

    // Housing protection (`cxx:651-662`).
    if is_error {
        let pp1 = bsplc12d.d0(bsplc12d.first_parameter());
        let pp2 = bsplc12d.d0(bsplc12d.last_parameter());
        let pp3 = bsplc12d.d0(
            (bsplc12d.first_parameter() + bsplc12d.last_parameter()) * 0.5,
        );
        let leng = pp1.distance(&pp2);
        let is_circle = leng < pp1.distance(&pp3) + PCONFUSION;
        if pp1.distance(&bsplc22d.pole(1)?) < leng && !is_circle {
            return None;
        }
    }

    let nb1 = bsplc12d.nb_poles();
    let pmid = GpPnt2d::new(
        0.5 * (bsplc12d.pole(nb1)?.x() + bsplc22d.pole(1)?.x()),
        0.5 * (bsplc12d.pole(nb1)?.y() + bsplc22d.pole(1)?.y()),
    );
    bsplc12d.set_pole(nb1, &pmid);
    bsplc22d.set_pole(1, &pmid);

    // Lift to 3d on Z-plane, concatenate, project back (`cxx:672-685`).
    let v_pln = GpPln::from_coefficients(0.0, 0.0, 1.0, 0.0).ok()?;
    let pos = v_pln.position();
    let ax2 = GpAx2::new(pos.location(), pos.direction(), *pos.x_direction()).ok()?;
    let bspl1 = to_3d(&ax2, &bsplc12d)?;
    let bspl2 = to_3d(&ax2, &bsplc22d)?;
    let bs1 = bspline_copy(bspl1.as_ref()).ok()?;
    let bs2 = bspline_copy(bspl2.as_ref()).ok()?;
    let mut connect =
        CompCurveToBSplineCurve::from_bspline(bs1, ParameterisationType::TgtThetaOver2);
    if !connect.add(&bs2, PCONFUSION, true, false, 0).ok()? {
        return None;
    }
    let joined = connect.into_curve()?;
    to_2d(&joined, &v_pln)
}
