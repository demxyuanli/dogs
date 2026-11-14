//! `GeomLib::GTransform` for 2D curves (`GeomLib.cxx:683-838`).
//!
//! Used by `BRepTools_TrsfModification::NewCurve2d` when
//! `ParametricTransformation` yields a non-identity `gp_GTrsf2d`.

use std::sync::Arc;

use occt_core::gp::{GpDir2d, GpGTrsf2d, GpPnt2d, GpVec2d, TrsfForm};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};
use occt_geom2d::line::Geom2dLine;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

/// `GeomLib::GTransform(Curve, GTrsf)` (`GeomLib.cxx:683-838`).
///
/// Returns `None` where OCCT returns a null handle (unsupported types under
/// `Form == Other`).
pub fn g_transform_2d(
    curve: &Arc<dyn Curve2d>,
    gtrsf: &GpGTrsf2d,
) -> Option<Arc<dyn Curve2d>> {
    if gtrsf.form() != TrsfForm::Other {
        // `cxx:688-695`: actually a Trsf — geometry type preserved.
        let t = gtrsf.trsf2d().ok()?;
        return Some(Arc::from(curve.transformed(&t)));
    }

    if let Some(basis) = curve.trimmed_basis() {
        return g_transform_trimmed(curve, basis, gtrsf);
    }
    if curve.gp_lin2d().is_some() {
        return Some(Arc::new(g_transform_line(curve.as_ref(), gtrsf)?));
    }
    if curve.poles2d().is_some() {
        return g_transform_poles(curve, gtrsf);
    }
    // Circle / Ellipse (`cxx:816-823`): convert then poles GTransform.
    if curve.gp_circ2d().is_some() || curve.gp_elips2d().is_some() {
        return g_transform_via_bspline(curve, gtrsf);
    }
    // Parabola / Hyperbola / Offset (`cxx:825-832`): OCCT intentional null.
    None
}

/// `Geom2dConvert::CurveToBSplineCurve` then recursive `GTransform` poles path
/// (`cxx:759-760`, `:822-823`).
fn g_transform_via_bspline(
    curve: &Arc<dyn Curve2d>,
    gtrsf: &GpGTrsf2d,
) -> Option<Arc<dyn Curve2d>> {
    let bs = curve_to_bspline_curve_bspl(curve.as_ref(), DEFAULT_PARAMETERISATION)?;
    let bs: Arc<dyn Curve2d> = Arc::new(bs);
    g_transform_2d(&bs, gtrsf)
}

fn g_transform_line(curve: &dyn Curve2d, gtrsf: &GpGTrsf2d) -> Option<Geom2dLine> {
    // `cxx:771-783`.
    let lin = curve.gp_lin2d()?;
    let mut p_xy = *lin.location().xy();
    let mut pp_xy = *curve.d0(10.0).xy();
    gtrsf.transforms_xy(&mut p_xy);
    gtrsf.transforms_xy(&mut pp_xy);
    let p = GpPnt2d::from_xy(p_xy);
    let pp = GpPnt2d::from_xy(pp_xy);
    let dir = GpDir2d::from_vec2d(&GpVec2d::new(pp.x() - p.x(), pp.y() - p.y())).ok()?;
    Some(Geom2dLine::from_pnt_dir(p, dir))
}

fn g_transform_poles(
    curve: &Arc<dyn Curve2d>,
    gtrsf: &GpGTrsf2d,
) -> Option<Arc<dyn Curve2d>> {
    // `cxx:785-814`: Bezier / BSpline poles.
    let mut copy: Box<dyn Curve2d> = curve.clone_dyn();
    let mut poles = copy.poles2d()?;
    for p in &mut poles {
        let mut xy = *p.xy();
        gtrsf.transforms_xy(&mut xy);
        *p = GpPnt2d::from_xy(xy);
    }
    copy.set_poles2d(&poles);
    Some(Arc::from(copy))
}

fn g_transform_trimmed(
    curve: &Arc<dyn Curve2d>,
    basis: &dyn Curve2d,
    gtrsf: &GpGTrsf2d,
) -> Option<Arc<dyn Curve2d>> {
    let basis_arc = Arc::from(basis.clone_dyn());
    if basis.poles2d().is_some() {
        // `cxx:715-727`: parameterization preserved.
        let u1 = curve.first_parameter();
        let u2 = curve.last_parameter();
        let transformed = g_transform_2d(&basis_arc, gtrsf)?;
        return Some(Arc::new(Geom2dTrimmedCurve::new(transformed, u1, u2)));
    }
    if basis.gp_lin2d().is_some() {
        // `cxx:729-748`: recompute trim via transformed endpoints.
        let line = g_transform_2d(&basis_arc, gtrsf)?;
        let lin = line.gp_lin2d()?;
        let mut xy1 = *curve.d0(curve.first_parameter()).xy();
        let mut xy2 = *curve.d0(curve.last_parameter()).xy();
        gtrsf.transforms_xy(&mut xy1);
        gtrsf.transforms_xy(&mut xy2);
        let p1 = GpPnt2d::from_xy(xy1);
        let p2 = GpPnt2d::from_xy(xy2);
        // `ElCLib::Parameter(Lin, P)` = `(P - Loc) . Dir`.
        let loc = lin.location();
        let dir = lin.direction();
        let u1 = (p1.x() - loc.x()) * dir.x + (p1.y() - loc.y()) * dir.y;
        let u2 = (p2.x() - loc.x()) * dir.x + (p2.y() - loc.y()) * dir.y;
        return Some(Arc::new(Geom2dTrimmedCurve::new(line, u1, u2)));
    }
    // Conics under trim (`cxx:750-760`): `CurveToBSplineCurve(C)` then GTransform.
    if basis.gp_circ2d().is_some()
        || basis.gp_elips2d().is_some()
        || basis.gp_parab2d().is_some()
        || basis.gp_hypr2d().is_some()
    {
        return g_transform_via_bspline(curve, gtrsf);
    }
    // Offset under trim (`cxx:762-768`): OCCT intentional null.
    None
}
