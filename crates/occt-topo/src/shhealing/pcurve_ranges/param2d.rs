use super::*;

/// `ShapeAnalysis_Curve::IsPeriodic(const Handle(Geom2d_Curve)&)`
/// (`ShapeAnalysis_Curve.cxx:1471-1489`): a trimmed or offset curve answers for
/// its basis; every other type keeps its own `IsPeriodic()`.
pub(crate) fn shape_analysis_is_periodic(c: &dyn Curve2d) -> bool {
    if let Some(b) = c.trimmed_basis() {
        return shape_analysis_is_periodic(b);
    }
    if let Some(b) = c.offset_basis() {
        return shape_analysis_is_periodic(b);
    }
    c.is_periodic()
}

/// `Geom2d_Curve::IsClosed` per concrete type: `Geom2d_Circle` and
/// `Geom2d_Ellipse` return true unconditionally (`Geom2d_Circle.hxx`,
/// `Geom2d_Ellipse.hxx`); `Geom2d_TrimmedCurve` / `Geom2d_OffsetCurve` forward
/// to the basis (`Geom2d_TrimmedCurve.cxx`, `Geom2d_OffsetCurve.cxx`); every
/// other type keeps the base `Standard_False`. This is the attribute the
/// `cxx:636` arm tests - deliberately not an endpoint-distance test, which on a
/// `Geom2d_Circle` with its natural `(0, 2*pi)` range would answer the same but
/// on the infinite-range circles and lines of a STEP p-curve would not.
pub(crate) fn curve2d_is_closed(c: &dyn Curve2d) -> bool {
    if let Some(b) = c.trimmed_basis() {
        return curve2d_is_closed(b);
    }
    if let Some(b) = c.offset_basis() {
        return curve2d_is_closed(b);
    }
    c.is_geom2d_circle() || c.is_geom2d_ellipse()
}

/// `ShapeFix_EdgeProjAux::UpdateParam2d` (`cxx:619-685`). Returns `true` for
/// the final arm, which reverses the shared pcurve in place (`cxx:679-682`);
/// the caller applies the reverse.
pub(crate) fn update_param2d(c: &dyn Curve2d, first: &mut f64, last: &mut f64) -> bool {
    if *first < *last {
        return false;
    }
    let cf = c.first_parameter();
    let cl = c.last_parameter();
    let preci2d = PCONFUSION;
    // `cxx:632-635`.
    if shape_analysis_is_periodic(c) {
        crate::geom_bnd_lib_elclib2d::adjust_periodic(cf, cl, preci2d, first, last);
        return false;
    }
    // `cxx:636-656`: the two adjustments sit on one `else if` chain; a window
    // that touches neither end returns without a reverse.
    if curve2d_is_closed(c) {
        if (*first - cl).abs() <= preci2d {
            *first = cf;
        } else if (*last - cf).abs() <= preci2d {
            *last = cl;
        }
        return false;
    }
    // `cxx:658-671`: a `Geom2d_BSplineCurve` whose own start/end points
    // coincide within `PConfusion` gets the same adjustments, never a reverse.
    if c.is_bspline2d() {
        if c.d0(cf).distance(&c.d0(cl)) <= preci2d {
            if (*first - cl).abs() <= preci2d {
                *first = cf;
            } else if (*last - cf).abs() <= preci2d {
                *last = cl;
            }
        }
        return false;
    }
    // `cxx:672-684`: every other type is reversed in place.
    let tmp1 = *first;
    let tmp2 = *last;
    *first = c.reversed_parameter(tmp1);
    *last = c.reversed_parameter(tmp2);
    true
}
