//! Typed `StepToGeom::MakeCurve` / `MakeConic` / `MakeBoundedCurve` dispatch
//! (`StepToGeom.cxx:1253-1394`, `274-465`).

use std::sync::Arc;

use occt_geom::{Curve, GeomBSplineCurve, GeomCircle, GeomEllipse, GeomLine};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{BSplineCurveWithKnots, Circle, Ellipse, StepGeomHandle};

use super::bspline_curve::make_bspline_curve;
use super::circle::make_circle;
use super::ellipse::make_ellipse;
use super::line::{make_line, Line};

/// Typed curve input for `MakeCurve` (ActorRead / GeometricSet arms).
#[derive(Debug, Clone)]
pub enum CurveInput {
    Line(Line),
    Circle(Circle),
    Ellipse(Ellipse),
    BSpline(BSplineCurveWithKnots),
}

impl CurveInput {
    /// Build from a decoded [`StepGeomHandle`].
    pub fn from_handle(h: &StepGeomHandle) -> Option<Self> {
        match h {
            StepGeomHandle::Circle(c) => Some(Self::Circle((**c).clone())),
            StepGeomHandle::Ellipse(e) => Some(Self::Ellipse((**e).clone())),
            StepGeomHandle::BSplineCurveWithKnots(c) => Some(Self::BSpline((**c).clone())),
            _ => None,
        }
    }
}

/// `StepToGeom::MakeConic` (`cxx:1253-1273`) — circle / ellipse arms.
pub fn make_conic(sc: &CurveInput, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    match sc {
        CurveInput::Circle(c) => make_circle(c, factors).map(|c| Arc::new(c) as Arc<dyn Curve>),
        CurveInput::Ellipse(e) => make_ellipse(e, factors).map(|c| Arc::new(c) as Arc<dyn Curve>),
        _ => None,
    }
}

/// `StepToGeom::MakeBoundedCurve` BSpline / Bezier / Uniform / QuasiUniform arms
/// (`cxx:274-458`) once synthesised into [`BSplineCurveWithKnots`].
pub fn make_bounded_curve(
    sc: &BSplineCurveWithKnots,
    factors: &StepDataFactors,
) -> Option<GeomBSplineCurve> {
    make_bspline_curve(sc, factors)
}

/// `StepToGeom::MakeCurve` (`cxx:1328-1394`) typed dispatch.
///
/// TrimmedCurve / CurveReplica / OffsetCurve3d / SurfaceCurve remain on the
/// Resolver record path (need nested entity graph); this arm covers Line /
/// Conic / BoundedCurve BSpline families ActorRead GeometricSet needs.
pub fn make_curve(sc: &CurveInput, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    match sc {
        CurveInput::Line(l) => {
            let lin = make_line(l, factors)?;
            Some(Arc::new(GeomLine::new(lin)) as Arc<dyn Curve>)
        }
        CurveInput::Circle(_) | CurveInput::Ellipse(_) => make_conic(sc, factors),
        CurveInput::BSpline(b) => {
            make_bounded_curve(b, factors).map(|c| Arc::new(c) as Arc<dyn Curve>)
        }
    }
}

/// Convenience: `MakeCircle` as `Arc<dyn Curve>`.
pub fn make_circle_curve(sc: &Circle, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    make_circle(sc, factors).map(|c| Arc::new(c) as Arc<dyn Curve>)
}

/// Convenience: `MakeEllipse` as `Arc<dyn Curve>`.
pub fn make_ellipse_curve(sc: &Ellipse, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    make_ellipse(sc, factors).map(|c| Arc::new(c) as Arc<dyn Curve>)
}
