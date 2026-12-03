//! Typed `StepToGeom::MakeCurve` / `MakeConic` / `MakeBoundedCurve` dispatch
//! (`StepToGeom.cxx:1253-1394`, `274-465`).

use std::sync::Arc;

use occt_geom::{Curve, GeomBSplineCurve, GeomCircle, GeomEllipse, GeomLine, GeomOffsetCurve};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    BSplineCurveWithKnots, Circle, CurveReplica, Ellipse, OffsetCurve3d, StepGeomHandle,
    SurfaceCurve, TrimmedCurve,
};

use super::bspline_curve::make_bspline_curve;
use super::circle::make_circle;
use super::direction::make_direction;
use super::ellipse::make_ellipse;
use super::line::{make_line, Line};
use super::transformation3d::make_transformation3d;
use super::trimmed_curve::make_trimmed_curve;

/// Typed curve input for `MakeCurve` (ActorRead / GeometricSet arms).
#[derive(Debug, Clone)]
pub enum CurveInput {
    Line(Line),
    Circle(Circle),
    Ellipse(Ellipse),
    BSpline(BSplineCurveWithKnots),
    Trimmed(TrimmedCurve),
    Replica(CurveReplica),
    Offset3d(OffsetCurve3d),
    SurfaceCurve(SurfaceCurve),
}

impl CurveInput {
    /// Build from a decoded [`StepGeomHandle`].
    pub fn from_handle(h: &StepGeomHandle) -> Option<Self> {
        match h {
            StepGeomHandle::Line(l) => Some(Self::Line(Line {
                pnt: (*l.pnt).clone(),
                dir: (*l.dir).clone(),
            })),
            StepGeomHandle::Circle(c) => Some(Self::Circle((**c).clone())),
            StepGeomHandle::Ellipse(e) => Some(Self::Ellipse((**e).clone())),
            StepGeomHandle::BSplineCurveWithKnots(c) => Some(Self::BSpline((**c).clone())),
            StepGeomHandle::TrimmedCurve(c) => Some(Self::Trimmed((**c).clone())),
            StepGeomHandle::CurveReplica(c) => Some(Self::Replica((**c).clone())),
            StepGeomHandle::OffsetCurve3d(c) => Some(Self::Offset3d((**c).clone())),
            StepGeomHandle::SurfaceCurve(c) => Some(Self::SurfaceCurve((**c).clone())),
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
        CurveInput::Trimmed(t) => make_trimmed_curve(t, factors),
        CurveInput::Replica(r) => make_curve_replica(r, factors),
        CurveInput::Offset3d(o) => make_offset_curve3d(o, factors),
        CurveInput::SurfaceCurve(s) => make_surface_curve(s, factors),
    }
}

/// CurveReplica arm (`cxx:1351-1371`).
fn make_curve_replica(cr: &CurveReplica, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    // `!T.IsNull() && PC != SC` (`cxx:1358`).
    if cr.parent_curve.file_id() == Some(cr.entity_id) {
        return None;
    }
    let parent_input = CurveInput::from_handle(&cr.parent_curve)?;
    let mut c1 = make_curve(&parent_input, factors)?;
    let mut t1 = occt_core::gp::GpTrsf::identity();
    if !make_transformation3d(&cr.transformation, &mut t1, factors) {
        return None;
    }
    c1 = Arc::from(c1.transformed(&t1));
    Some(c1)
}

/// OffsetCurve3d arm (`cxx:1372-1387`) — distance is negated per cxx:1384.
fn make_offset_curve3d(oc: &OffsetCurve3d, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    if oc.basis_curve.file_id() == Some(oc.entity_id) {
        return None;
    }
    let basis_input = CurveInput::from_handle(&oc.basis_curve)?;
    let c1 = make_curve(&basis_input, factors)?;
    let rd = make_direction(&oc.ref_direction)?;
    // `StepToGeom::MakeOffsetCurve` (`StepToGeom.cxx:1383-1384`) constructs
    // through `SetBasisCurve`, so the C0 test applies.
    Some(
        Arc::new(GeomOffsetCurve::try_new(c1, -oc.distance, rd, false).ok()?)
            as Arc<dyn Curve>,
    )
}

/// SurfaceCurve arm (`cxx:1389-1392`): forward to Curve3d.
fn make_surface_curve(sc: &SurfaceCurve, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    let c3d = CurveInput::from_handle(&sc.curve_3d)?;
    make_curve(&c3d, factors)
}

/// Convenience: `MakeCircle` as `Arc<dyn Curve>`.
pub fn make_circle_curve(sc: &Circle, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    make_circle(sc, factors).map(|c| Arc::new(c) as Arc<dyn Curve>)
}

/// Convenience: `MakeEllipse` as `Arc<dyn Curve>`.
pub fn make_ellipse_curve(sc: &Ellipse, factors: &StepDataFactors) -> Option<Arc<dyn Curve>> {
    make_ellipse(sc, factors).map(|c| Arc::new(c) as Arc<dyn Curve>)
}
