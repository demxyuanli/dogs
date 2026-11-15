//! Typed `StepGeom_*` entity payloads used by `StepToGeom` / ActorRead.
//!
//! Sources under `TKDESTEP/StepGeom`. Decoded from physical-file [`Record`]s
//! during [`crate::step::interface_load`].

mod axis1_placement;
mod axis2_placement3d;
mod bspline_curve;
mod bspline_surface;
mod cartesian_point;
mod cartesian_transformation_operator3d;
mod circle;
mod composite_curve;
mod curve_bounded_surface;
mod curve_replica;
mod direction;
mod elementary_surface;
mod ellipse;
mod handle;
mod line;
mod offset_curve3d;
mod offset_surface;
mod pcurve;
mod surface_curve;
mod surface_replica;
mod swept_surface;
mod trimmed_curve;
mod vector;

pub use axis1_placement::Axis1Placement;
pub use axis2_placement3d::Axis2Placement3d;
pub use bspline_curve::BSplineCurveWithKnots;
pub use bspline_surface::BSplineSurfaceWithKnots;
pub use cartesian_point::CartesianPoint;
pub use cartesian_transformation_operator3d::CartesianTransformationOperator3d;
pub use circle::Circle;
pub use composite_curve::{CompositeCurve, CompositeCurveSegment};
pub use curve_bounded_surface::{
    CurveBoundedSurface, RectangularCompositeSurface, SurfacePatch,
};
pub use curve_replica::CurveReplica;
pub use direction::Direction;
pub use elementary_surface::{
    ConicalSurface, CylindricalSurface, Plane, SphericalSurface, ToroidalSurface,
};
pub use ellipse::Ellipse;
pub use handle::{StepGeomHandle, StepRecordRef};
pub use line::Line;
pub use offset_curve3d::OffsetCurve3d;
pub use offset_surface::OffsetSurface;
pub use pcurve::Pcurve;
pub use surface_curve::SurfaceCurve;
pub use surface_replica::SurfaceReplica;
pub use swept_surface::{SurfaceOfLinearExtrusion, SurfaceOfRevolution};
pub use trimmed_curve::{TrimmedCurve, TrimmingPreference, TrimmingSelectSide};
pub use vector::Vector;

use std::collections::HashMap;
use std::sync::Arc;

use super::transfer::Record;

/// Build typed handles for placement / transform / curve / surface entities.
///
/// Leaf types (`CARTESIAN_POINT`, `DIRECTION`) are materialised first; composite
/// types resolve `#N` refs against that map. Non-geom entities stay as
/// [`StepRecordRef`].
pub fn decode_step_geom_handles(
    records: &HashMap<usize, Record>,
) -> HashMap<usize, Arc<StepGeomHandle>> {
    let mut out: HashMap<usize, Arc<StepGeomHandle>> = HashMap::new();

    for (&id, rec) in records {
        let ty = rec.type_name.to_ascii_uppercase();
        if ty == "CARTESIAN_POINT" {
            if let Some(p) = CartesianPoint::from_record(rec) {
                out.insert(id, Arc::new(StepGeomHandle::CartesianPoint(Arc::new(p))));
            }
        } else if ty == "DIRECTION" {
            if let Some(d) = Direction::from_record(rec) {
                out.insert(id, Arc::new(StepGeomHandle::Direction(Arc::new(d))));
            }
        }
    }

    for (&id, rec) in records {
        let ty = rec.type_name.to_ascii_uppercase();
        if ty == "VECTOR" {
            if let Some(v) = Vector::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Vector(Arc::new(v))));
            }
        } else if ty == "AXIS1_PLACEMENT" {
            if let Some(a) = Axis1Placement::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Axis1Placement(Arc::new(a))));
            }
        } else if ty == "AXIS2_PLACEMENT_3D" {
            if let Some(a) = Axis2Placement3d::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Axis2Placement3d(Arc::new(a))));
            }
        } else if ty.contains("CARTESIAN_TRANSFORMATION_OPERATOR") {
            if let Some(t) = CartesianTransformationOperator3d::from_record(rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::CartesianTransformationOperator3d(Arc::new(
                        t,
                    ))),
                );
            }
        }
    }

    // Curves / elementary surfaces need Axis2Placement3d already present.
    for (&id, rec) in records {
        if out.contains_key(&id) {
            continue;
        }
        let ty = rec.type_name.to_ascii_uppercase();
        if ty == "LINE" {
            if let Some(l) = Line::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Line(Arc::new(l))));
            }
        } else if ty == "CIRCLE" {
            if let Some(c) = Circle::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Circle(Arc::new(c))));
            }
        } else if ty == "ELLIPSE" {
            if let Some(e) = Ellipse::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Ellipse(Arc::new(e))));
            }
        } else if ty == "PLANE" {
            if let Some(p) = Plane::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Plane(Arc::new(p))));
            }
        } else if ty == "CYLINDRICAL_SURFACE" {
            if let Some(s) = CylindricalSurface::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::CylindricalSurface(Arc::new(s))));
            }
        } else if ty == "CONICAL_SURFACE" {
            if let Some(s) = ConicalSurface::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::ConicalSurface(Arc::new(s))));
            }
        } else if ty == "SPHERICAL_SURFACE" {
            if let Some(s) = SphericalSurface::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::SphericalSurface(Arc::new(s))));
            }
        } else if ty == "TOROIDAL_SURFACE" {
            if let Some(s) = ToroidalSurface::from_record(rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::ToroidalSurface(Arc::new(s))));
            }
        } else if ty == "B_SPLINE_CURVE_WITH_KNOTS"
            || ty == "BEZIER_CURVE"
            || ty == "UNIFORM_CURVE"
            || ty == "QUASI_UNIFORM_CURVE"
            || ty.contains("B_SPLINE_CURVE_WITH_KNOTS")
        {
            if let Some(c) = BSplineCurveWithKnots::from_record(rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::BSplineCurveWithKnots(Arc::new(c))),
                );
            }
        } else if ty.contains("B_SPLINE_SURFACE_WITH_KNOTS") {
            if let Some(s) = BSplineSurfaceWithKnots::from_record(rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::BSplineSurfaceWithKnots(Arc::new(s))),
                );
            }
        }
    }

    // Nested curve / surface wrappers (basis already typed above).
    for (&id, rec) in records {
        if out.contains_key(&id) {
            continue;
        }
        let ty = rec.type_name.to_ascii_uppercase();
        if ty == "TRIMMED_CURVE" {
            if let Some(c) = TrimmedCurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::TrimmedCurve(Arc::new(c))));
            }
        } else if ty == "CURVE_REPLICA" {
            if let Some(c) = CurveReplica::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::CurveReplica(Arc::new(c))));
            }
        } else if ty == "OFFSET_CURVE_3D" {
            if let Some(c) = OffsetCurve3d::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::OffsetCurve3d(Arc::new(c))));
            }
        } else if ty == "SURFACE_CURVE" || ty == "SEAM_CURVE" {
            if let Some(c) = SurfaceCurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::SurfaceCurve(Arc::new(c))));
            }
        } else if ty == "PCURVE" {
            if let Some(c) = Pcurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Pcurve(Arc::new(c))));
            }
        } else if ty == "COMPOSITE_CURVE" || ty == "BOUNDARY_CURVE" {
            if let Some(c) = CompositeCurve::from_record(id, rec, &out, records) {
                out.insert(id, Arc::new(StepGeomHandle::CompositeCurve(Arc::new(c))));
            }
        } else if ty == "SURFACE_OF_LINEAR_EXTRUSION" {
            if let Some(s) = SurfaceOfLinearExtrusion::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::SurfaceOfLinearExtrusion(Arc::new(s))),
                );
            }
        } else if ty == "SURFACE_OF_REVOLUTION" {
            if let Some(s) = SurfaceOfRevolution::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::SurfaceOfRevolution(Arc::new(s))),
                );
            }
        } else if ty == "OFFSET_SURFACE" {
            if let Some(s) = OffsetSurface::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::OffsetSurface(Arc::new(s))));
            }
        } else if ty == "SURFACE_REPLICA" {
            if let Some(s) = SurfaceReplica::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::SurfaceReplica(Arc::new(s))));
            }
        } else if ty == "CURVE_BOUNDED_SURFACE" {
            if let Some(s) = CurveBoundedSurface::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::CurveBoundedSurface(Arc::new(s))),
                );
            }
        } else if ty == "RECTANGULAR_COMPOSITE_SURFACE" {
            if let Some(s) = RectangularCompositeSurface::from_record(id, rec, &out, records) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::RectangularCompositeSurface(Arc::new(s))),
                );
            }
        }
    }

    // Second wrapper pass: nested Trimmed/Replica whose basis was itself a
    // wrapper decoded in the previous loop.
    for (&id, rec) in records {
        let ty = rec.type_name.to_ascii_uppercase();
        let needs = matches!(
            ty.as_str(),
            "TRIMMED_CURVE"
                | "CURVE_REPLICA"
                | "OFFSET_CURVE_3D"
                | "SURFACE_CURVE"
                | "SEAM_CURVE"
                | "PCURVE"
                | "COMPOSITE_CURVE"
                | "BOUNDARY_CURVE"
                | "SURFACE_OF_LINEAR_EXTRUSION"
                | "SURFACE_OF_REVOLUTION"
                | "OFFSET_SURFACE"
                | "SURFACE_REPLICA"
                | "CURVE_BOUNDED_SURFACE"
                | "RECTANGULAR_COMPOSITE_SURFACE"
        );
        if !needs {
            continue;
        }
        if matches!(out.get(&id).map(|h| h.as_ref()), Some(StepGeomHandle::Record(_)) | None) {
            // fall through to re-decode
        } else {
            continue;
        }
        if ty == "TRIMMED_CURVE" {
            if let Some(c) = TrimmedCurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::TrimmedCurve(Arc::new(c))));
            }
        } else if ty == "CURVE_REPLICA" {
            if let Some(c) = CurveReplica::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::CurveReplica(Arc::new(c))));
            }
        } else if ty == "OFFSET_CURVE_3D" {
            if let Some(c) = OffsetCurve3d::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::OffsetCurve3d(Arc::new(c))));
            }
        } else if ty == "SURFACE_CURVE" || ty == "SEAM_CURVE" {
            if let Some(c) = SurfaceCurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::SurfaceCurve(Arc::new(c))));
            }
        } else if ty == "PCURVE" {
            if let Some(c) = Pcurve::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::Pcurve(Arc::new(c))));
            }
        } else if ty == "COMPOSITE_CURVE" || ty == "BOUNDARY_CURVE" {
            if let Some(c) = CompositeCurve::from_record(id, rec, &out, records) {
                out.insert(id, Arc::new(StepGeomHandle::CompositeCurve(Arc::new(c))));
            }
        } else if ty == "SURFACE_OF_LINEAR_EXTRUSION" {
            if let Some(s) = SurfaceOfLinearExtrusion::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::SurfaceOfLinearExtrusion(Arc::new(s))),
                );
            }
        } else if ty == "SURFACE_OF_REVOLUTION" {
            if let Some(s) = SurfaceOfRevolution::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::SurfaceOfRevolution(Arc::new(s))),
                );
            }
        } else if ty == "OFFSET_SURFACE" {
            if let Some(s) = OffsetSurface::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::OffsetSurface(Arc::new(s))));
            }
        } else if ty == "SURFACE_REPLICA" {
            if let Some(s) = SurfaceReplica::from_record(id, rec, &out) {
                out.insert(id, Arc::new(StepGeomHandle::SurfaceReplica(Arc::new(s))));
            }
        } else if ty == "CURVE_BOUNDED_SURFACE" {
            if let Some(s) = CurveBoundedSurface::from_record(id, rec, &out) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::CurveBoundedSurface(Arc::new(s))),
                );
            }
        } else if ty == "RECTANGULAR_COMPOSITE_SURFACE" {
            if let Some(s) = RectangularCompositeSurface::from_record(id, rec, &out, records) {
                out.insert(
                    id,
                    Arc::new(StepGeomHandle::RectangularCompositeSurface(Arc::new(s))),
                );
            }
        }
    }

    for (&id, rec) in records {
        if out.contains_key(&id) {
            continue;
        }
        out.insert(
            id,
            Arc::new(StepGeomHandle::Record(StepRecordRef {
                file_id: id,
                type_name: rec.type_name.clone(),
            })),
        );
    }

    out
}
