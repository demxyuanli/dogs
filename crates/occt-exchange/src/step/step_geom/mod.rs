//! Typed `StepGeom_*` entity payloads used by `StepToGeom` / ActorRead.
//!
//! Sources under `TKDESTEP/StepGeom`. Decoded from physical-file [`Record`]s
//! during [`crate::step::interface_load`].

mod axis1_placement;
mod axis2_placement3d;
mod cartesian_point;
mod cartesian_transformation_operator3d;
mod direction;
mod handle;
mod vector;

pub use axis1_placement::Axis1Placement;
pub use axis2_placement3d::Axis2Placement3d;
pub use cartesian_point::CartesianPoint;
pub use cartesian_transformation_operator3d::CartesianTransformationOperator3d;
pub use direction::Direction;
pub use handle::{StepGeomHandle, StepRecordRef};
pub use vector::Vector;

use std::collections::HashMap;
use std::sync::Arc;

use super::transfer::Record;

/// Build typed handles for placement / transform entities from the record table.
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
