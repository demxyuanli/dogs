//! Discriminated DimTol / ShapeAspect / GISU entity for GDT Shareds walks.

use crate::step::ap242::GeometricItemSpecificUsage;
use crate::step::repr_aspect::ShapeAspect;

use super::datum::{
    Datum, DatumFeature, DatumReference, DatumReferenceCompartment, DatumSystem, DatumTarget,
};
use super::geom_tol::GeometricTolerance;
use super::zone::{ToleranceZone, ToleranceZoneDefinition, ToleranceZoneForm};

/// Unified entity for `GdtEntityIndex::entities`.
#[derive(Debug, Clone)]
pub enum DimTolEntity {
    ShapeAspect(ShapeAspect),
    Gisu(GeometricItemSpecificUsage),
    Dmia(GeometricItemSpecificUsage),
    Datum(Datum),
    DatumFeature(DatumFeature),
    DatumTarget(DatumTarget),
    PlacedDatumTargetFeature(DatumTarget),
    DatumReference(DatumReference),
    DatumSystem(DatumSystem),
    DatumReferenceCompartment(DatumReferenceCompartment),
    GeometricTolerance(GeometricTolerance),
    GeometricToleranceWithDatumReference(GeometricTolerance),
    GeometricToleranceWithModifiers(GeometricTolerance),
    GeomTolSubtype {
        type_name: String,
        tol: GeometricTolerance,
    },
    GeomTolWithDatRefSubtype {
        type_name: String,
        tol: GeometricTolerance,
    },
    ToleranceZone(ToleranceZone),
    ToleranceZoneDefinition(ToleranceZoneDefinition),
    ToleranceZoneForm(ToleranceZoneForm),
}

impl DimTolEntity {
    pub fn as_geometric_tolerance(&self) -> Option<&GeometricTolerance> {
        match self {
            Self::GeometricTolerance(t)
            | Self::GeometricToleranceWithDatumReference(t)
            | Self::GeometricToleranceWithModifiers(t)
            | Self::GeomTolSubtype { tol: t, .. }
            | Self::GeomTolWithDatRefSubtype { tol: t, .. } => Some(t),
            _ => None,
        }
    }

    pub fn as_datum(&self) -> Option<&Datum> {
        match self {
            Self::Datum(d) => Some(d),
            _ => None,
        }
    }
}
