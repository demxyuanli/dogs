//! Elementary STEP surfaces: plane / cylinder / cone / sphere / torus.

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{Axis2Placement3d, StepGeomHandle};

/// Shared Position + radius fields for cylinder / sphere.
#[derive(Debug, Clone)]
pub struct CylindricalSurface {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub radius: f64,
}

impl CylindricalSurface {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("CYLINDRICAL_SURFACE") {
            return None;
        }
        Some(Self {
            name: rec.args.first().map(|s| parse_str(s)).unwrap_or_default(),
            position: typed
                .get(&parse_ref(rec.args.get(1)?)?)?
                .as_axis2_placement3d()?
                .clone(),
            radius: parse_f64(rec.args.get(2)?).ok()?,
        })
    }
}

/// `StepGeom_ConicalSurface`.
#[derive(Debug, Clone)]
pub struct ConicalSurface {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub radius: f64,
    pub semi_angle: f64,
}

impl ConicalSurface {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("CONICAL_SURFACE") {
            return None;
        }
        Some(Self {
            name: rec.args.first().map(|s| parse_str(s)).unwrap_or_default(),
            position: typed
                .get(&parse_ref(rec.args.get(1)?)?)?
                .as_axis2_placement3d()?
                .clone(),
            radius: parse_f64(rec.args.get(2)?).ok()?,
            semi_angle: parse_f64(rec.args.get(3)?).ok()?,
        })
    }
}

/// `StepGeom_SphericalSurface`.
#[derive(Debug, Clone)]
pub struct SphericalSurface {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub radius: f64,
}

impl SphericalSurface {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("SPHERICAL_SURFACE") {
            return None;
        }
        Some(Self {
            name: rec.args.first().map(|s| parse_str(s)).unwrap_or_default(),
            position: typed
                .get(&parse_ref(rec.args.get(1)?)?)?
                .as_axis2_placement3d()?
                .clone(),
            radius: parse_f64(rec.args.get(2)?).ok()?,
        })
    }
}

/// `StepGeom_ToroidalSurface`.
#[derive(Debug, Clone)]
pub struct ToroidalSurface {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub major_radius: f64,
    pub minor_radius: f64,
}

impl ToroidalSurface {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("TOROIDAL_SURFACE") {
            return None;
        }
        Some(Self {
            name: rec.args.first().map(|s| parse_str(s)).unwrap_or_default(),
            position: typed
                .get(&parse_ref(rec.args.get(1)?)?)?
                .as_axis2_placement3d()?
                .clone(),
            major_radius: parse_f64(rec.args.get(2)?).ok()?,
            minor_radius: parse_f64(rec.args.get(3)?).ok()?,
        })
    }
}

/// `StepGeom_Plane` — Position only.
#[derive(Debug, Clone)]
pub struct Plane {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
}

impl Plane {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("PLANE") {
            return None;
        }
        Some(Self {
            name: rec.args.first().map(|s| parse_str(s)).unwrap_or_default(),
            position: typed
                .get(&parse_ref(rec.args.get(1)?)?)?
                .as_axis2_placement3d()?
                .clone(),
        })
    }
}
