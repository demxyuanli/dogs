use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::toploc::TopLocLocation;
use occt_geom::{Curve, Surface};

use crate::shape::{Edge, Face, Vertex};
use crate::tgeometry::GeometryRegistry;

use super::BRepTool;

impl BRepTool {
    /// World-coordinate vertex point: the registered local point transformed
    /// by the shape's accumulated `location` (`TopoDS_Shape::Location`).
    pub fn vertex_point_world(v: &Vertex) -> GpPnt {
        let t = v.0.location().transformation();
        Self::vertex_point(v).transformed(&t)
    }

    /// World-coordinate edge curve: `BRep_Tool::Curve(E, First, Last)`
    /// (`cxx:239-253`) — transform by absolute `L` from
    /// `Curve(E, L, First, Last)` when `L` is not identity.
    pub fn edge_curve_world(e: &Edge) -> Option<Arc<dyn Curve>> {
        let (c, loc) = Self::edge_curve_with_location(e)?;
        if loc.is_identity() {
            Some(c)
        } else {
            Some(Arc::from(c.transformed(&loc.transformation())))
        }
    }

    /// World-coordinate edge curve as `BRepAdaptor_Curve(E)` evaluates it
    /// (`BRepAdaptor_Curve.cxx`: `myCurve` from `BRep_Tool::Curve(E, L)` when
    /// the edge has a `BRep_Curve3D`, otherwise the pcurve adaptor, with
    /// `myTrsf = L`). `edge_curve_world` cannot serve here: it answers `None`
    /// on a pcurve-only edge (`curve3d_null`), which the adaptor still
    /// evaluates.
    pub fn edge_curve_adaptor_world(e: &Edge) -> Option<Arc<dyn Curve>> {
        let geom = GeometryRegistry::global().edge_geom(&e.0)?;
        let loc = if geom.curve3d_null {
            // Pcurve-only: adaptor uses the face/edge placement already baked
            // into `geom.curve`; keep the historical edge-location transform.
            e.0.location().clone()
        } else {
            GeometryRegistry::global()
                .edge_curve_with_location(&e.0)
                .map(|(_, l)| l)
                .unwrap_or_else(TopLocLocation::identity)
        };
        if loc.is_identity() {
            return Some(geom.curve);
        }
        Some(Arc::from(geom.curve.transformed(&loc.transformation())))
    }

    /// `BRep_Tool::Surface(F, L)`'s `L` (`BRep_Tool.cxx:113`):
    /// `F.Location() * TF->Location()`. This is the `myTrsf` a
    /// `BRepAdaptor_Surface(F)` carries, so a site that replicates the
    /// adaptor's lazy transform must compose both parts; `f.0.location()` alone
    /// omits `TF->Location()`, which the ASCII BREP reader sets from its
    /// location table (`brep_tools_shape_set/read_geometry.rs:435`).
    pub fn face_absolute_location(f: &Face) -> TopLocLocation {
        f.0.location()
            .multiplied(&GeometryRegistry::global().face_surface_location(&f.0))
    }

    /// World-coordinate face surface: local surface transformed by
    /// `F.Location() * TF->Location()` (`BRep_Tool.cxx:123-133`).
    pub fn face_surface_world(f: &Face) -> Option<Arc<dyn Surface>> {
        let abs = Self::face_absolute_location(f);
        let t = abs.transformation();
        Self::face_surface(f).map(|s| {
            if abs.is_identity() {
                s
            } else {
                Arc::from(s.transformed(&t))
            }
        })
    }

    /// World-coordinate face UV bounds (from the transformed surface).
    pub fn uv_bounds_world(f: &Face) -> (f64, f64, f64, f64) {
        match Self::face_surface_world(f) {
            Some(s) => {
                let (u1, u2) = s.u_range();
                let (v1, v2) = s.v_range();
                (u1, u2, v1, v2)
            }
            None => (f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY),
        }
    }
}
