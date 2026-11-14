//! `BRepGraph_Tool` — query helpers over Storage / BRepGraph.
//!
//! Source: `ModelingData/TKBRep/BRepGraph/BRepGraph_Tool.{hxx,cxx}`.
//!
//! Degenerated / Range / SameParameter / SameRange / IsClosed / NbFaces(edge)
//! reuse [`super::derived_state`]. `CurveAdaptor` returns
//! [`GeomAdaptorTransformedCurve`].

pub mod coedge;
pub mod edge;
pub mod face;
mod lookup;
pub mod shell;
pub mod vertex;
pub mod wire;

use occt_core::gp::GpTrsf;
use occt_core::toploc::TopLocLocation;
use occt_geom::{GeomAdaptorTransformedCurve, GeomAdaptorTransformedSurface, Surface};
use occt_geom::curve_on_surface::CurveOnSurface;
use std::sync::Arc;

use crate::abs::Orientation;

use super::{CoEdgeId, FaceId, ShellId, VertexId, WireId};

// OCCT-style nested namespaces: `tool::CoEdge::*` via module rename.
#[allow(non_snake_case)]
pub use coedge as CoEdge;
#[allow(non_snake_case)]
pub use edge as Edge;
#[allow(non_snake_case)]
pub use face as Face;
#[allow(non_snake_case)]
pub use shell as Shell;
#[allow(non_snake_case)]
pub use vertex as Vertex;
#[allow(non_snake_case)]
pub use wire as Wire;

/// `BRepGraphInc::Instance<TypedIdT>` (`BRepGraphInc_Instance.hxx:46-54`).
#[derive(Clone, Debug)]
pub struct Instance<Id> {
    pub def_id: Id,
    pub location: TopLocLocation,
    pub orientation: Orientation,
}

impl<Id: Default> Default for Instance<Id> {
    fn default() -> Self {
        Self {
            def_id: Id::default(),
            location: TopLocLocation::identity(),
            orientation: Orientation::Forward,
        }
    }
}

impl<Id> Instance<Id> {
    pub fn new(def_id: Id, location: TopLocLocation, orientation: Orientation) -> Self {
        Self {
            def_id,
            location,
            orientation,
        }
    }
}

impl Instance<VertexId> {
    pub fn is_valid(&self) -> bool {
        self.def_id.is_valid()
    }
}

impl Instance<CoEdgeId> {
    pub fn is_valid(&self) -> bool {
        self.def_id.is_valid()
    }
}

impl Instance<FaceId> {
    pub fn is_valid(&self) -> bool {
        self.def_id.is_valid()
    }
}

impl Instance<WireId> {
    pub fn is_valid(&self) -> bool {
        self.def_id.is_valid()
    }
}

impl Instance<ShellId> {
    pub fn is_valid(&self) -> bool {
        self.def_id.is_valid()
    }
}

/// `BRepGraph_Tool::VertexUsage` (`hxx:50`).
pub type VertexUsage = Instance<VertexId>;
/// `BRepGraph_Tool::CoEdgeUsage` (`hxx:51`).
pub type CoEdgeUsage = Instance<CoEdgeId>;
/// `BRepGraph_Tool::FaceUsage` (`hxx:52`).
pub type FaceUsage = Instance<FaceId>;
/// `BRepGraph_Tool::WireUsage` (`hxx:53`).
pub type WireUsage = Instance<WireId>;
/// `BRepGraph_Tool::ShellUsage` (`hxx:54`).
pub type ShellUsage = Instance<ShellId>;

/// `GeomAdaptor_TransformedCurve` returned by `Edge::CurveAdaptor`
/// (`BRepGraph_Tool.cxx:340-393`, `:397-415`).
pub type TransformedCurveQuery = GeomAdaptorTransformedCurve;

/// `GeomAdaptor_TransformedSurface` stand-in fields for `Face::SurfaceAdaptor`
/// (`BRepGraph_Tool.cxx:959-1049`). Eval helpers use
/// [`GeomAdaptorTransformedSurface`].
#[derive(Clone, Default)]
pub struct TransformedSurfaceQuery {
    pub surface: Option<Arc<dyn Surface>>,
    pub trsf: GpTrsf,
    pub u_first: f64,
    pub u_last: f64,
    pub v_first: f64,
    pub v_last: f64,
    pub has_uv_bounds: bool,
}

impl TransformedSurfaceQuery {
    pub fn is_empty(&self) -> bool {
        self.surface.is_none()
    }

    /// Build a `GeomAdaptor_TransformedSurface` matching this query.
    pub fn to_adaptor(&self) -> GeomAdaptorTransformedSurface {
        let mut a = GeomAdaptorTransformedSurface::default();
        if let Some(surf) = &self.surface {
            if self.has_uv_bounds {
                a.load_uv(
                    surf.clone(),
                    self.u_first,
                    self.u_last,
                    self.v_first,
                    self.v_last,
                    self.trsf.clone(),
                );
            } else {
                a.load(surf.clone(), self.trsf.clone());
            }
        } else {
            a.set_trsf(self.trsf.clone());
        }
        a
    }

    /// `EvalD0` via [`GeomAdaptorTransformedSurface`] (`cxx:237-244`).
    pub fn eval_d0(&self, u: f64, v: f64) -> occt_core::gp::GpPnt {
        self.to_adaptor().eval_d0(u, v)
    }

    /// `Plane` via transformed-surface cache (`TransformedSurface.cxx:320-323`).
    pub fn plane(&self) -> Option<occt_core::gp::GpPln> {
        self.to_adaptor().plane()
    }

    /// `Cylinder` (`cxx:327-330`).
    pub fn cylinder(&self) -> Option<occt_core::gp::GpCylinder> {
        self.to_adaptor().cylinder()
    }

    /// `Cone` (`cxx:334-337`).
    pub fn cone(&self) -> Option<occt_core::gp::GpCone> {
        self.to_adaptor().cone()
    }

    /// `Sphere` (`cxx:341-344`).
    pub fn sphere(&self) -> Option<occt_core::gp::GpSphere> {
        self.to_adaptor().sphere()
    }

    /// `Torus` (`cxx:348-351`).
    pub fn torus(&self) -> Option<occt_core::gp::GpTorus> {
        self.to_adaptor().torus()
    }

    /// Transformed `Geom_Surface` from `initTransformedCache` (`cxx:115-124`).
    pub fn geom_surface_transformed(&self) -> Option<Arc<dyn Surface>> {
        self.to_adaptor().geom_surface_transformed()
    }
}

/// `Adaptor3d_CurveOnSurface` query result (`BRepGraph_Tool.cxx:1104-1136`).
#[derive(Clone)]
pub struct CurveOnSurfaceQuery {
    pub adaptor: CurveOnSurface,
    pub first: f64,
    pub last: f64,
}
