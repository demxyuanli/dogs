//! `StepToTopoDS` package face used by ActorRead `TransferEntity`
//! (GeometricRepresentationItem arm).
//!
//! Full translators live under `step/read_topology/` (`Resolver`); this module
//! wraps `StepToTopoDS_Builder::Init` dispatch (`StepToTopoDS_Builder.cxx`)
//! onto that path and returns [`crate::transfer_brep::ShapeBinder`].

mod builder;
mod translate_tessellated;

pub use builder::{Builder, BuilderError};
pub use translate_tessellated::{
    create_poly_triangulation, init_tessellated_shape, translate_tessellated_face,
    translate_tessellated_shell, translate_tessellated_solid, translate_tessellated_surface_set,
    CoordinatesList, TriangulatedMesh,
};
