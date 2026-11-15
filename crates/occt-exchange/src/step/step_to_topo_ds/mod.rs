//! `StepToTopoDS` package face used by ActorRead `TransferEntity`
//! (GeometricRepresentationItem arm).
//!
//! Full translators live under `step/read_topology/` (`Resolver`); this module
//! wraps `StepToTopoDS_Builder::Init` dispatch (`StepToTopoDS_Builder.cxx`)
//! onto that path and returns [`crate::transfer_brep::ShapeBinder`].

mod builder;
mod make_pcurve;
mod make_transformed;
mod point_pair;
mod tool;
mod translate_composite_curve;
mod translate_curve_bounded_surface;
mod translate_tessellated;

pub use builder::{Builder, BuilderError};
pub use make_pcurve::{make_pcurve, make_pcurve_by_id};
pub use make_transformed::MakeTransformed;
pub use point_pair::PointPair;
pub use tool::Tool;
pub use translate_composite_curve::{
    translate_composite_curve, translate_composite_curve_for_geometric_set,
    translate_composite_curve_on_surface, TranslateCompositeCurveResult,
};
pub use translate_curve_bounded_surface::{
    translate_curve_bounded_surface, translate_curve_bounded_surface_for_geometric_set,
};
pub use translate_tessellated::{
    create_poly_triangulation, init_tessellated_shape, translate_tessellated_face,
    translate_tessellated_shell, translate_tessellated_solid, translate_tessellated_surface_set,
    CoordinatesList, TriangulatedMesh,
};
