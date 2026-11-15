//! `StepToTopoDS` package face used by ActorRead `TransferEntity`
//! (GeometricRepresentationItem arm).
//!
//! Full translators live under `step/read_topology/` (`Resolver`); this module
//! wraps `StepToTopoDS_Builder::Init` dispatch (`StepToTopoDS_Builder.cxx`)
//! onto that path and returns a shape for `TransferBRep_ShapeBinder`.

mod builder;

pub use builder::{Builder, BuilderError};
