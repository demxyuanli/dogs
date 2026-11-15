//! Thin typed `StepDimTol` entity tables for STEPCAF GDT.
//!
//! Attribute layouts follow RWStepDimTol ReadStep parameter order. Full
//! RWStepDimTol WriteStep lives in `step/rw_dim_tol/`.

pub(crate) mod parse_util;

mod datum;
mod entities;
mod geom_tol;
mod index;
mod zone;

pub use datum::*;
pub use entities::*;
pub use geom_tol::*;
pub use index::*;
pub use zone::*;
