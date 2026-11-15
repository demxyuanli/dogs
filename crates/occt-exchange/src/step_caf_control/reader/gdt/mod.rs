//! GDT read path for `STEPCAFControl_Reader`
//! (`STEPCAFControl_Reader.cxx:3305-5532`).
//!
//! Typed STEP DimTol / ShapeAspect / GISU tables live in `crate::step::dim_tol`
//! (+ RW in `rw_dim_tol`). Shareds/GISU walks are in [`shareds`]. Annotation
//! plane / UnitContext measure factors / datum SRWP+CaseNumber are in sibling
//! modules.

mod annotation;
mod create;
mod datums;
mod kind;
mod pmi_presentation;
mod read_gdts;
mod scan;
mod set_dim;
mod set_geom;
mod shareds;

pub use annotation::*;
pub use create::*;
pub use datums::*;
pub use kind::*;
pub use pmi_presentation::*;
pub use scan::*;
pub use set_dim::*;
pub use set_geom::*;
pub use shareds::*;
