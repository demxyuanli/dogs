//! GDT read path for `STEPCAFControl_Reader`
//! (`STEPCAFControl_Reader.cxx:3305-5532`).
//!
//! Typed STEP DimTol / ShapeAspect / GISU tables live in `crate::step::dim_tol`
//! (+ RW in `rw_dim_tol`). Shareds/GISU walks are in [`shareds`]. Remaining
//! presentation / unit-factor arms stay UNPORTED with OCCT cites.

mod create;
mod datums;
mod kind;
mod read_gdts;
mod scan;
mod set_dim;
mod set_geom;
mod shareds;

pub use create::*;
pub use datums::*;
pub use kind::*;
pub use scan::*;
pub use set_dim::*;
pub use set_geom::*;
pub use shareds::*;
