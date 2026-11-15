//! GDT read path for `STEPCAFControl_Reader`
//! (`STEPCAFControl_Reader.cxx:3305-5532`).
//!
//! Typed STEP DimTol / ShapeAspect / GISU entity tables are incomplete in this
//! crate; graph walks that need them are marked UNPORTED with OCCT cites. The
//! XCAF side (`DimTolTool` create / link) and `gdt_property` type maps follow
//! the `.cxx` control flow.

mod create;
mod datums;
mod kind;
mod read_gdts;
mod scan;
mod set_dim;
mod set_geom;

pub use create::*;
pub use datums::*;
pub use kind::*;
pub use scan::*;
pub use set_dim::*;
pub use set_geom::*;
