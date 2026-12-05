//! `StepToGeom`/`GeomToStep`-style STEP writer context (single model / assembly).
//!
//! Split by concern; every item is re-exported so `crate::step::*` keeps the
//! same surface as before.

mod api;
mod assembly;
mod bspline_convert;
mod context;
mod options;
mod options_write;
mod surface_params;

pub(crate) use bspline_convert::bounded_bspline_surface;
pub(crate) use context::WriteCtx;
pub(crate) use context::style_items_for;
pub(crate) use api::write_preheal;
pub(crate) use api::write_preheal_with_map;
pub use api::*;
pub use assembly::*;
pub use options::*;
pub use options_write::*;
