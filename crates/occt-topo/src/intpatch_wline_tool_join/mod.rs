//! `IntPatch_WLineTool::JoinWLines` / `ExtendTwoWLines` and helpers.
//! Source: `IntPatch_WLineTool.cxx` ~620-1454, 1605-2153.

mod helpers;
mod extend;
mod join;

pub use extend::extend_two_wlines;
pub use join::join_wlines;
pub(crate) use helpers::curvature_radius_of_inters_line;
