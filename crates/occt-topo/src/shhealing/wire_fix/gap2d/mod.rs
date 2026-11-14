//! `ShapeFix_Wire::FixGap2d` (`ShapeFix_Wire_1.cxx:893-2005`).

mod clip_bounds;
mod fix;
mod intersection;
mod pcurve_tools;
mod project;

pub use fix::fix_gap2d;
