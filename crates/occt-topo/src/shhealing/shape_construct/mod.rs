//! `ShapeConstruct` helpers (`TKShHealing/ShapeConstruct`).
//!
//! - [`convert`]: `ConvertCurveToBSpline` / `ConvertSurfaceToBSpline`
//!   (`ShapeConstruct.cxx:61-310`).
//! - [`join_curves`]: `JoinCurves` + `ShapeConstruct_Curve::ConvertToBSpline`.
//! - [`make_triangulation`]: `ShapeConstruct_MakeTriangulation`.

mod convert;
mod join_curves;
mod make_triangulation;

pub use convert::{
    convert_curve2d_to_bspline_approx, convert_curve_to_bspline_approx,
    convert_surface_to_bspline, convert_surface_to_bspline_default, CONVERT_TO_BSPLINE_MAX_DEGREE,
};
pub use join_curves::{
    convert_curve2d_to_bspline, convert_curve_to_bspline, join_curves_2d, join_curves_3d,
};
pub use make_triangulation::ShapeConstructMakeTriangulation;
