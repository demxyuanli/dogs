//! ShapeUpgrade divide / convert package (TKShHealing).
//!
//! Sources under `ModelingAlgorithms/TKShHealing/ShapeUpgrade/`:
//! `ShapeUpgrade_Tool`, `SplitCurve`/`SplitCurve2d`/`SplitCurve3d`,
//! `EdgeDivide`, `WireDivide`, `SplitSurface`, `ConvertCurve*ToBezier`,
//! `ConvertSurfaceToBezierBasis`, `FaceDivide`, `ShapeDivide`,
//! `ShapeConvertToBezier`, `FixSmallCurves`.
#![allow(dead_code, unused_imports)]

mod closed_edge_divide;
mod closed_face_divide;
mod convert_curve2d_to_bezier;
mod convert_curve3d_to_bezier;
mod convert_surface_to_bezier;
mod edge_divide;
mod face_divide;
mod face_divide_area;
mod fix_small_curves;
mod remove_internal_wires;
mod shape_convert_to_bezier;
mod shape_divide;
mod shape_divide_angle;
mod shape_divide_area;
mod shape_divide_closed;
mod shape_divide_closed_edges;
mod shape_divide_continuity;
mod shell_sewing;
mod split_curve;
mod split_curve2d;
mod split_curve2d_continuity;
mod split_curve3d;
mod split_curve3d_continuity;
mod split_surface;
mod split_surface_angle;
mod split_surface_area;
mod split_surface_continuity;
mod tool;
mod wire_divide;

pub use convert_curve2d_to_bezier::ConvertCurve2dToBezier;
pub use convert_curve3d_to_bezier::ConvertCurve3dToBezier;
pub use convert_surface_to_bezier::ConvertSurfaceToBezierBasis;
pub use edge_divide::EdgeDivide;
pub use face_divide::{FaceDivide, FaceDivideKind, SplitSurfaceTool};
pub use fix_small_curves::FixSmallCurves;
pub use remove_internal_wires::RemoveInternalWires;
pub use shape_convert_to_bezier::ShapeConvertToBezier;
pub use shape_divide::ShapeDivide;
pub use shape_divide_angle::ShapeDivideAngle;
pub use shape_divide_area::ShapeDivideArea;
pub use shape_divide_closed::ShapeDivideClosed;
pub use shape_divide_closed_edges::ShapeDivideClosedEdges;
pub use shape_divide_continuity::ShapeDivideContinuity;
pub use shell_sewing::ShellSewing;
pub use split_curve::SplitCurve;
pub use split_curve2d::SplitCurve2d;
pub use split_curve2d_continuity::SplitCurve2dContinuity;
pub use split_curve3d::SplitCurve3d;
pub use split_curve3d_continuity::SplitCurve3dContinuity;
pub use split_surface::SplitSurface;
pub use split_surface_angle::SplitSurfaceAngle;
pub use split_surface_area::SplitSurfaceArea;
pub use split_surface_continuity::SplitSurfaceContinuity;
pub use tool::ShapeUpgradeTool;
pub use wire_divide::WireDivide;
