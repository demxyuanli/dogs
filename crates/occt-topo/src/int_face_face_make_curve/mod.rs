//! Walking-line `MakeCurve` path. Source: `IntTools_FaceFace.cxx:695` (Walking
//! branch), `GeomInt_IntSS::MakeBSpline` / `MakeBSpline2d`,
//! `ComputeTolReached3d`, `PrepareLines3D`, `ClassifyLin2d`, `ApproxWithPCurves`.
//!
//! Walking approximation goes through [`crate::geom_int::WlApprox`]. When
//! `IsDone` is false the same OCCT fallback applies: degree-1 B-splines
//! through the walking points.
//! T-97: items below are faithful ports of the named OCCT source, but their
//! OCCT-side consumers are not all ported yet, so parts are not called from this
//! crate. The `dead_code` allowance is deliberate: **pending wiring**, not dead
//! code. Do not delete them to silence warnings (see
//! specs/_a3n00_gap_analysis.md §9.309/§9.310); wire the consumer instead.
#![allow(dead_code)]

use std::sync::Arc;

use occt_core::gp::{GpCylinder, GpDir2d, GpLin, GpLin2d, GpPnt, GpPnt2d, GpSphere, GpTrsf};
use occt_core::precision::{CONFUSION, Precision};
use occt_geom::{
    Curve, GeomBSplineCurve, GeomCircle, GeomEllipse, GeomLine, GeomTrimmedCurveBasis, Surface,
};
use occt_geom::geom_lib_check_bspline::{Check2dBSplineCurve, CheckBSplineCurve};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;
use occt_geom2d::{Geom2dBSplineCurve, Geom2dLine};

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::brep_tool::BRepTool;
use crate::fclass2d::FaceState;
use crate::geom_int::{
    build_pcurves, surface_parameters, treat_rline, trim_iline_on_surf_boundaries, GeomIntLine,
    GLineKind, IntPatchIType, LineConstructor, ParametrizationType, RLine, TopolTool, WlApprox,
};
use occt_core::bnd::BndBox2d;
use occt_core::precision::PCONFUSION;
use super::bounds::parameter_out_of_boundary;
use crate::int_tools_full::IntToolsContext;
use crate::int_tools_lines::{is_closed_curve, reject_lines, split_curve};
use crate::int_tools_segpln::compute_tolerance;
use crate::int_tools_wline::{
    decomposition_of_wline, not_use_surfaces_for_approx_wline, WLine,
};
use crate::inttools_data::{CurveKind, IntRange};
use crate::shape::Face;

use super::{curve_range, gp_cylinder_from_surface, gp_sphere_from_surface, FaceFace, FaceFaceCurve};

// Split by OCCT groups (same module namespace via include! so private helpers
// stay visible across MakeBSpline / PerformPlanes / MakeCurve / PrepareLines3D).
include!("bspline_approx.rs");
include!("planes_distance.rs");
include!("geom_curves.rs");
include!("walking_prepare.rs");
