//! `Approx_*` — the general approximation drivers of `TKGeomBase`.
//!
//! Ported: `Approx_MCurvesToBSpCurve`, `Approx_ComputeLine` (the
//! `AppDef_Compute` instantiation) together with its `Parameters`,
//! `Perform`, `CheckMultiCurve`, `Compute`, `ComputeCurve` and the four
//! tangency helpers, `Approx_BSplComputeLine` (the `AppDef_BSplineCompute`
//! instantiation) with its `Perform`, `Parameters`, `Compute`, `Interpol` and
//! tangency helpers, `Approx_BSplineApproxInterp` (used by
//! `GeomFill_Gordon`), `Approx_FitAndDivide2d` (the `AppCont_Function` /
//! `AppParCurves_MultiCurve` instantiation of `Approx_ComputeCLine.gxx`, used
//! by `ProjLib_ComputeApprox`), `Approx_CurveOnSurface`, `Approx_Curve2d`,
//! `Approx_Curve3d`, and `Approx_SweepApproximation` (crate-root
//! `approx_sweep_approximation`).

pub mod bspline_approx_interp;
pub mod bspl_compute_line;
pub mod curve2d;
pub mod curve3d;
pub mod curve_on_surface;
pub mod compute_line;
pub mod fit_and_divide;
pub mod line_tool;
pub mod m_curves_to_bsp_curve;

pub use curve2d::ApproxCurve2d;
pub use curve3d::ApproxCurve3d;
