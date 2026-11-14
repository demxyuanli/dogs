//! `AppDef` — the data passed to the parallel-curves approximation drivers.
//!
//! Source: `ModelingData/TKGeomBase/AppDef` (OCCT 8.0.0).
//!
//! Layout follows the OCCT classes:
//! - [`multi_point_constraint`] — `AppDef_MultiPointConstraint`,
//! - [`multi_line`] — `AppDef_MultiLine`,
//! - [`my_line_tool`] — `AppDef_MyLineTool`,
//! - [`linear_criteria`] — `AppDef_LinearCriteria`,
//! - [`smooth_criterion`] — `AppDef_SmoothCriterion`,
//! - [`variational`] — `AppDef_Variational`.
//!
//! `AppDef_Compute` / `AppDef_BSplineCompute` are the
//! `Approx_ComputeLine` / `Approx_BSplComputeLine` instantiations and live under
//! [`crate::approx::compute_line`] / [`crate::approx::bspl_compute_line`].

pub mod linear_criteria;
pub mod multi_line;
pub mod multi_point_constraint;
pub mod my_line_tool;
pub mod smooth_criterion;
pub mod variational;

pub use linear_criteria::LinearCriteria;
pub use multi_line::MultiLine;
pub use smooth_criterion::SmoothCriterion;
pub use variational::Variational;
pub use multi_point_constraint::MultiPointConstraint;
pub use my_line_tool::MyLineTool;
