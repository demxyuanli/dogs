//! `GeomConvert` analytic conversion helpers used by CanonicalRecognition.
//!
//! Sources under `ModelingData/TKGeomBase/GeomConvert/`:
//! - `GeomConvert_ConvType.hxx`
//! - `GeomConvert_CurveToAnaCurve.*`
//! - `GeomConvert_SurfToAnaSurf.*`
//! - `GeomConvert_Func{Sphere,Cylinder,Cone}LSDist.*`

mod curve_to_ana_curve;
mod func_ls_dist;
mod pso_powell_ls;
mod surf_to_ana_surf;

pub use curve_to_ana_curve::{
    compute_circle, compute_curve, compute_ellipse, compute_line, get_circle, get_line, is_linear,
    CurveToAnaCurve,
};
pub use func_ls_dist::{FuncConeLSDist, FuncCylinderLSDist, FuncSphereLSDist};
pub use pso_powell_ls::pso_powell_perform;
pub use surf_to_ana_surf::SurfToAnaSurf;

/// `GeomConvert_ConvType` (`GeomConvert_ConvType.hxx`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConvType {
    /// `GeomConvert_Target`.
    Target,
    /// `GeomConvert_Simplest`.
    Simplest,
    /// `GeomConvert_MinGap`.
    MinGap,
}
