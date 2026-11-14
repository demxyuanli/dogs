//! 2D extrema — point/curve minimum and maximum distances in the plane.
//!
//! Port of `Extrema_ExtPC2d`, `Extrema_ExtCC2d` / `Extrema_ECC2d` and the
//! general engine behind them. Source: `Extrema` (TKGeomBase).
//!
//! `curve2d_intersections` now runs the faithful general route:
//! `Extrema_ExtCC2d` (`ext_cc2d`) -> `Extrema_ECC2d` = `Extrema_GGenExtCC`
//! (`general_extrema`) -> `Extrema_GlobOptFuncCCC2` (`glob_opt_func`) ->
//! `math_GlobOptMin` (`occt_math::globoptmin`). See `curve_ops.rs`.

mod prelude {

pub(crate) use std::cmp::Ordering;

pub(crate) use occt_core::gp::{
    GpCirc2d, GpElips2d, GpHypr2d, GpLin2d, GpParab2d, GpPnt2d, GpVec2d,
};
pub(crate) use occt_core::precision::{
    Precision, ANGULAR, CONFUSION, INFINITE, PCONFUSION, RESOLUTION, SQUARE_CONFUSION,
};

pub(crate) use crate::curve::Curve2d;

}


mod analytic_solvers;
mod curve_curve;
mod curve2d_tool;
mod ext_pc2d;
mod gen_locate_ext_cc2d;
mod gfunc_ext_cc2d;
mod gfunc_ext_pc2d;
mod general_extrema;
mod glob_opt_func;
mod ext_cc2d;
mod ext_el_c2d;
mod ext_pel_c2d;
mod epc_of_ext_pc2d;
pub use analytic_solvers::*;
pub use curve_curve::*;
pub use ext_cc2d::*;
pub use ext_el_c2d::*;
pub use ext_pel_c2d::{Elementary2d, ExtremaExtPElC2d};
pub use ext_pc2d::*;
pub use epc_of_ext_pc2d::EPcOfExtPc2d;
pub use gen_locate_ext_cc2d::ExtremaLocateExtCC2d;

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
