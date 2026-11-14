//! GeomInt — intersection curves between two `Geom` surfaces.
//!
//! Source: `ModelingAlgorithms/TKGeomAlgo/GeomInt/` (OCCT 8.0.0):
//! `GeomInt.cxx`, `GeomInt_IntSS.cxx` / `_1.cxx`, `GeomInt_LineTool.cxx`,
//! `GeomInt_LineConstructor.cxx`, `GeomInt_WLApprox.hxx`,
//! `GeomInt_ParameterAndOrientation.cxx`.
//!
//! `GeomInt_WLApprox` is the `IntPatch_WLine` instantiation of
//! `ApproxInt_Approx` (see `geom_int_wl_approx`); callers keep the
//! `MakeBSpline` fallback when `IsDone()` is false.

#[path = "geom_int_types.rs"]
mod types;
#[path = "geom_int_param_ori.rs"]
mod param_ori;
#[path = "geom_int_topol.rs"]
mod topol;
#[path = "geom_int_quadric.rs"]
mod quadric;
#[path = "geom_int_line_tool.rs"]
mod line_tool;
#[path = "geom_int_line_ctor.rs"]
mod line_ctor;
#[path = "geom_int_line_ctor_gline.rs"]
mod line_ctor_gline;
#[path = "geom_int_line_ctor_rline.rs"]
mod line_ctor_rline;
#[path = "geom_int_intss.rs"]
mod intss;
#[path = "geom_int_intss_make.rs"]
mod intss_make;
#[path = "geom_int_intss_pcurve.rs"]
mod intss_pcurve;
#[path = "geom_int_intss_bspline.rs"]
mod intss_bspline;
#[path = "geom_int_wl_approx.rs"]
mod wl_approx;

pub use types::{ALine, GLine, GLineKind, GeomIntLine, IntPatchIType, RLine};
pub use param_ori::ParameterAndOrientation;
pub use topol::{RestrictionArc, TopolTool};
pub(crate) use topol::finite_uv;
pub use line_tool::{line_tool_first_parameter, line_tool_last_parameter, nb_vertex, vertex};
pub use line_ctor::LineConstructor;
pub use intss::{IntSS, IntSSLine};
pub use intss_bspline::{int_ss_make_bspline, int_ss_make_bspline2d};
pub use intss_pcurve::{
    adjust_u_periodic_curve2d, build_pcurves, treat_rline, trim_iline_on_surf_boundaries,
};
pub use wl_approx::{
    MultiBSpCurve, ParametrizationType, TheImpPrmSvSurfacesOfWlApprox,
    ThePrmPrmSvSurfacesOfWlApprox, WlApprox,
};
pub(crate) use quadric::surface_parameters;

use crate::int_tools_wline::wline_adjust_periodic;

/// `GeomInt::AdjustPeriodic` (`GeomInt.cxx:21`). Default `theEps` is 0.
pub fn geom_int_adjust_periodic(
    par: f64,
    par_min: f64,
    par_max: f64,
    period: f64,
    eps: f64,
) -> (f64, f64) {
    wline_adjust_periodic(par, par_min, par_max, period, eps)
}
