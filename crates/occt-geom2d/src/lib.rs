//! OCCT 2D geometry (TKG2d). Parametric curves via trait-based polymorphism.
//! Replaces OCCT's Handle(Geom2d_Curve) pattern with Arc<dyn Curve2d>.
//!
//! # Architecture
//! ```text
//! curve       (Curve2d trait: D0, D1, D2, Continuity, Transform)
//! line        (Geom2dLine: gp_Lin2d wrapper)
//! circle      (Geom2dCircle: gp_Circ2d wrapper)
//! ellipse     (Geom2dEllipse: gp_Elips2d wrapper)
//! hyperbola   (Geom2dHyperbola: gp_Hypr2d wrapper)
//! parabola    (Geom2dParabola: gp_Parab2d wrapper)
//! ```

use std::sync::Arc;

pub mod adaptor_curve;
pub mod adaptor_trim;
pub mod curve;
pub mod bspline_curve;
pub mod line;
pub mod circle;
pub mod ellipse;
pub mod hyperbola;
pub mod parabola;
pub mod trimmed;
pub mod offset;
pub mod bezier_curve;
pub mod curve_ops;
pub mod bspline2d_to_bezier;
pub mod geom2d_convert;
pub mod geom2d_convert_concat;
pub mod geom2d_convert_mult;
pub mod hermit;
pub mod comp_curve_to_bspline;
pub mod convert_approx_curve;
pub mod geom2d_api;
pub mod geom2d_api_inter_curve_curve;
pub mod geom2d_api_interpolate;
pub mod geom2d_api_project_point_on_curve;
pub mod geom2d_int;
pub mod gcpnts_quasi_uniform_deflection;
pub mod offset2d;
pub mod gce_make_circ2d;
pub mod geom2d_convert_approx_arcs_segments;
pub mod geom2d_convert_ppoint;

pub use curve::Curve2d;
pub use bspline_curve::Geom2dBSplineCurve;
pub use line::Geom2dLine;
pub use circle::Geom2dCircle;
pub use ellipse::Geom2dEllipse;
pub use hyperbola::Geom2dHyperbola;
pub use parabola::Geom2dParabola;
pub use bezier_curve::Geom2dBezierCurve;
pub use bspline2d_to_bezier::BezierSegment2d;
pub use comp_curve_to_bspline::CompCurveToBSplineCurve2d;
pub use geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};
pub use geom2d_convert_concat::{c0_bspline_to_c1_bspline_curve, concat_c1};
pub use convert_approx_curve::Geom2dConvertApproxCurve;
pub use curve_ops::*;
pub mod extrema2d;
pub mod fair_curve;
pub mod cl_props2d;
pub mod cur_and_inf;
pub mod curve_tools2d;
pub mod gcc;
pub mod gcc_int;
pub mod gcc_ana_bisec;
pub mod gce2d;
pub mod bisector;

/// Type alias for OCCT's Handle(Geom2d_Curve) — Arc is the Rust equivalent.
pub type HandleCurve2d = Arc<dyn Curve2d>;
