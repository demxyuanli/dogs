//! OCCT 3D geometry (TKG3d). Parametric curves + surfaces via traits.
//! Replaces OCCT's Handle(Geom_Curve) and Handle(Geom_Surface) with Arc<dyn Trait>.

use std::sync::Arc;

pub mod adaptor_surface_of_linear_extrusion;
pub mod adaptor_surface_of_revolution;
pub mod geom_hash;
pub mod curve;
pub mod shape_extend_complex_curve;
pub mod bspline_curve;
pub mod interp_curve;
pub mod surface;
pub mod surface_d3;
pub mod curve_on_surface;
pub mod line;
pub mod circle;
pub mod ellipse;
pub mod hyperbola;
pub mod parabola;
pub mod trimmed;
pub mod bezier_curve;
pub mod bezier_surface;
pub mod offset;
pub mod plane;
pub mod cylinder;
pub mod cone;
pub mod sphere;
pub mod torus;
pub mod surface_kind;

pub use curve::{Curve, ShapeExtendComplexCurve};
pub use shape_extend_complex_curve::GeomShapeExtendComplexCurve;
pub use bspline_curve::GeomBSplineCurve;
pub use surface::Surface;
// Phase 3 modules (curve/surface conversion).
pub mod bspline_to_bezier;
pub mod bezier_to_polyline;
pub mod curve_approx;
pub mod convert_geom;
// Phase 4 modules.
pub mod geom_api;
pub mod geom_api_interpolate;
pub mod curve_reparam;
pub mod surface_fit;
pub mod surface_ops;
pub mod bspl_tang_extend;
pub use line::GeomLine;
pub use circle::GeomCircle;
pub use ellipse::GeomEllipse;
pub use hyperbola::GeomHyperbola;
pub use parabola::GeomParabola;
pub use plane::GeomPlane;
pub use cylinder::GeomCylinder;
pub use cone::GeomCone;
pub use sphere::GeomSphere;
pub use torus::GeomTorus;
pub use trimmed::{GeomTrimmedCurve, GeomTrimmedCurveBasis};
pub use bezier_curve::GeomBezierCurve;
pub use bezier_surface::GeomBezierSurface;
pub use surface_of_revolution::GeomSurfaceOfRevolution;
pub use surface_of_linear_extrusion::GeomSurfaceOfLinearExtrusion;
pub use offset::GeomOffsetCurve;
pub mod offset_surface;
pub mod offset_surface_utils;
pub mod offset_surface_eval_dn;
pub mod osculating_surface;
pub use offset_surface::GeomOffsetSurface;
pub mod rectangular_trimmed;
pub use rectangular_trimmed::GeomRectangularTrimmedSurface;
pub mod geom_adaptor_local;
pub mod geom_adaptor_surface;
pub mod geom_adaptor_transformed_curve;
pub mod geom_adaptor_transformed_surface;
pub use geom_adaptor_transformed_curve::GeomAdaptorTransformedCurve;
pub use geom_adaptor_transformed_surface::GeomAdaptorTransformedSurface;
pub mod geom_abs_curve_type;
pub mod geom_tools;
pub mod projlib_project_on_plane;
pub mod geom_bnd_lib;
pub mod extrema;
pub mod extrema_pc;
pub mod extrema_el_c;
pub mod gce_make_circ;
pub mod bspline_surface;
mod bspline_surface_remove_knot;
mod bspline_surface_segment;
pub mod adv_app2var;
// Phase 13 (TKGeomAlgo depth): wave 2-4 placeholders.
pub mod extrema_cc;
pub mod extrema_cs;
pub mod extrema_surf;
pub mod extrema_ss;
pub mod intana;
pub mod gcpnts;
pub mod convert_bspl;
pub mod geom_convert;
pub use geom_convert::{
    compute_curve, ConvType, CurveToAnaCurve, FuncConeLSDist, FuncCylinderLSDist,
    FuncSphereLSDist, SurfToAnaSurf,
};
pub mod convert_approx_curve;
pub use convert_approx_curve::GeomConvertApproxCurve;
pub mod convert_approx_surface;
pub mod cs_lib;
pub use convert_approx_surface::GeomConvertApproxSurface;
pub mod surface_of_revolution;
pub mod surface_of_linear_extrusion;
pub mod projlib;
pub use occt_core::adv_approx;
pub mod approx_same_parameter;
pub use approx_same_parameter::ApproxSameParameter;
pub mod approx_curvlin_func;
pub use approx_curvlin_func::CurvlinFunc;
pub mod approx_curvilinear_parameter;
pub use approx_curvilinear_parameter::CurvilinearParameter;
pub mod approx_sweep_approximation;
pub use approx_sweep_approximation::ApproxSweepApproximation;
pub mod geom_api_points_to_bspline;
pub mod geom_api_points_to_bspline_surface;
pub mod geom_lib;
pub mod geom_proj_lib;
pub mod geom_lib_extend_curve;
pub mod geom_lib_log_sample;
pub mod geom_lib_poly_func;
pub mod geom_lib_extend_surf;
pub mod geom_lib_check_bspline;
pub mod geom_lib_is_planar_surface;
pub mod geom_lib_same_range_2d;
pub mod geom_lib_g_transform_2d;
pub use geom_lib_g_transform_2d::g_transform_2d;
pub mod geom_lprop;
pub mod gprop_pequation;
pub mod hermit;
pub mod geom_convert_concat;
pub mod geom_fill;
pub mod app_par_curves;
pub mod app_cont;
pub mod app_def;
pub mod approx;
pub mod check_curve_on_surface;
pub use check_curve_on_surface::CheckCurveOnSurface;
pub use geom_hash::{
    AxisPlacementHasher, CurveHasher, DirectionHasher, PointHasher, Polygon2DHasher,
    Polygon3DHasher, PolygonOnTriHashKey, PolygonOnTriHasher, SurfaceHasher, TriangulationHasher,
    VectorHasher,
};
pub mod law;
pub mod plate;
pub mod geom_plate;
pub mod local_analysis;

pub type HandleCurve = Arc<dyn Curve>;
pub type HandleSurface = Arc<dyn Surface>;
