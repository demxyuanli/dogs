use super::*;

/// `Adaptor3d_Curve::GetType() == GeomAbs_Line`: a `Geom_Line` (or a trimmed
/// one). This is the *concrete class* test of
/// `GeomAdaptor_Curve::load` (`GeomAdaptor_Curve.cxx:252-311`), which unwraps a
/// `Geom_TrimmedCurve` to its basis (the port's trimmed wrappers forward the
/// query) and then tests `gp_line()`. It replaces the earlier
/// "unbounded parameter range" heuristic, which also matched an offset curve.
pub(crate) fn is_line(curve: &dyn Curve) -> bool {
    curve.gp_line().is_some()
}

/// `Adaptor3d_Curve::GetType() == GeomAbs_Circle`: a `Geom_Circle` (or a
/// trimmed one). Deliberately NOT a geometric test - a `Geom_BSplineCurve`
/// whose image is a circle stays `GeomAbs_BSplineCurve` in OCCT
/// (`GeomAdaptor_Curve::load`, `GeomAdaptor_Curve.cxx:252-311`; the same order
/// as `edge_edge/find_solutions/curve_kind.rs`), and
/// `ProjLib_ProjectedCurve::Project` (`ProjLib_ProjectedCurve.cxx:242-270`)
/// only has analytic overloads for `GeomAbs_Line` (`:247`), `GeomAbs_Circle`
/// (`:250`), `GeomAbs_Ellipse` (`:253`), `GeomAbs_Hyperbola` (`:256`) and
/// `GeomAbs_Parabola` (`:259`): `GeomAbs_BSplineCurve` / `BezierCurve` /
/// `OffsetCurve` / `OtherCurve` break out (`:262-266`) into the general
/// approximation (`ProjLib_ComputeApprox`, `ProjLib_ProjectedCurve.cxx:720`).
pub(crate) fn is_circle(curve: &dyn Curve) -> bool {
    curve.gp_circ().is_some()
}
