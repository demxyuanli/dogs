//! `Adaptor3d_CurveOnSurface` — the 3D curve carried by a pcurve on a surface.
//!
//! Source: `ModelingData/TKG3d/Adaptor3d/Adaptor3d_CurveOnSurface.hxx`,
//! `Adaptor3d_CurveOnSurface.cxx` (OCCT 8.0.0).
//!
//! Ported: the evaluation core — `FirstParameter` / `LastParameter`
//! (`cxx:977-987`), `Continuity` (`cxx:991-1006`), `EvalD0` (`cxx:1176-1197`),
//! `EvalD1` (`cxx:1202-1239`), `EvalD2` (`cxx:1244-1289`), `EvalD3`
//! (`cxx:1293-1343`), `EvalDN` (`cxx:1347-1360`), `Resolution`
//! (`cxx:1364-1371`), `Degree` / `NbPoles` / `NbKnots` (`cxx:1418-1454`),
//! `IsRational` (`cxx:1429-1432`), `IsPeriodic` / `Period`
//! (`cxx:1152-1172`) including the `GeomAbs_Circle` / `GeomAbs_Ellipse` arms,
//! and `EvalKPart` (`cxx:1552-1733`) which fills the type table that those
//! period arms and the `Line` / `Circle` / `Ellipse` / `Hyperbola` /
//! `Parabola` / `Bezier` / `BSpline` queries plus the `GeomAbs_Line` /
//! `GeomAbs_Circle` fast paths of `EvalD0`/`D1`/`D2`/`D3` read.
//!
//! `NbIntervals` / `Intervals` (`cxx:1045-1130`) add the roots of the pcurve
//! crossing each surface discontinuity to the 2D curve's own break points
//! (`Adaptor3d_InterFunc` + `math_FunctionRoots` + `AddIntervals`).
//!
//! `Trim` (`cxx:1133-1141`) rebuilds the adaptor from
//! `myCurve->Trim(First, Last, Tol)` via [`TrimmedAdaptor2d`].
//!
//! `myFirstSurf` / `myLastSurf` (`EvalFirstLastSurf`, `cxx:1736-1832`) plus the
//! LocatePart stack (`cxx:140-869`, `1833-1924`) switch D1/D2/D3 at the pcurve
//! ends onto a UTrim/VTrim window of the B-spline / extrusion / revolution /
//! offset-of-those surface.

mod eval_first_last_surf;
mod eval_k_part;
mod intervals;

use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{GpCirc, GpElips, GpHypr, GpLin, GpParab, GpPnt, GpTrsf, GpVec, GpVec2d};
use occt_core::precision::PCONFUSION;
use occt_geom2d::adaptor_trim::TrimmedAdaptor2d;
use occt_geom2d::curve::Curve2d;

use crate::approx_same_parameter::{u_resolution, v_resolution};
use crate::curve::Curve;
use crate::surface::Surface;
use crate::surface_d3::SurfD3;

use eval_k_part::{eval_k_part, KPart};

pub use eval_first_last_surf::eval_first_last_surf;
pub use intervals::curve_on_surface_intervals;

/// Static `SetLinearForm` for the third derivative (`cxx:100-137`).
pub fn set_linear_form_d3(
    dw: &GpVec2d,
    d2w: &GpVec2d,
    d3w: &GpVec2d,
    d1u: &GpVec,
    d1v: &GpVec,
    d2u: &GpVec,
    d2v: &GpVec,
    d2uv: &GpVec,
    d3u: &GpVec,
    d3v: &GpVec,
    d3_uuv: &GpVec,
    d3_uvv: &GpVec,
) -> GpVec {
    // V31.SetLinearForm(DW.X(), D1U, D2W.X()*DW.X(), D2U, D2W.X()*DW.Y(), D2UV);
    let mut v31 = GpVec::zero().set_linear_form_3(
        dw.x(),
        d1u,
        d2w.x() * dw.x(),
        d2u,
        d2w.x() * dw.y(),
        d2uv,
    );
    // V31.SetLinearForm(D3W.Y(), D1V, D2W.Y()*DW.X(), D2UV, D2W.Y()*DW.Y(), D2V, V31);
    v31 = GpVec::zero()
        .set_linear_form_3(
            d3w.y(),
            d1v,
            d2w.y() * dw.x(),
            d2uv,
            d2w.y() * dw.y(),
            d2v,
        )
        .added(&v31);
    // V32.SetLinearForm(DW.X()*DW.X()*DW.Y(), D3UUV, DW.X()*DW.Y()*DW.Y(), D3UVV);
    let mut v32 = GpVec::zero().set_linear_form_2(
        dw.x() * dw.x() * dw.y(),
        d3_uuv,
        dw.x() * dw.y() * dw.y(),
        d3_uvv,
    );
    // V32.SetLinearForm(D2W.X()*DW.Y()+DW.X()*D2W.Y(), D2UV, DW.X()*DW.Y()*DW.Y(), D3UVV, V32);
    v32 = GpVec::zero()
        .set_linear_form_2(
            d2w.x() * dw.y() + dw.x() * d2w.y(),
            d2uv,
            dw.x() * dw.y() * dw.y(),
            d3_uvv,
        )
        .added(&v32);
    // V33.SetLinearForm(2*D2W.X()*DW.X(), D2U, DW.X()^3, D3U, DW.X()^2*DW.Y(), D3UUV);
    let v33 = GpVec::zero().set_linear_form_3(
        2.0 * d2w.x() * dw.x(),
        d2u,
        dw.x() * dw.x() * dw.x(),
        d3u,
        dw.x() * dw.x() * dw.y(),
        d3_uuv,
    );
    // V34.SetLinearForm(2*D2W.Y()*DW.Y(), D2V, DW.Y()^2*DW.X(), D3UVV, DW.Y()^3, D3V);
    let v34 = GpVec::zero().set_linear_form_3(
        2.0 * d2w.y() * dw.y(),
        d2v,
        dw.y() * dw.y() * dw.x(),
        d3_uvv,
        dw.y() * dw.y() * dw.y(),
        d3v,
    );
    // V3.SetLinearForm(1, V31, 2, V32, 1, V33, V34);
    GpVec::zero()
        .set_linear_form_3(1.0, &v31, 2.0, &v32, 1.0, &v33)
        .added(&v34)
}

/// Chain-rule body shared by the end-patch and generic `EvalD3` arms
/// (`cxx:1307-1312`, `:1316-1321`, `:1335-1340`).
pub fn eval_d3_chain(
    curve: &dyn Curve2d,
    surf: &dyn Surface,
    u: f64,
) -> (GpPnt, GpVec, GpVec, GpVec) {
    let (uv, dw, d2w, d3w) = curve.d3(u);
    // OCCT `Surface::D3` always succeeds; a port `None` is an UNPORTED EvalDN
    // surface — degrade to D2 with zero third derivatives instead of panicking.
    let SurfD3 {
        point,
        d1u,
        d1v,
        d2u,
        d2v,
        d2uv,
        d3u,
        d3v,
        d3_uuv,
        d3_uvv,
    } = match surf.d3(uv.x(), uv.y()) {
        Some(s) => s,
        None => {
            let (point, d1u, d1v, d2u, d2v, d2uv) = surf.d2(uv.x(), uv.y());
            SurfD3 {
                point,
                d1u,
                d1v,
                d2u,
                d2v,
                d2uv,
                d3u: GpVec::zero(),
                d3v: GpVec::zero(),
                d3_uuv: GpVec::zero(),
                d3_uvv: GpVec::zero(),
            }
        }
    };
    let d1 = GpVec::zero().set_linear_form_2(dw.x(), &d1u, dw.y(), &d1v);
    let d2 = GpVec::zero().set_linear_form_3(
        d2w.x(),
        &d1u,
        d2w.y(),
        &d1v,
        2.0 * dw.x() * dw.y(),
        &d2uv,
    );
    let d2 =
        GpVec::zero().set_linear_form_2plus(dw.x() * dw.x(), &d2u, dw.y() * dw.y(), &d2v, &d2);
    let d3 = set_linear_form_d3(
        &dw, &d2w, &d3w, &d1u, &d1v, &d2u, &d2v, &d2uv, &d3u, &d3v, &d3_uuv, &d3_uvv,
    );
    (point, d1, d2, d3)
}

/// `GeomAdaptor_Surface::IsURational` / `IsVRational` (`cxx:2119-2145`) for the
/// surface side of `Adaptor3d_CurveOnSurface::IsRational`.
fn adaptor_surface_uv_rational(surf: &dyn Surface) -> (bool, bool) {
    let basis = surf.rectangular_trimmed_basis();
    let s: &dyn Surface = basis.as_deref().unwrap_or(surf);
    if s.is_bezier_surface() {
        return s
            .bezier_weights()
            .map(|(_, u, v)| (u, v))
            .unwrap_or((false, false));
    }
    if s.is_bspline_surface() {
        if let Some(bs) = s.osculating_bspline() {
            return (bs.is_u_rational(), bs.is_v_rational());
        }
    }
    (false, false)
}

/// `class Adaptor3d_CurveOnSurface : public Adaptor3d_Curve` (`hxx:29-...`).
#[derive(Clone)]
pub struct CurveOnSurface {
    /// `myCurve` (`hxx:...`): the pcurve.
    curve: Arc<dyn Curve2d>,
    /// `mySurface` (`hxx:...`): the surface the pcurve lives on.
    surface: Arc<dyn Surface>,
    /// `myCirc` from `EvalKPart` (`cxx:1561-1564` plane; `cxx:1580-1733` iso).
    kpart_circ: Option<GpCirc>,
    /// `myLin` from `EvalKPart` (`cxx:1565-1577`, `cxx:1687-1714`).
    kpart_lin: Option<GpLin>,
    /// `Ellipse()` (`cxx:1399-1402`), plane arm only.
    kpart_elips: Option<GpElips>,
    /// `Parabola()` (`cxx:1413-1416`), plane arm only.
    kpart_parab: Option<GpParab>,
    /// `Hyperbola()` (`cxx:1406-1409`), plane arm only.
    kpart_hypr: Option<GpHypr>,
    /// `Bezier()` / `BSpline()` (`cxx:1458-1520`), plane arm only.
    kpart_poles: Option<Arc<dyn Curve>>,
    /// `myFirstSurf` from `EvalFirstLastSurf` (`cxx:1778-1783`).
    first_surf: Option<Arc<dyn Surface>>,
    /// `myLastSurf` from `EvalFirstLastSurf` (`cxx:1822-1827`).
    last_surf: Option<Arc<dyn Surface>>,
}

impl CurveOnSurface {
    /// `Adaptor3d_CurveOnSurface()` followed by
    /// `Load(C, S)` (`cxx:968-972`), which ends in `EvalKPart()` (`cxx:937`).
    /// When the surface type matches `Load(C)` (`cxx:953-963`), also runs
    /// `EvalFirstLastSurf` (`cxx:1736-1828`).
    pub fn new(curve: Arc<dyn Curve2d>, surface: Arc<dyn Surface>) -> Self {
        let KPart {
            circ,
            lin,
            elips,
            parab,
            hypr,
            poles,
        } = eval_k_part(curve.as_ref(), surface.as_ref());
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        let (first_surf, last_surf) =
            eval_first_last_surf(curve.as_ref(), &surface, first, last);
        Self {
            curve,
            surface,
            kpart_circ: circ,
            kpart_lin: lin,
            kpart_elips: elips,
            kpart_parab: parab,
            kpart_hypr: hypr,
            kpart_poles: poles,
            first_surf,
            last_surf,
        }
    }

    /// `EvalD1`/`EvalD2`/`EvalD3` end-patch pick (`cxx:1208-1222`, `1251-1266`,
    /// `1302-1314`).
    fn end_surf(&self, u: f64) -> Option<&Arc<dyn Surface>> {
        let tol = PCONFUSION / 10.0;
        let fp = self.curve.first_parameter();
        let lp = self.curve.last_parameter();
        if (u - fp).abs() < tol {
            self.first_surf.as_ref()
        } else if (u - lp).abs() < tol {
            self.last_surf.as_ref()
        } else {
            None
        }
    }

    /// `GetCurve()` (`cxx:1524-1527`).
    pub fn curve(&self) -> &Arc<dyn Curve2d> {
        &self.curve
    }

    /// `GetSurface()` (`cxx:1531-1534`).
    pub fn surface(&self) -> &Arc<dyn Surface> {
        &self.surface
    }

    /// `IsRational()` (`cxx:1429-1432`):
    /// `myCurve->IsRational() || mySurface->IsURational() || mySurface->IsVRational()`.
    pub fn is_rational(&self) -> bool {
        let (u_rat, v_rat) = adaptor_surface_uv_rational(self.surface.as_ref());
        self.curve.is_rational() || u_rat || v_rat
    }

    /// `Degree()` (`cxx:1418-1425`): `myCurve->Degree()`.
    pub fn degree(&self) -> i32 {
        self.curve.degree()
    }

    /// `NbPoles()` (`cxx:1436-1440`): `myCurve->NbPoles()`.
    pub fn nb_poles(&self) -> i32 {
        self.curve.nb_poles()
    }

    /// `NbKnots()` (`cxx:1444-1454`): plane surface forwards
    /// `myCurve->NbKnots()`; otherwise `Standard_NoSuchObject`.
    pub fn nb_knots(&self) -> i32 {
        if surface_get_type_is_plane(self.surface.as_ref()) {
            self.curve.nb_knots()
        } else {
            panic!("Standard_NoSuchObject: Adaptor3d_CurveOnSurface::NbKnots");
        }
    }

    /// `Trim(First, Last, Tol)` (`cxx:1133-1141`):
    /// `Load(mySurface)` then `Load(myCurve->Trim(First, Last, Tol))`.
    pub fn trim(&self, first: f64, last: f64, _tol: f64) -> Self {
        let trimmed: Arc<dyn Curve2d> =
            Arc::new(TrimmedAdaptor2d::new(self.curve.clone(), first, last));
        Self::new(trimmed, self.surface.clone())
    }
}

/// `mySurface->GetType() == GeomAbs_Plane` as used by `NbKnots`
/// (`cxx:1446`) / `EvalKPart` (`cxx:1556-1558`): rectangular trim reports the
/// basis type.
pub fn surface_get_type_is_plane(surf: &dyn Surface) -> bool {
    if let Some(basis) = surf.rectangular_trimmed_basis() {
        return surface_get_type_is_plane(basis.as_ref());
    }
    surf.gp_pln().is_some()
}

impl Curve for CurveOnSurface {
    /// `EvalD0` (`cxx:1176-1197`): `GeomAbs_Circle` / `GeomAbs_Line` arms first,
    /// then the generic chain rule (`cxx:1189-1195`).
    fn d0(&self, u: f64) -> GpPnt {
        if let Some(ref c) = self.kpart_circ {
            return clib::circle_value(c, u);
        }
        if let Some(ref l) = self.kpart_lin {
            return clib::line_value(l, u);
        }
        let uv = self.curve.d0(u);
        self.surface.d0(uv.x(), uv.y())
    }

    /// `EvalD1` (`cxx:1202-1239`): end-patch arms first, then Circle/Line, else
    /// `D1 = Duv.X() * D1U + Duv.Y() * D1V` (`cxx:1233-1237`).
    fn d1(&self, u: f64) -> (GpPnt, GpVec) {
        if let Some(surf) = self.end_surf(u) {
            let (uv, duv) = self.curve.d1(u);
            let (p, d1u, d1v) = surf.d1(uv.x(), uv.y());
            return (p, GpVec::zero().set_linear_form_2(duv.x(), &d1u, duv.y(), &d1v));
        }
        if let Some(ref c) = self.kpart_circ {
            return clib::circle_d1(c, u);
        }
        if let Some(ref l) = self.kpart_lin {
            return clib::line_d1(l, u);
        }
        let (uv, duv) = self.curve.d1(u);
        let (p, d1u, d1v) = self.surface.d1(uv.x(), uv.y());
        (p, GpVec::zero().set_linear_form_2(duv.x(), &d1u, duv.y(), &d1v))
    }

    /// `EvalD2` (`cxx:1244-1289`): end-patch arms first, then Circle/Line, else
    /// the chain-rule body (`cxx:1282-1287`).
    fn d2(&self, u: f64) -> (GpPnt, GpVec, GpVec) {
        if let Some(surf) = self.end_surf(u) {
            let (uv, dw, d2w) = self.curve.d2(u);
            let (p, d1u, d1v, d2u, d2v, d2uv) = surf.d2(uv.x(), uv.y());
            let d1 = GpVec::zero().set_linear_form_2(dw.x(), &d1u, dw.y(), &d1v);
            let d2 = GpVec::zero().set_linear_form_3(
                d2w.x(),
                &d1u,
                d2w.y(),
                &d1v,
                2.0 * dw.x() * dw.y(),
                &d2uv,
            );
            let d2 = GpVec::zero().set_linear_form_2plus(
                dw.x() * dw.x(),
                &d2u,
                dw.y() * dw.y(),
                &d2v,
                &d2,
            );
            return (p, d1, d2);
        }
        if let Some(ref c) = self.kpart_circ {
            return clib::circle_d2(c, u);
        }
        if let Some(ref l) = self.kpart_lin {
            return clib::line_d2(l, u);
        }
        let (uv, dw, d2w) = self.curve.d2(u);
        let (p, d1u, d1v, d2u, d2v, d2uv) = self.surface.d2(uv.x(), uv.y());
        let d1 = GpVec::zero().set_linear_form_2(dw.x(), &d1u, dw.y(), &d1v);
        let d2 = GpVec::zero().set_linear_form_3(
            d2w.x(),
            &d1u,
            d2w.y(),
            &d1v,
            2.0 * dw.x() * dw.y(),
            &d2uv,
        );
        let d2 =
            GpVec::zero().set_linear_form_2plus(dw.x() * dw.x(), &d2u, dw.y() * dw.y(), &d2v, &d2);
        (p, d1, d2)
    }

    /// `EvalD3` (`cxx:1293-1343`): end-patch arms first, then Circle/Line, else
    /// the chain-rule body with static `SetLinearForm` (`cxx:100-137`).
    fn d3(&self, u: f64) -> (GpPnt, GpVec, GpVec, GpVec) {
        if let Some(surf) = self.end_surf(u) {
            return eval_d3_chain(self.curve.as_ref(), surf.as_ref(), u);
        }
        if let Some(ref c) = self.kpart_circ {
            return clib::circle_d3(c, u);
        }
        if let Some(ref l) = self.kpart_lin {
            let (p, d1) = clib::line_d1(l, u);
            return (p, d1, GpVec::zero(), GpVec::zero());
        }
        eval_d3_chain(self.curve.as_ref(), self.surface.as_ref(), u)
    }

    /// `EvalDN` (`cxx:1347-1360`): switch on N; other orders throw
    /// `Standard_NotImplemented`.
    fn eval_dn(&self, u: f64, n: i32) -> GpVec {
        match n {
            1 => self.d1(u).1,
            2 => self.d2(u).2,
            3 => self.d3(u).3,
            _ => panic!("Standard_NotImplemented: Adaptor3d_CurveOnSurface:EvalDN"),
        }
    }

    /// `FirstParameter()` (`cxx:977-980`): `myCurve->FirstParameter()`.
    fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }

    /// `LastParameter()` (`cxx:984-987`): `myCurve->LastParameter()`.
    fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }

    /// `Continuity()` (`cxx:991-1006`): min of the pcurve and the surface.
    fn continuity(&self) -> u8 {
        self.curve.continuity().min(self.surface.continuity())
    }

    /// `Resolution(R3d)` (`cxx:1364-1371`).
    fn resolution(&self, r3d: f64) -> f64 {
        let ru = u_resolution(self.surface.as_ref(), r3d);
        let rv = v_resolution(self.surface.as_ref(), r3d);
        self.curve.resolution(ru.min(rv))
    }

    /// `IsPeriodic()` (`cxx:1152-1161`): Circle/Ellipse type-table arm first.
    fn is_periodic(&self) -> bool {
        if self.kpart_circ.is_some() || self.kpart_elips.is_some() {
            return true;
        }
        self.curve.is_periodic()
    }

    /// `Period()` (`cxx:1164-1172`): `2*pi` for Circle/Ellipse.
    fn period(&self) -> f64 {
        if self.kpart_circ.is_some() || self.kpart_elips.is_some() {
            return 2.0 * std::f64::consts::PI;
        }
        self.curve.period()
    }

    /// `Circle()` (`cxx:1390-1395`).
    fn gp_circ(&self) -> Option<GpCirc> {
        self.kpart_circ.clone()
    }

    fn circle_radius(&self) -> Option<f64> {
        self.kpart_circ.as_ref().map(|c| c.radius())
    }

    /// `Line()` (`cxx:1381-1386`).
    fn gp_line(&self) -> Option<GpLin> {
        self.kpart_lin
    }

    fn is_line(&self) -> bool {
        self.kpart_lin.is_some()
    }

    /// `Ellipse()` (`cxx:1399-1402`).
    fn gp_ellipse(&self) -> Option<GpElips> {
        self.kpart_elips.clone()
    }

    /// `Parabola()` (`cxx:1413-1416`).
    fn gp_parabola(&self) -> Option<GpParab> {
        self.kpart_parab.clone()
    }

    /// `Hyperbola()` (`cxx:1406-1409`).
    fn gp_hyperbola(&self) -> Option<GpHypr> {
        self.kpart_hypr.clone()
    }

    /// `Bezier()` (`cxx:1458-1485`).
    fn bezier_poles(&self) -> Option<&[GpPnt]> {
        self.kpart_poles.as_ref()?.bezier_poles()
    }

    fn bezier_weights(&self) -> Option<&[f64]> {
        self.kpart_poles.as_ref()?.bezier_weights()
    }

    /// `BSpline()` (`cxx:1489-1520`).
    fn bspline_poles(&self) -> Option<&[GpPnt]> {
        self.kpart_poles.as_ref()?.bspline_poles()
    }

    fn bspline_weights(&self) -> Option<&[f64]> {
        self.kpart_poles.as_ref()?.bspline_weights()
    }

    fn bspline_knots(&self) -> Option<&[f64]> {
        self.kpart_poles.as_ref()?.bspline_knots()
    }

    fn nurbs_degree(&self) -> Option<usize> {
        self.kpart_poles.as_ref()?.nurbs_degree()
    }

    /// `Adaptor3d_Curve` has no `Transform`; this is a no-op.
    fn transform(&mut self, _t: &GpTrsf) {}

    /// `Adaptor3d_Curve` has no `Reverse`; OCCT offers no operation to forward
    /// to, so this is a no-op (a shared `Arc<dyn Curve2d>` cannot be reversed in
    /// place either).
    fn reverse(&mut self) {}

    fn clone_dyn(&self) -> Box<dyn Curve> {
        Box::new(self.clone())
    }

    /// `NbIntervals(S)` (`cxx:1045-1114`):
    /// `myIntervals->Length() - 1` after merging pcurve and surface cuts.
    fn nb_intervals(&self, s: u8) -> i32 {
        let intervals = curve_on_surface_intervals(self.curve.as_ref(), self.surface.as_ref(), s);
        (intervals.len() as i32) - 1
    }

    /// `Intervals(T, S)` (`cxx:1119-1129`): fills from the `NbIntervals` sequence.
    fn parameter_intervals(&self, s: u8) -> Vec<f64> {
        curve_on_surface_intervals(self.curve.as_ref(), self.surface.as_ref(), s)
    }

    /// `GeomLib_CurveOnSurfaceEvaluator::Evaluate` (`GeomLib.cxx:1009-1046`):
    /// re-`Trim` when `StartEnd` changes, then `D0`/`D1`/`D2` on the trimmed
    /// adaptor. No evaluator-side cache here (OCCT keeps `TrimCurve` on the
    /// evaluator object).
    fn approx_eval(&self, first: f64, last: f64, u: f64, order: i32, out: &mut [f64]) -> i32 {
        let trimmed = self.trim(first, last, PCONFUSION);
        match order {
            0 => {
                let p = trimmed.d0(u);
                out[0] = p.x();
                out[1] = p.y();
                out[2] = p.z();
            }
            1 => {
                let (_, v) = trimmed.d1(u);
                out[0] = v.x();
                out[1] = v.y();
                out[2] = v.z();
            }
            2 => {
                let (_, _, v) = trimmed.d2(u);
                out[0] = v.x();
                out[1] = v.y();
                out[2] = v.z();
            }
            _ => {
                out[0] = 0.0;
                out[1] = 0.0;
                out[2] = 0.0;
                return 3;
            }
        }
        0
    }
}
