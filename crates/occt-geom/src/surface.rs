//! Abstract 3D parametric surface. Source: `Geom_Surface.hxx`
use std::sync::Arc;

use occt_core::gp::{
    GpAx1, GpCone, GpCylinder, GpDir, GpGTrsf2d, GpPln, GpPnt, GpSphere, GpTorus, GpTrsf, GpVec,
};

use crate::curve::Curve;

pub trait Surface: Send + Sync {
    fn d0(&self, u: f64, v: f64) -> GpPnt;
    fn d1(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec);
    /// `Geom_Surface::D2` — pure virtual in OCCT (`Geom_Surface.hxx`).
    ///
    /// Every concrete class supplies an analytic jet (`ElSLib::*D2`,
    /// `BSplSLib::D2`, `Geom_OffsetSurfaceUtils`, trimmed / reparam
    /// delegation). There is no finite-difference fallback in OCCT, so this
    /// trait method has no default body either.
    fn d2(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec);
    fn value(&self, u: f64, v: f64) -> GpPnt { self.d0(u, v) }
    fn u_range(&self) -> (f64, f64);
    fn v_range(&self) -> (f64, f64);
    fn is_u_periodic(&self) -> bool { false }
    fn is_v_periodic(&self) -> bool { false }
    fn continuity(&self) -> u8;
    /// `Geom_Surface::IsCNu`. `N < 0` is the range error.
    fn is_cnu(&self, n: i32) -> Result<bool, String> {
        if n < 0 {
            return Err("Geom_Surface::IsCNu: negative order".into());
        }
        Ok(smooth_is_cn(self.continuity(), n))
    }
    /// `Geom_Surface::IsCNv`.
    fn is_cnv(&self, n: i32) -> Result<bool, String> {
        if n < 0 {
            return Err("Geom_Surface::IsCNv: negative order".into());
        }
        Ok(smooth_is_cn(self.continuity(), n))
    }
    fn transform(&mut self, t: &GpTrsf);
    fn clone_dyn(&self) -> Box<dyn Surface>;
    fn transformed(&self, t: &GpTrsf) -> Box<dyn Surface> { let mut s = self.clone_dyn(); s.transform(t); s }
    /// `Geom_Surface::ParametricTransformation` (`Geom_Surface.cxx:55-59`):
    /// default identity `gp_GTrsf2d`.
    fn parametric_transformation(&self, _t: &GpTrsf) -> GpGTrsf2d {
        GpGTrsf2d::identity()
    }
    /// `STANDARD_TYPE(Geom_BSplineSurface)` — extra `BRepTools::AddUVBounds` probe.
    fn is_bspline_surface(&self) -> bool { false }
    /// `Adaptor3d_Surface::GetType() == GeomAbs_BezierSurface`
    /// (`Geom_BezierSurface`; `GeomAdaptor_Surface.cxx:480-487`).
    fn is_bezier_surface(&self) -> bool { false }
    /// `Geom_BezierSurface` poles, row-major `poles[i * n_v + j]`.
    fn bezier_control_grid(&self) -> Option<(Vec<GpPnt>, usize, usize)> { None }
    /// Flat `myWeights` plus `myURational` and `myVRational`
    /// (`Geom_BezierSurface.cxx:444-469`). `None` is a polynomial Bezier.
    fn bezier_weights(&self) -> Option<(Vec<f64>, bool, bool)> { None }
    /// Clone as `Geom_BSplineSurface` when this is one (or a Bezier converted
    /// the way `Geom_OsculatingSurface::Init` does).
    fn osculating_bspline(&self) -> Option<crate::bspline_surface::GeomBSplineSurface> {
        None
    }
    /// Borrowed `(knots_u, knots_v, deg_u, deg_v)` of the spline behind this
    /// surface, when it is a `Geom_BSplineSurface` (a trimmed / offset wrapper
    /// forwards to its basis, like [`Self::osculating_bspline`]). `None` for a
    /// `Geom_BezierSurface`, which is one span: the C0-knot tests that use this
    /// accessor can never fire on it.
    ///
    /// Same values as [`Self::osculating_bspline`], without the owned clone of
    /// the control net that the readers above the projection loop only ever
    /// inspect.
    fn bspline_knots_degrees(&self) -> Option<(&[f64], &[f64], usize, usize)> {
        None
    }
    /// `Geom_Surface::IsUClosed`.
    fn is_u_closed(&self) -> bool { self.is_u_periodic() }
    /// `Geom_Surface::IsVClosed`.
    fn is_v_closed(&self) -> bool { self.is_v_periodic() }
    /// `(RefRadius, SemiAngle)` when this is a `Geom_ConicalSurface`.
    /// Source: `Adaptor3d_Surface::GetType() == GeomAbs_Cone` then `Cone()`.
    fn cone_ref(&self) -> Option<(f64, f64)> { None }
    /// `Geom_SphericalSurface::Sphere`.
    fn gp_sphere(&self) -> Option<GpSphere> { None }
    /// `STANDARD_TYPE(Geom_ToroidalSurface)` then `Torus()`.
    fn gp_torus(&self) -> Option<GpTorus> { None }
    /// `Adaptor3d_Surface::GetType() == GeomAbs_Cylinder` then `Cylinder()`.
    fn gp_cylinder(&self) -> Option<GpCylinder> { None }
    /// `Adaptor3d_Surface::GetType() == GeomAbs_Plane` then `Plane()`.
    fn gp_pln(&self) -> Option<GpPln> { None }
    /// `Adaptor3d_Surface::GetType() == GeomAbs_Cone` then `Cone()`.
    fn gp_cone(&self) -> Option<GpCone> { None }
    /// `STANDARD_TYPE(Geom_SurfaceOfRevolution)`.
    fn is_surface_of_revolution(&self) -> bool { false }
    /// `STANDARD_TYPE(GeomPlate_Surface)`.
    ///
    /// The only RTTI test on this class is
    /// `mySurfinit->DynamicType() == STANDARD_TYPE(GeomPlate_Surface)`
    /// (`GeomPlate_Surface.cxx:99`), which decides whether `Bounds` forwards to
    /// the init surface or answers from `SetBounds`.
    fn as_plate_surface(&self) -> Option<&crate::geom_plate::PlateSurface> { None }
    /// `STANDARD_TYPE(Geom_OffsetSurface)`.
    fn is_offset_surface(&self) -> bool { false }
    /// `Geom_OffsetSurface::BasisSurface`.
    fn offset_basis_surface(&self) -> Option<Arc<dyn Surface>> { None }
    /// `Geom_OffsetSurface::Offset`.
    fn offset_distance(&self) -> Option<f64> { None }
    /// `Geom_OffsetSurface::Surface` (`Geom_OffsetSurface.cxx:867-992`): the
    /// equivalent non-offset surface, when the basis has one.
    fn offset_equivalent_surface(&self) -> Option<Arc<dyn Surface>> { None }
    /// `STANDARD_TYPE(Geom_RectangularTrimmedSurface)` then `BasisSurface()`.
    fn rectangular_trimmed_basis(&self) -> Option<Arc<dyn Surface>> { None }
    /// The `Geom_RectangularTrimmedSurface` trim state
    /// `(U1, U2, V1, V2, IsUTrimmed, IsVTrimmed)`, the equivalent of the
    /// `occ::down_cast<Geom_RectangularTrimmedSurface>` reads the one-parameter
    /// constructor makes before merging (`Geom_RectangularTrimmedSurface.cxx`
    /// `Geom_RectangularTrimmedSurface(S, Param1, Param2, UTrim, Sense)`).
    /// `None` for every other surface.
    fn rectangular_trimmed_spec(&self) -> Option<(f64, f64, f64, f64, bool, bool)> { None }
    /// `Geom_Surface::UReversed` — a copy of the same dynamic type whose U
    /// parametrisation is reversed.
    ///
    /// **UNPORTED** for the surface classes without a branch here: OCCT defines
    /// it on every `Geom_Surface` (the five elementary surfaces return a copy
    /// with `UReverse()` applied — `gp_Pln.hxx:101` uses `XReverse`, every other
    /// elementary surface `YReverse`, `gp_Cylinder.hxx:86`;
    /// `Geom_BSplineSurface::UReverse` reverses the poles and knots in U
    /// (`Geom_BSplineSurface_1.cxx:1572-1592`), ported for a non-periodic U only;
    /// `Geom_SurfaceOfRevolution::UReverse` reverses the axis direction;
    /// `Geom_SurfaceOfLinearExtrusion::UReverse` reverses the basis curve;
    /// `Geom_OffsetSurface::UReverse` U-reverses the basis and negates the
    /// offset. `None` means the
    /// caller cannot take `BRepToIGES_BRShell::TransferFace`'s REVERSED branch
    /// (`BRepToIGES_BRShell.cxx:135-141`) for this surface.
    fn u_reversed(&self) -> Option<Arc<dyn Surface>> { None }

    /// `Geom_Surface::VReversed` — the V mirror of [`Surface::u_reversed`]
    /// (`Geom_Surface.cxx:42-48` = `Copy()` + `VReverse()`), i.e. a copy of the
    /// same dynamic type whose V parametrisation is reversed.
    /// `None` means the concrete type has no ported V-reverse branch.
    fn v_reversed(&self) -> Option<Arc<dyn Surface>> { None }

    /// `Geom_Surface::UReversedParameter` — the U on the *U-reversed* surface
    /// that corresponds to `u`, i.e. `UReversed()->Value(u, v) ==
    /// Value(UReversedParameter(u), v)` (`Geom_Surface.hxx:94-105`).
    ///
    /// The default is the identity, which is only correct for the surface types
    /// that have not been given a branch here. Every class that returns
    /// `Some` from [`Surface::u_reversed`] overrides it, and it is only read on
    /// that path, so the default is unreachable in practice.
    fn u_reversed_parameter(&self, u: f64) -> f64 { u }

    /// `Geom_Surface::VReversedParameter` (`Geom_Surface.hxx:114-125`), the V
    /// mirror of [`Surface::u_reversed_parameter`].
    fn v_reversed_parameter(&self, v: f64) -> f64 { v }
    /// `STANDARD_TYPE(Geom_SurfaceOfLinearExtrusion)`.
    fn is_surface_of_linear_extrusion(&self) -> bool { false }
    /// `Geom_Surface::UIso`: for an analytic surface the partner is
    /// `GeomAdaptor_Surface::UIso` (`GeomAdaptor_Surface.cxx`) over
    /// `Geom_Plane::UIso` / `Geom_CylindricalSurface::UIso` /
    /// `Geom_ConicalSurface::UIso` / `Geom_SphericalSurface::UIso` /
    /// `Geom_ToroidalSurface::UIso`; for a parametric patch it is
    /// `Geom_BSplineSurface::UIso` / `Geom_BezierSurface::UIso`.
    fn u_iso_curve(&self, _u: f64) -> Option<Arc<dyn Curve>> { None }
    /// `Geom_Surface::VIso`; the mirror of [`Surface::u_iso_curve`].
    fn v_iso_curve(&self, _v: f64) -> Option<Arc<dyn Curve>> { None }
    /// `Geom_Surface::UPeriod`.
    fn u_period(&self) -> f64 {
        let (a, b) = self.u_range();
        if a.is_finite() && b.is_finite() { (b - a).abs() } else { 0.0 }
    }
    /// `Geom_Surface::VPeriod`.
    fn v_period(&self) -> f64 {
        let (a, b) = self.v_range();
        if a.is_finite() && b.is_finite() { (b - a).abs() } else { 0.0 }
    }
    /// `Adaptor3d_Surface::NbUPoles` (Bezier / BSpline). Default 2 so
    /// `NbPoles - 1` is a single interval.
    fn nb_u_poles(&self) -> i32 { 2 }

    /// `Geom_BSplineSurface::Poles()` — the pole grid, U-major (`[u][v]`).
    /// Needed by the IGES/STEP writers, which emit the poles as data
    /// (`GeomToIGES_GeomSurface::TransferBSplineSurface`).
    fn bspline_surface_poles(&self) -> Option<&[Vec<GpPnt>]> { None }

    /// The **flat** U knot sequence, `Geom_BSplineSurface::Knots()` /
    /// `myUFlatKnots` — every knot repeated by its multiplicity, plus the wrap
    /// knots a periodic direction carries at both ends. Callers that emulate an
    /// OCCT API reading `UKnots()` / `NbUKnots()` must use
    /// [`Self::bspline_surface_uknots_window`] instead.
    fn bspline_surface_uknots(&self) -> Option<&[f64]> { None }

    /// The **flat** V knot sequence, `Geom_BSplineSurface::Knots()` /
    /// `myVFlatKnots`; see [`Self::bspline_surface_uknots`].
    fn bspline_surface_vknots(&self) -> Option<&[f64]> { None }

    /// `Geom_BSplineSurface::UKnots()` — OCCT's `myUKnots`: the distinct-knot
    /// **window**. For a periodic direction the window excludes the wrap knots
    /// of the flat sequence, so this is not the distinct-value set of
    /// [`Self::bspline_surface_uknots`]. `NbUKnots()` is its length.
    fn bspline_surface_uknots_window(&self) -> Option<&[f64]> { None }

    /// `Geom_BSplineSurface::VKnots()` — OCCT's `myVKnots`; see
    /// [`Self::bspline_surface_uknots_window`]. `NbVKnots()` is its length.
    fn bspline_surface_vknots_window(&self) -> Option<&[f64]> { None }

    /// `Geom_BSplineSurface::Weights()`; `None` for a non-rational surface
    /// (`Geom_BSplineSurface::IsRational() == false`), whose weights are all 1.
    fn bspline_surface_weights(&self) -> Option<&[Vec<f64>]> { None }
    /// `Geom_BSplineSurface::IsURational()` / `IsVRational()`. `None` for a
    /// non-B-spline surface. Note these are the per-direction flags, not
    /// `IsRational()` (their disjunction): `IntPatch_HInterTool::NbSamplesU/V`
    /// (`IntPatch_HInterTool.cxx:90-95`, `:50-55`) doubles the sample count only
    /// when the *corresponding* direction is polynomial.
    fn bspline_rational_flags(&self) -> Option<(bool, bool)> { None }
    /// `Adaptor3d_Surface::NbVPoles`.
    fn nb_v_poles(&self) -> i32 { 2 }
    /// `Adaptor3d_Surface::NbUIntervals`. Default one span.
    fn nb_u_intervals(&self, _continuity: u8) -> i32 { 1 }
    /// `Adaptor3d_Surface::NbVIntervals`.
    fn nb_v_intervals(&self, _continuity: u8) -> i32 { 1 }
    /// `Adaptor3d_Surface::UIntervals` including the range ends.
    fn u_intervals(&self, _continuity: u8) -> Vec<f64> {
        let (a, b) = self.u_range();
        vec![a, b]
    }
    /// `Adaptor3d_Surface::VIntervals` including the range ends.
    fn v_intervals(&self, _continuity: u8) -> Vec<f64> {
        let (a, b) = self.v_range();
        vec![a, b]
    }
    /// `Adaptor3d_Surface::UDegree` (Bezier / BSpline). Default 1.
    fn u_degree(&self) -> i32 { 1 }
    /// `Adaptor3d_Surface::VDegree` (Bezier / BSpline). Default 1.
    fn v_degree(&self) -> i32 { 1 }
    /// `Adaptor3d_Surface::BasisCurve` on `Geom_SurfaceOfRevolution`.
    fn revolution_basis_curve(&self) -> Option<Arc<dyn Curve>> { None }
    /// `Adaptor3d_Surface::AxeOfRevolution` on `Geom_SurfaceOfRevolution`.
    fn revolution_axis(&self) -> Option<GpAx1> { None }
    /// `Adaptor3d_Surface::BasisCurve` on `Geom_SurfaceOfLinearExtrusion`.
    fn extrusion_basis_curve(&self) -> Option<Arc<dyn Curve>> { None }
    /// `Geom_SweptSurface::Direction` of a `Geom_SurfaceOfLinearExtrusion`.
    fn extrusion_direction(&self) -> Option<GpDir> { None }
    /// `Geom_BSplineSurface::Resolution` / `GeomAdaptor_Surface::UResolution`
    /// + `VResolution`. `None` falls back to a finite-difference estimate.
    fn uv_resolution(&self, _r3d: f64) -> Option<(f64, f64)> { None }
    /// `Geom_Surface::EvalDN` (`Geom_Surface.hxx:260`, pure virtual).
    /// Default is the unported arm (zero). `GeomBSplineSurface` overrides.
    fn eval_dn(&self, _u: f64, _v: f64, _nu: i32, _nv: i32) -> GpVec {
        GpVec::new(0.0, 0.0, 0.0)
    }
    /// `EvalDN` for `GeomConvert_ApproxSurface_Eval` case 4.
    /// The zero `eval_dn` default is not a derivative.
    fn try_eval_dn(&self, _u: f64, _v: f64, _nu: i32, _nv: i32) -> Result<GpVec, String> {
        Err("UNPORTED Geom_Surface::EvalDN".into())
    }
    /// `Adaptor3d_Surface::D3` (`Adaptor3d_Surface.hxx:141-147`, dispatched by
    /// `GeomAdaptor_Surface::D3` `GeomAdaptor_Surface.cxx:1178-1280`).
    ///
    /// The five elementary surfaces go through `ElSLib::*D3`
    /// (`ElSLib.cxx:1147-1543`, ported in
    /// [`occt_core::elib::surface_eval_d3`]); every other surface goes through
    /// `Geom_Surface::EvalD3` ([`Surface::try_eval_dn`]) for the four third
    /// derivatives and reuses [`Surface::d2`] for the lower orders.
    ///
    /// `None` is the arm where OCCT has a real `EvalD3` and the port has none
    /// (a surface type whose `EvalDN` is not translated). OCCT has no failure
    /// here, so callers must treat `None` as `UNPORTED`, never as zero.
    fn d3(&self, u: f64, v: f64) -> Option<crate::surface_d3::SurfD3> {
        use crate::surface_d3 as sd;
        if let Some(basis) = self.rectangular_trimmed_basis() {
            // `Geom_RectangularTrimmedSurface::EvalD3` delegates unchanged.
            return basis.d3(u, v);
        }
        if let Some(pl) = self.gp_pln() {
            return Some(sd::plane_d3(&pl, u, v));
        }
        if let Some(cy) = self.gp_cylinder() {
            return Some(sd::cylinder_d3(&cy, u, v));
        }
        if let Some(co) = self.gp_cone() {
            return Some(sd::cone_d3(&co, u, v));
        }
        if let Some(sp) = self.gp_sphere() {
            return Some(sd::sphere_d3(&sp, u, v));
        }
        if let Some(to) = self.gp_torus() {
            return Some(sd::torus_d3(&to, u, v));
        }
        let (point, d1u, d1v, d2u, d2v, d2uv) = self.d2(u, v);
        Some(sd::SurfD3 {
            point,
            d1u,
            d1v,
            d2u,
            d2v,
            d2uv,
            d3u: self.try_eval_dn(u, v, 3, 0).ok()?,
            d3v: self.try_eval_dn(u, v, 0, 3).ok()?,
            d3_uuv: self.try_eval_dn(u, v, 2, 1).ok()?,
            d3_uvv: self.try_eval_dn(u, v, 1, 2).ok()?,
        })
    }
    /// Case 3 stores `DN(2,1)` (`D3UUV`) or `DN(1,2)` (`D3UVV`).
    /// Offset overrides this with `EvaluateD3`.
    fn try_eval_d3_uv(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<GpVec, String> {
        self.try_eval_dn(u, v, nu, nv)
    }
}

/// `IsCN` from a `GeomAbs_Shape` smoothness (`Geom_BSplineSurface_1.cxx:55-75`).
pub(crate) fn smooth_is_cn(shape: u8, n: i32) -> bool {
    match shape {
        6 => true,
        0 | 1 => n <= 0,
        2 | 3 => n <= 1,
        4 => n <= 2,
        5 => n <= 3,
        _ => false,
    }
}
