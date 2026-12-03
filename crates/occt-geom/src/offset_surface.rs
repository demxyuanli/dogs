//! Offset 3D surface. Source: `Geom_OffsetSurface.hxx`
//!
//! The offset surface at `(u, v)` is the basis surface point displaced along
//! its unit normal by the signed offset: `d0 = basis.d0 + offset * n`.
//! First partials follow `Geom_OffsetSurfaceUtils::EvaluateD1`.
//! `EvalD3` and `EvalDN` follow `EvaluateD3` (`pxx:1427`) and `EvaluateDN`
//! (`pxx:1637`). `mmapptt_` orders -1, 0, 1, and 2 are ported.
//! `mmfmtb1_` transposes the IsoU tables (`AdvApp2Var_ApproxF2var.cxx:5634`).
//! `MakeApprox` stays on one 3D subspace (`AdvApp2Var_Iso.cxx:122`).
//! The rational Bezier `Segment` arm runs when weights are stored
//! (`Geom_BezierSurface.cxx:961`). `EvalD0`, `EvalD1`, `EvalD2`, and `EvalDN` use the rational B-spline
//! evaluator (`Geom_BezierSurface.cxx:1425`). `UIso` and `VIso` call
//! `BSplSLib::Iso` (`Geom_BezierSurface.cxx:1776`). A trimmed rational
//! Bezier becomes a rational B-spline (`GeomConvert_1.cxx:714`).
//! Curve `Segment` trims weights with the poles (`Geom_BezierCurve.cxx:395`).
//! `SetWeight` turns a curve or surface rational (`Geom_BezierCurve.cxx:455`,
//! `Geom_BezierSurface.cxx:1179`). `SetWeightCol` and `SetWeightRow`
//! rewrite one column or a row span (`Geom_BezierSurface.cxx:1219`,
//! `:1262`). `UReverse` and `VReverse` swap poles and weights
//! (`:1305`, `:1352`). `ExchangeUV` transposes poles and weights
//! (`Geom_BezierSurface.cxx:490`). `Increase` elevates degree through
//! `BSplSLib::IncreaseDegree` (`:532`). Insert and remove pole columns
//! and rows (`Geom_BezierSurface.cxx:652-937`). `SetPole` and column/row
//! setters (`:1047-1175`). Weighted construction (`:416`). Curve
//! `Increase`, insert/remove poles, and `Reverse`
//! (`Geom_BezierCurve.cxx:141`, `:210`, `:298`, `:352`).
use std::sync::Arc;

use occt_core::gp::{GpCone, GpCylinder, GpPnt, GpSphere, GpTorus, GpTrsf, GpVec};
use occt_core::precision::{Precision, APPROXIMATION, RESOLUTION};

use crate::adv_approx::ApproxAFunction3d;
use crate::bspline_curve::GeomBSplineCurve;
use crate::cone::GeomCone;
use crate::curve::Curve;
use crate::cylinder::GeomCylinder;
use crate::offset_surface_eval_dn::{evaluate_d2, evaluate_d3, evaluate_dn};
use crate::offset_surface_utils::{evaluate_d0, evaluate_d1};
use crate::osculating_surface::{OsculatingSurface, OSCULATING_TOL};
use occt_core::precision::ANGULAR;
use crate::plane::GeomPlane;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::torus::GeomTorus;

/// `GeomAdaptor_Surface` Offset interval shape (`cxx:664-682`).
fn offset_interval_continuity(s: u8) -> u8 {
    match s {
        0 => 2,
        2 => 4,
        4 => 5,
        _ => 6,
    }
}

fn is_elementary_surface(s: &dyn Surface) -> bool {
    s.gp_pln().is_some()
        || s.gp_cylinder().is_some()
        || s.gp_cone().is_some()
        || s.gp_sphere().is_some()
        || s.gp_torus().is_some()
}

/// Surface obtained by offsetting a basis surface along its normals by a
/// constant signed distance. Source: `Geom_OffsetSurface.hxx`.
#[derive(Clone)]
pub struct GeomOffsetSurface {
    basis: Arc<dyn Surface>,
    offset: f64,
    osc: OsculatingSurface,
    /// `myBasisSurfContinuity` (`Geom_OffsetSurface.hxx:377`), read back by
    /// `GetBasisSurfContinuity` (`hxx:365`). `SetBasisSurface` raises it to
    /// `GeomAbs_G1` when the C0 probe passes (`cxx:197`), so it is stored
    /// rather than re-derived from the basis.
    basis_continuity: u8,
}

impl GeomOffsetSurface {
    /// Wraps `basis` offset by the signed `distance` along the basis normal.
    ///
    /// This is the `isNotCheckC0 = true` form of
    /// `Geom_OffsetSurface::SetBasisSurface` (`Geom_OffsetSurface.cxx:143-268`),
    /// i.e. the C0 basis test is skipped. OCCT only reaches that form from
    /// `Geom_RectangularTrimmedSurface.cxx:107` / `:139` and
    /// `GeomTools_SurfaceSet.cxx:1092`; every other construction site uses the
    /// two-argument constructor, which **does** check. Call [`Self::try_new`]
    /// with `is_not_check_c0 = false` to run the check.
    ///
    /// Unlike [`Self::try_new`] this form keeps `basis` as given: it does not
    /// strip trimmed / offset wrappers nor accumulate a nested offset.
    pub fn new(basis: Arc<dyn Surface>, distance: f64) -> Self {
        let basis_continuity = basis.continuity();
        let osc = OsculatingSurface::new(basis.clone(), OSCULATING_TOL);
        Self {
            basis,
            offset: distance,
            osc,
            basis_continuity,
        }
    }

    /// `Geom_OffsetSurface::SetBasisSurface` (`Geom_OffsetSurface.cxx:143-268`).
    ///
    /// `is_not_check_c0` is OCCT's third constructor argument, forwarded as
    /// `allowC0` by `BRepOffset::Surface` (`BRepOffset.cxx:198`). With `false`
    /// a basis that is only `GeomAbs_C0` is rejected with
    /// `Standard_ConstructionError("Offset with no C1 Surface")` unless the
    /// revolution / extrusion generator curve turns out to be `G1`.
    ///
    /// Three structural effects beyond the check, all from the same routine:
    /// * a `Geom_RectangularTrimmedSurface` basis is replaced by its basis,
    ///   re-trimmed to the *input* window (`cxx:247-250`);
    /// * a `Geom_OffsetSurface` basis is replaced by its basis and its offset
    ///   is accumulated into the returned distance (`cxx:166-171`);
    /// * `continuity` is that of the stripped basis (`cxx:174`).
    pub fn try_new(
        basis: Arc<dyn Surface>,
        distance: f64,
        is_not_check_c0: bool,
    ) -> Result<Self, String> {
        // `cxx:148`: the window is read from the surface as passed in, before
        // the wrappers are stripped.
        let (u1, u2) = basis.u_range();
        let (v1, v2) = basis.v_range();
        // `cxx:150-171`: strip trimmed / offset wrappers, accumulating the
        // offsets. `isTrimmed` only records that at least one trim was seen.
        let mut checking: Arc<dyn Surface> = Arc::from(basis.clone_dyn());
        let mut offset = distance;
        let mut is_trimmed = false;
        loop {
            if let Some(inner) = checking.rectangular_trimmed_basis() {
                checking = inner;
                is_trimmed = true;
                continue;
            }
            if let Some(inner) = checking.offset_basis_surface() {
                offset += checking.offset_distance().unwrap_or(0.0);
                checking = inner;
                continue;
            }
            break;
        }
        // `cxx:174`: `myBasisSurfContinuity = aCheckingSurf->Continuity()`.
        let mut continuity = checking.continuity();
        let mut is_c0 = !is_not_check_c0 && continuity == 0;
        // `cxx:178-245`: the basis must be at least C1.
        if is_c0 {
            // `cxx:180-211`: a revolution / extrusion basis is probed through
            // its generator curve, with trimmed / offset wrappers stripped.
            let mut a_curve = checking
                .revolution_basis_curve()
                .or_else(|| checking.extrusion_basis_curve());
            if let Some(mut cur) = a_curve.take() {
                loop {
                    if cur.is_geom_trimmed() {
                        match cur.untrimmed_basis() {
                            Some((inner, _, _)) => {
                                cur = inner;
                                continue;
                            }
                            None => break,
                        }
                    }
                    if let Some((inner, _)) = cur.offset_curve() {
                        cur = inner;
                        continue;
                    }
                    break;
                }
                a_curve = Some(cur);
            }
            // `cxx:213-218`.
            let a_u_iso = (u1 + u2) / 2.0;
            let a_v_iso = (v1 + v2) / 2.0;
            let curv1 = match a_curve {
                Some(c) => Some(c),
                None => checking.u_iso_curve(a_u_iso),
            };
            let curv2 = checking.v_iso_curve(a_v_iso);
            // `cxx:219-233`. `IsKind(Geom_BSplineCurve)` is the class test, not
            // the dynamic type: a trimmed or offset wrapper of a B-spline is
            // *not* probed here.
            let is_u_g1 = match curv1.as_deref().and_then(|c| c.as_bspline_curve()) {
                // `cxx:224`: the U-iso runs along V, so it is checked on (Vf, Vl).
                Some(bc) => bc.is_g1(v1, v2, ANGULAR),
                None => true,
            };
            let is_v_g1 = match curv2.as_deref().and_then(|c| c.as_bspline_curve()) {
                // `cxx:230`: the V-iso runs along U.
                Some(bc) => bc.is_g1(u1, u2, ANGULAR),
                None => true,
            };
            // `cxx:235-238`.
            if is_u_g1 && is_v_g1 {
                // `GeomAbs_G1` ordinal.
                continuity = 1;
                is_c0 = false;
            }
            // `cxx:240-243`.
            if is_c0 {
                return Err("Offset with no C1 Surface".into());
            }
        }
        // `cxx:247-255`.
        let basis_surf: Arc<dyn Surface> = if is_trimmed {
            Arc::new(GeomRectangularTrimmedSurface::uv(checking, u1, u2, v1, v2)?)
        } else {
            checking
        };
        // `cxx:258-267`: the osculating probe is built for a B-spline or Bezier
        // basis and is *not* gated by `allowC0`. The port's probe is inert for
        // every other type, so it is built unconditionally.
        let osc = OsculatingSurface::new(basis_surf.clone(), OSCULATING_TOL);
        Ok(Self {
            basis: basis_surf,
            offset,
            osc,
            basis_continuity: continuity,
        })
    }

    /// `Geom_OffsetSurface::GetBasisSurfContinuity` (`Geom_OffsetSurface.hxx:365`).
    pub fn basis_surface_continuity(&self) -> u8 {
        self.basis_continuity
    }


    /// The basis surface.
    pub fn basis_surface(&self) -> &Arc<dyn Surface> {
        &self.basis
    }

    /// The signed offset distance.
    pub fn offset(&self) -> f64 {
        self.offset
    }

    /// `Geom_OffsetSurface::Surface` (`Geom_OffsetSurface.cxx:867-992`): the
    /// equivalent non-offset surface when the basis is a canonical surface, a
    /// null offset, or a trimmed canonical surface. `None` when no equivalent
    /// exists.
    pub fn equivalent_surface(&self) -> Option<Arc<dyn Surface>> {
        const TOL: f64 = Precision::CONFUSION;
        // `.cxx:870-873`: no offset - the basis is the answer.
        if self.offset == 0.0 {
            return Some(self.basis.clone());
        }
        // `.cxx:882-896`: a trimmed basis contributes its basis and its window.
        let (base, window) = match self.basis.rectangular_trimmed_basis() {
            Some(b) => {
                let (u1, u2) = self.basis.u_range();
                let (v1, v2) = self.basis.v_range();
                (b, Some((u1, u2, v1, v2)))
            }
            None => (self.basis.clone(), None),
        };
        let result: Option<Arc<dyn Surface>> = if let Some(pln) = base.gp_pln() {
            // `.cxx:900-907`: translate along the plane normal.
            let dir = pln.position().direction();
            let t = GpVec::new(dir.x(), dir.y(), dir.z()).multiplied_scalar(self.offset);
            Some(Arc::new(GeomPlane::new(pln.translated_vec(&t))))
        } else if let Some(cyl) = base.gp_cylinder() {
            // `.cxx:908-925`: radius carries the offset; a negative radius
            // reverses the X direction to flip the normal sense.
            let mut axis = cyl.position();
            let sign = if axis.is_direct() { 1.0 } else { -1.0 };
            let radius = cyl.radius() + sign * self.offset;
            if radius >= TOL {
                GpCylinder::new(axis, radius)
                    .ok()
                    .map(|c| Arc::new(GeomCylinder::new(c)) as Arc<dyn Surface>)
            } else if radius <= -TOL {
                axis.x_reverse();
                GpCylinder::new(axis, -radius)
                    .ok()
                    .map(|c| Arc::new(GeomCylinder::new(c)) as Arc<dyn Surface>)
            } else {
                None
            }
        } else if let Some(cone) = base.gp_cone() {
            // `.cxx:926-945`: the reference radius moves by the offset
            // projection, the apex slides along the axis.
            let mut axis = cone.position();
            let sign = if axis.is_direct() { 1.0 } else { -1.0 };
            let alpha = cone.semi_angle();
            let radius = cone.radius() + sign * self.offset * alpha.cos();
            if radius >= 0.0 {
                let dir = axis.direction();
                let dz = -sign * self.offset * alpha.sin();
                axis.translate_vec(&GpVec::new(dir.x() * dz, dir.y() * dz, dir.z() * dz));
                GpCone::new(axis, radius, alpha)
                    .ok()
                    .map(|c| Arc::new(GeomCone::new(c)) as Arc<dyn Surface>)
            } else {
                None
            }
        } else if let Some(sph) = base.gp_sphere() {
            // `.cxx:946-963`: a negative radius reverses both X and Z.
            let mut axis = *sph.position();
            let sign = if axis.is_direct() { 1.0 } else { -1.0 };
            let radius = sph.radius + sign * self.offset;
            if radius >= TOL {
                GpSphere::new(axis, radius)
                    .ok()
                    .map(|c| Arc::new(GeomSphere::new(c)) as Arc<dyn Surface>)
            } else if radius <= -TOL {
                axis.x_reverse();
                axis.z_reverse();
                GpSphere::new(axis, -radius)
                    .ok()
                    .map(|c| Arc::new(GeomSphere::new(c)) as Arc<dyn Surface>)
            } else {
                None
            }
        } else if let Some(tor) = base.gp_torus() {
            // `.cxx:964-985`: only a non-self-intersecting torus has an
            // equivalent; a negative minor radius reverses X.
            let major = tor.major_radius();
            let mut axis = *tor.position();
            let sign = if axis.is_direct() { 1.0 } else { -1.0 };
            let minor = tor.minor_radius() + sign * self.offset;
            if minor >= TOL && minor <= major {
                GpTorus::new(axis, major, minor)
                    .ok()
                    .map(|c| Arc::new(GeomTorus::new(c)) as Arc<dyn Surface>)
            } else if minor <= -TOL && -minor <= major {
                axis.x_reverse();
                GpTorus::new(axis, major, -minor)
                    .ok()
                    .map(|c| Arc::new(GeomTorus::new(c)) as Arc<dyn Surface>)
            } else {
                None
            }
        } else {
            None
        };
        // `.cxx:986-990`: re-trim the equivalent to the basis window.
        match (result, window) {
            (Some(s), Some((u1, u2, v1, v2))) => {
                GeomRectangularTrimmedSurface::uv(s, u1, u2, v1, v2)
                    .ok()
                    .map(|t| Arc::new(t) as Arc<dyn Surface>)
            }
            (r, _) => r,
        }
    }

    /// `Geom_OffsetSurface::UIso` (`Geom_OffsetSurface.cxx:601-652`).
    ///
    /// OCCT first takes `directRepSurface` / `Surface()` (equivalent non-offset
    /// surface). A plane offset therefore returns the translated plane's
    /// `UIso` (a `Geom_Line`). Only when no equivalent exists does it use the
    /// extrusion translation arm or `AdvApprox` B-spline.
    pub fn u_iso(&self, uu: f64) -> Option<Arc<dyn Curve>> {
        if let Some(equiv) = self.equivalent_surface() {
            return equiv.u_iso_curve(uu);
        }
        if self.basis.is_surface_of_linear_extrusion() {
            return self.u_iso_extrusion(uu);
        }
        self.approx_iso(true, uu)
    }

    /// `Geom_OffsetSurface::VIso` (`Geom_OffsetSurface.cxx:657-687`).
    pub fn v_iso(&self, vv: f64) -> Option<Arc<dyn Curve>> {
        if let Some(equiv) = self.equivalent_surface() {
            return equiv.v_iso_curve(vv);
        }
        self.approx_iso(false, vv)
    }

    /// Extrusion arm of `UIso` (`cxx:607-623`).
    fn u_iso_extrusion(&self, uu: f64) -> Option<Arc<dyn Curve>> {
        let l = self.basis.u_iso_curve(uu)?;
        let (_, d1u, d1v) = self.basis.d1(uu, 0.0);
        let mut dir = d1u.crossed(&d1v);
        if dir.square_magnitude() < RESOLUTION {
            return Some(l);
        }
        dir.normalize();
        dir = GpVec::new(
            dir.x() * self.offset,
            dir.y() * self.offset,
            dir.z() * self.offset,
        );
        Some(Arc::from(l.translated(&dir)))
    }

    fn approx_iso(&self, u_iso: bool, iso_par: f64) -> Option<Arc<dyn Curve>> {
        let (first, last) = if u_iso {
            self.v_range()
        } else {
            self.u_range()
        };
        if !first.is_finite() || !last.is_finite() {
            return None;
        }
        let surf = self.clone();
        let eval = |_a: f64, _b: f64, t: f64, deriv: i32, out: &mut [f64]| -> i32 {
            if deriv == 0 {
                let p = if u_iso {
                    surf.d0(iso_par, t)
                } else {
                    surf.d0(t, iso_par)
                };
                out[0] = p.x();
                out[1] = p.y();
                out[2] = p.z();
            } else {
                let (_, du, dv) = if u_iso {
                    surf.d1(iso_par, t)
                } else {
                    surf.d1(t, iso_par)
                };
                let d = if u_iso { dv } else { du };
                out[0] = d.x();
                out[1] = d.y();
                out[2] = d.z();
            }
            0
        };
        let approx =
            ApproxAFunction3d::approx_c1(first, last, 14, 100, APPROXIMATION, &eval).ok()?;
        if !approx.done && !approx.has_result {
            return None;
        }
        GeomBSplineCurve::from_poles_knots_mults(
            approx.poles,
            approx.knots,
            approx.mults,
            approx.degree.max(0) as usize,
        )
        .ok()
        .map(|c| Arc::new(c) as Arc<dyn Curve>)
    }
}

impl Surface for GeomOffsetSurface {
    fn d0(&self, u: f64, v: f64) -> GpPnt {
        // `Geom_OffsetSurfaceUtils::EvaluateD0` (`pxx:586-783`).
        let (p, d1u, d1v) = self.basis.d1(u, v);
        evaluate_d0(
            u,
            v,
            self.basis.as_ref(),
            self.offset,
            Some(&self.osc),
            p,
            d1u,
            d1v,
        )
        .expect("Geom_UndefinedValue: Geom_OffsetSurface::EvalD0")
    }

    fn d1(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec) {
        // `Geom_OffsetSurfaceUtils::EvaluateD1` (`pxx:804-1095`).
        let (p, d1u, d1v, d2u, d2v, d2uv) = self.basis.d2(u, v);
        evaluate_d1(
            u,
            v,
            self.basis.as_ref(),
            self.offset,
            Some(&self.osc),
            p,
            d1u,
            d1v,
            d2u,
            d2v,
            d2uv,
        )
        .expect("Geom_UndefinedDerivative: Geom_OffsetSurface::EvalD1")
    }

    /// `Geom_OffsetSurface::EvalD2` (`Geom_OffsetSurface.cxx:392-424`) through
    /// `Geom_OffsetSurfaceUtils::EvaluateD2` (`pxx:1138-1404`).
    fn d2(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec) {
        let r = evaluate_d2(u, v, self.basis.as_ref(), self.offset, Some(&self.osc))
            .expect("Geom_UndefinedDerivative: Geom_OffsetSurface::EvalD2");
        (r.point, r.d1u, r.d1v, r.d2u, r.d2v, r.d2uv)
    }

    fn u_range(&self) -> (f64, f64) {
        self.basis.u_range()
    }

    fn v_range(&self) -> (f64, f64) {
        self.basis.v_range()
    }

    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }

    fn u_period(&self) -> f64 {
        self.basis.u_period()
    }

    fn v_period(&self) -> f64 {
        self.basis.v_period()
    }

    fn continuity(&self) -> u8 {
        // `Geom_OffsetSurface::Continuity` (`cxx:320-334`).
        match self.basis.continuity() {
            4 => 2,
            5 => 4,
            6 => 6,
            _ => 0,
        }
    }

    /// `Geom_OffsetSurface::IsCNu` (`cxx:692-696`): the basis at order `N + 1`.
    fn is_cnu(&self, n: i32) -> Result<bool, String> {
        if n < 0 {
            return Err("Geom_OffsetSurface::IsCNu: Geom_OffsetSurface.cxx:694".into());
        }
        self.basis.is_cnu(
            n.checked_add(1).ok_or_else(|| {
                "Geom_OffsetSurface::IsCNu: Geom_OffsetSurface.cxx:695".to_string()
            })?,
        )
    }

    /// `Geom_OffsetSurface::IsCNv` (`cxx:700-704`).
    fn is_cnv(&self, n: i32) -> Result<bool, String> {
        if n < 0 {
            return Err("Geom_OffsetSurface::IsCNv: Geom_OffsetSurface.cxx:702".into());
        }
        self.basis.is_cnv(
            n.checked_add(1).ok_or_else(|| {
                "Geom_OffsetSurface::IsCNv: Geom_OffsetSurface.cxx:703".to_string()
            })?,
        )
    }

    /// `Geom_OffsetSurface::Transform` (`cxx:838-844`).
    fn transform(&mut self, t: &GpTrsf) {
        let mut basis = self.basis.clone_dyn();
        basis.transform(t);
        self.basis = Arc::from(basis);
        self.offset *= t.scale_factor();
        self.osc = OsculatingSurface::new(self.basis.clone(), OSCULATING_TOL);
    }

    /// `Geom_OffsetSurface::ParametricTransformation` (`cxx:860-863`).
    fn parametric_transformation(&self, t: &GpTrsf) -> occt_core::gp::GpGTrsf2d {
        self.basis.parametric_transformation(t)
    }

    fn clone_dyn(&self) -> Box<dyn Surface> {
        Box::new(self.clone())
    }

    fn is_offset_surface(&self) -> bool {
        true
    }

    fn offset_basis_surface(&self) -> Option<Arc<dyn Surface>> {
        Some(self.basis.clone())
    }

    fn offset_distance(&self) -> Option<f64> {
        Some(self.offset)
    }

    fn offset_equivalent_surface(&self) -> Option<Arc<dyn Surface>> {
        self.equivalent_surface()
    }

    /// `Geom_OffsetSurface::IsUClosed` (`cxx:735-798`).
    fn is_u_closed(&self) -> bool {
        if let Some(base) = self.basis.rectangular_trimmed_basis() {
            let supported = is_elementary_surface(base.as_ref())
                || base.is_surface_of_revolution()
                || base
                    .extrusion_basis_curve()
                    .is_some_and(|c| c.gp_circ().is_some() || c.gp_ellipse().is_some());
            return supported && self.basis.is_u_closed();
        }
        if is_elementary_surface(self.basis.as_ref()) {
            self.basis.is_u_closed()
        } else if self.basis.is_surface_of_revolution() {
            true
        } else {
            self.basis
                .extrusion_basis_curve()
                .is_some_and(|c| c.gp_circ().is_some() || c.gp_ellipse().is_some())
        }
    }

    /// `Geom_OffsetSurface::IsVClosed` (`cxx:802-834`).
    fn is_v_closed(&self) -> bool {
        if let Some(base) = self.basis.rectangular_trimmed_basis() {
            return is_elementary_surface(base.as_ref()) && self.basis.is_v_closed();
        }
        is_elementary_surface(self.basis.as_ref()) && self.basis.is_v_closed()
    }

    /// `Geom_Surface::UReversed` (`Geom_Surface.cxx:33-38`) =
    /// `Geom_OffsetSurface::UReverse` (`Geom_OffsetSurface.cxx:281-286`):
    /// the basis is U-reversed and the signed offset is negated. `None` when
    /// the basis itself has no `UReversed` branch.
    fn u_reversed(&self) -> Option<Arc<dyn Surface>> {
        let basis = self.basis.u_reversed()?;
        Some(Arc::new(Self::new(basis, -self.offset)))
    }

    /// `Geom_Surface::VReversed` (`Geom_Surface.cxx:43-48`) =
    /// `Geom_OffsetSurface::VReverse` (`Geom_OffsetSurface.cxx:297-302`):
    /// the basis is V-reversed and the signed offset is negated. `None` when
    /// the basis itself has no `VReversed` branch.
    fn v_reversed(&self) -> Option<Arc<dyn Surface>> {
        let basis = self.basis.v_reversed()?;
        Some(Arc::new(Self::new(basis, -self.offset)))
    }

    /// `Geom_OffsetSurface::UReversedParameter`
    /// (`Geom_OffsetSurface.cxx:290-294`): the basis surface's.
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }

    /// `Geom_OffsetSurface::VReversedParameter`
    /// (`Geom_OffsetSurface.cxx:306-310`): the basis surface's.
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }

    fn u_iso_curve(&self, u: f64) -> Option<Arc<dyn Curve>> {
        self.u_iso(u)
    }

    fn v_iso_curve(&self, v: f64) -> Option<Arc<dyn Curve>> {
        self.v_iso(v)
    }

    fn nb_u_poles(&self) -> i32 {
        self.basis.nb_u_poles()
    }
    fn nb_v_poles(&self) -> i32 {
        self.basis.nb_v_poles()
    }
    fn nb_u_intervals(&self, continuity: u8) -> i32 {
        // `GeomAdaptor_Surface::NbUIntervals` Offset (`cxx:664-684`).
        self.basis
            .nb_u_intervals(offset_interval_continuity(continuity))
    }
    fn nb_v_intervals(&self, continuity: u8) -> i32 {
        self.basis
            .nb_v_intervals(offset_interval_continuity(continuity))
    }
    fn u_intervals(&self, continuity: u8) -> Vec<f64> {
        self.basis
            .u_intervals(offset_interval_continuity(continuity))
    }
    fn v_intervals(&self, continuity: u8) -> Vec<f64> {
        self.basis
            .v_intervals(offset_interval_continuity(continuity))
    }
    fn extrusion_basis_curve(&self) -> Option<Arc<dyn Curve>> {
        self.basis.extrusion_basis_curve()
    }

    fn uv_resolution(&self, r3d: f64) -> Option<(f64, f64)> {
        // `GeomAdaptor_Surface::UResolution` Offset arm (`cxx:1882-1884`).
        self.basis.uv_resolution(r3d)
    }

    /// `Geom_OffsetSurface::EvalDN` (`cxx:466-496`).
    fn try_eval_dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<GpVec, String> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err("Geom_OffsetSurface::EvalDN: Geom_OffsetSurface.cxx:470".into());
        }
        evaluate_dn(
            u,
            v,
            nu,
            nv,
            self.basis.as_ref(),
            self.offset,
            Some(&self.osc),
        )
        .ok_or_else(|| "Geom_OffsetSurface::EvalDN: Geom_OffsetSurface.cxx:494".to_string())
    }

    /// `Geom_OffsetSurface::EvalD3` (`cxx:428-461`): `D3UUV` is `(2,1)`, `D3UVV` is `(1,2)`.
    fn try_eval_d3_uv(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<GpVec, String> {
        let third = evaluate_d3(u, v, self.basis.as_ref(), self.offset, Some(&self.osc))
            .ok_or_else(|| "Geom_OffsetSurface::EvalD3: Geom_OffsetSurface.cxx:459".to_string())?;
        Ok(match (nu, nv) {
            (2, 1) => third.d3uuv,
            (1, 2) => third.d3uvv,
            (3, 0) => third.d3u,
            (0, 3) => third.d3v,
            _ => {
                return Err("Geom_OffsetSurface::EvalD3: Geom_OffsetSurface.cxx:459".into());
            }
        })
    }
}
