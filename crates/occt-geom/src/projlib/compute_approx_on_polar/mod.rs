//! `ProjLib_ComputeApproxOnPolarSurface`
//! (`ModelingData/TKGeomBase/ProjLib/ProjLib_ComputeApproxOnPolarSurface.cxx`,
//! OCCT 8.0.0, 2214 lines).
//!
//! Approximates the (u,v) image of a 3d curve on a polar / parametric surface
//! by building an initial 2d polyline (`BuildInitialCurve2d`) and refining it
//! with `Approx_FitAndDivide2d` (`ProjectUsingInitialCurve2d`).

mod bspline2d;
mod build_initial;
mod function;
mod periodicity;
mod project;

use std::sync::Arc;

use occt_core::gp::{GpTrsf2d, GpVec2d};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{APPROXIMATION, PAPPROXIMATION};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;

use crate::curve::Curve;
use crate::projlib::projected_curve::{curve_type, Constraint as ProjConstraint};
use crate::surface::Surface;
use crate::trimmed::GeomTrimmedCurveBasis;
use occt_core::kernel::geomabs::CurveType;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

/// `class ProjLib_ComputeApproxOnPolarSurface` (`.hxx`).
pub struct ComputeApproxOnPolarSurface {
    /// `myProjIsDone`.
    proj_is_done: bool,
    /// `myTolerance`.
    tolerance: f64,
    /// `myBSpline`.
    bspline: Option<Arc<Geom2dBSplineCurve>>,
    /// `my2ndCurve`.
    second_curve: Option<Arc<dyn Curve2d>>,
    /// `myTolReached`.
    tol_reached: f64,
    /// `myDegMin` / `myDegMax`.
    deg_min: i32,
    deg_max: i32,
    /// `myMaxSegments`.
    max_segments: i32,
    /// `myMaxDist`.
    max_dist: f64,
    /// `myBndPnt`.
    bnd_pnt: ProjConstraint,
    /// `myDist`.
    dist: f64,
}

impl ComputeApproxOnPolarSurface {
    /// `ProjLib_ComputeApproxOnPolarSurface()` (`cxx:524-535`).
    pub fn new() -> Self {
        Self {
            proj_is_done: false,
            tolerance: APPROXIMATION,
            bspline: None,
            second_curve: None,
            tol_reached: -1.0,
            deg_min: -1,
            deg_max: -1,
            max_segments: -1,
            max_dist: -1.0,
            bnd_pnt: ProjConstraint::TangencyPoint,
            dist: 0.0,
        }
    }

    /// `ProjLib_ComputeApproxOnPolarSurface(C, S, Tol)` (`cxx:559-575`).
    pub fn with_curve_surface(curve: &dyn Curve, surf: &dyn Surface, tol: f64) -> Self {
        let mut this = Self::new();
        this.tolerance = tol;
        this.bspline = this.perform_with_init(None, curve, surf);
        this
    }

    /// `ProjLib_ComputeApproxOnPolarSurface(Init2d, C, S, Tol)` (`cxx:539-555`).
    pub fn with_init_curve(
        init: &dyn Curve2d,
        curve: &dyn Curve,
        surf: &dyn Surface,
        tol: f64,
    ) -> Self {
        let mut this = Self::new();
        this.tolerance = tol;
        this.bspline = this.perform_with_init(Some(init), curve, surf);
        this
    }

    /// Dual-pcurve sewing ctor (`cxx:579-622`).
    pub fn with_dual_init(
        init: &dyn Curve2d,
        init_bis: &dyn Curve2d,
        curve: &dyn Curve,
        surf: &dyn Surface,
        tol: f64,
    ) -> Self {
        let mut this = Self::new();
        this.tolerance = tol;
        let bsc = this.perform_with_init(Some(init), curve, surf);
        if this.proj_is_done {
            if let Some(bsc) = bsc {
                let p2d_proj = bsc.d0(bsc.first_parameter());
                let p2d = init.d0(init.first_parameter());
                let p2d_bis = init_bis.d0(init_bis.first_parameter());
                let dist = p2d_proj.distance(&p2d);
                let dist_bis = p2d_proj.distance(&p2d_bis);
                if dist < dist_bis {
                    this.bspline = Some(bsc.clone());
                    let mut second = (*bsc).clone();
                    let mut trsf = GpTrsf2d::identity();
                    trsf.set_translation_vec(&GpVec2d::new(
                        p2d_bis.x() - p2d.x(),
                        p2d_bis.y() - p2d.y(),
                    ));
                    second.transform(&trsf);
                    this.second_curve = Some(Arc::new(second));
                } else {
                    this.second_curve = Some(bsc.clone());
                    let mut first = (*bsc).clone();
                    let mut trsf = GpTrsf2d::identity();
                    trsf.set_translation_vec(&GpVec2d::new(
                        p2d.x() - p2d_bis.x(),
                        p2d.y() - p2d_bis.y(),
                    ));
                    first.transform(&trsf);
                    this.bspline = Some(Arc::new(first));
                }
            }
        }
        this
    }

    /// `Perform(C, S)` (`cxx:705-710`).
    pub fn perform(&mut self, curve: &dyn Curve, surf: &dyn Surface) {
        self.bspline = self.perform_with_init(None, curve, surf);
    }

    /// `Perform(InitCurve2d, C, S)` (`cxx:714-960`).
    pub fn perform_with_init(
        &mut self,
        initial: Option<&dyn Curve2d>,
        curve: &dyn Curve,
        surf: &dyn Surface,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let param_tol = PAPPROXIMATION;
        let c_type = curve_type(curve);

        // C0 BSpline multi-interval arm (`cxx:740-952`).
        // OCCT starts from `Curve->BSpline()` (`cxx:732`) then trims sections.
        if c_type == CurveType::BSplineCurve {
            let c1 = GeomAbsShape::C1 as u8;
            let nb_inter = curve.nb_intervals(c1);
            if nb_inter > 1 {
                if let Some(arc) = curve_to_arc(curve) {
                    return self.perform_c0_sections(initial, arc, surf, param_tol);
                }
                // UNPORTED: `ProjLib_ComputeApproxOnPolarSurface.cxx:740-952`
                // (`cxx:732` `Curve->BSpline()`). `curve_to_arc` mirrors
                // `Adaptor3d_Curve::BSpline()` / Bezier via `as_bspline_curve`,
                // poles+knots rebuild, or Bezier poles. Remaining gap: a
                // `GetType()==BSplineCurve` curve that exposes poles (so
                // `curve_type` classifies it) but neither a concrete
                // `GeomBSplineCurve` nor knots — no OCCT-equivalent convert
                // API applies here (`GeomConvert::CurveToBSplineCurve` is not
                // what `cxx:732` calls).
                self.proj_is_done = false;
                return None;
            }
        }

        let mut ahc2d: Option<Arc<dyn Curve2d>> = None;
        if initial.is_none() {
            ahc2d = self.build_initial_curve2d(curve, surf);
            if !self.proj_is_done {
                return None;
            }
        } else if let Some(init) = initial {
            ahc2d = Some(Arc::from(init.clone_dyn()));
        }
        let init_ref = ahc2d.as_ref()?;
        self.project_using_initial_curve2d(curve, surf, init_ref.as_ref())
    }

    fn perform_c0_sections(
        &mut self,
        initial: Option<&dyn Curve2d>,
        curve: Arc<dyn Curve>,
        surf: &dyn Surface,
        param_tol: f64,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let c1 = GeomAbsShape::C1 as u8;
        let inter = curve.parameter_intervals(c1);
        let nb_inter = inter.len().saturating_sub(1);
        if nb_inter < 2 {
            return None;
        }
        let mut sections: Vec<Arc<Geom2dBSplineCurve>> = Vec::new();
        let mut c2d_is_to_compute = initial.is_none();
        let mut g2d_c: Option<Arc<dyn Curve2d>> = None;

        if !c2d_is_to_compute {
            if let Some(init) = initial {
                let nb_inter2d = init.nb_intervals(c1) as usize;
                let inter2d = init.parameter_intervals(c1);
                let mut j = 0usize;
                for i in 0..nb_inter {
                    if j < inter2d.len() && (inter[i] - inter2d[j]).abs() < param_tol {
                        j += 1;
                    }
                }
                if j != nb_inter2d + 1 {
                    c2d_is_to_compute = true;
                } else {
                    g2d_c = Some(Arc::from(init.clone_dyn()));
                }
            }
        }

        for i in 0..nb_inter {
            let first = inter[i];
            let second = inter[i + 1];
            let trimmed: Arc<dyn Curve> =
                Arc::new(GeomTrimmedCurveBasis::new(curve.clone(), first, second));
            let ahc2d = if c2d_is_to_compute {
                self.build_initial_curve2d(trimmed.as_ref(), surf)?
            } else if let Some(ref g2d) = g2d_c {
                let fp2d = g2d.d0(first);
                let lp2d = g2d.d0(second);
                let fps = surf.d0(fp2d.x(), fp2d.y());
                let lps = surf.d0(lp2d.x(), lp2d.y());
                let fpc = curve.d0(first);
                let lpc = curve.d0(second);
                if fps.distance(&fpc) <= self.tolerance && lps.distance(&lpc) <= self.tolerance {
                    self.proj_is_done = true;
                    let trimmed2d: Arc<dyn Curve2d> =
                        Arc::new(Geom2dTrimmedCurve::new(g2d.clone(), first, second));
                    trimmed2d
                } else {
                    c2d_is_to_compute = true;
                    self.build_initial_curve2d(trimmed.as_ref(), surf)?
                }
            } else {
                self.build_initial_curve2d(trimmed.as_ref(), surf)?
            };
            if !self.proj_is_done {
                return None;
            }
            let bsc = self.project_using_initial_curve2d(
                trimmed.as_ref(),
                surf,
                ahc2d.as_ref(),
            )?;
            sections.push(bsc);
        }
        self.concat_sections(sections, surf)
    }

    /// `SetTolerance` (`cxx:2332`).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }
    /// `SetDegree` (`cxx:2340`).
    pub fn set_degree(&mut self, deg_min: i32, deg_max: i32) {
        self.deg_min = deg_min;
        self.deg_max = deg_max;
    }
    /// `SetMaxSegments` (`cxx:2348`).
    pub fn set_max_segments(&mut self, max_segments: i32) {
        self.max_segments = max_segments;
    }
    /// `SetBndPnt` (`cxx:2355`).
    pub fn set_bnd_pnt(&mut self, bnd: ProjConstraint) {
        self.bnd_pnt = bnd;
    }
    /// `SetMaxDist` (`cxx:2362`).
    pub fn set_max_dist(&mut self, max_dist: f64) {
        self.max_dist = max_dist;
    }
    /// `BSpline` (`cxx:2307`).
    pub fn bspline(&self) -> Option<Arc<Geom2dBSplineCurve>> {
        self.bspline.clone()
    }
    /// `Curve2d` (`cxx:2315`) — second seam pcurve.
    pub fn curve2d(&self) -> Option<Arc<dyn Curve2d>> {
        self.second_curve.clone()
    }
    /// `IsDone` (`cxx:2324`).
    pub fn is_done(&self) -> bool {
        self.proj_is_done
    }
    /// `Tolerance` (`cxx:2369`) — reached 3d tolerance.
    pub fn tolerance(&self) -> f64 {
        if self.tol_reached > 0.0 {
            self.tol_reached
        } else {
            self.tolerance
        }
    }
}

impl Default for ComputeApproxOnPolarSurface {
    fn default() -> Self {
        Self::new()
    }
}

/// Owned curve handle for C0 sectioning — mirrors `Curve->BSpline()` /
/// Bezier downcast used before `Geom_TrimmedCurve` (`cxx:732-743`).
///
/// Prefer `as_bspline_curve` (adaptor-forwarded `Geom_BSplineCurve` copy),
/// then poles+knots rebuild for adaptors that only expose arrays, then
/// Bezier poles. Do not call `GeomConvert::CurveToBSplineCurve` — OCCT's
/// `cxx:732` is `Adaptor3d_Curve::BSpline()`, not a convert.
fn curve_to_arc(curve: &dyn Curve) -> Option<Arc<dyn Curve>> {
    if let Some(bs) = curve.as_bspline_curve() {
        return Some(Arc::new(bs.clone()));
    }
    // Adaptor / trimmed curves expose poles+knots without a concrete
    // `GeomBSplineCurve` borrow; rebuild like `Adaptor3d_Curve::BSpline()`.
    if let (Some(poles), Some(knots), Some(deg)) = (
        curve.bspline_poles(),
        curve.bspline_knots(),
        curve.nurbs_degree(),
    ) {
        return Some(Arc::new(crate::GeomBSplineCurve::from_parts(
            poles.to_vec(),
            curve.bspline_weights().map(|w| w.to_vec()),
            knots.to_vec(),
            deg,
            curve.is_periodic(),
        )));
    }
    if let Some(poles) = curve.bezier_poles() {
        let bez = crate::bezier_curve::GeomBezierCurve::new(poles.to_vec()).ok()?;
        return Some(Arc::new(bez));
    }
    None
}
