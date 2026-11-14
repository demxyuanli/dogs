//! `GeomInt_WLApprox` — `ApproxInt_Approx` instantiated over `IntPatch_WLine`.
//!
//! Sources:
//! - `GeomInt_WLApprox.hxx:44-167` (members / public surface)
//! - `GeomInt_WLApprox_0.cxx:39-98` (`#define TheWLine IntPatch_WLine` …
//!   `#include <ApproxInt_Approx.gxx>`)
//!
//! The `.gxx` body is [`crate::approx_int::ApproxIntApprox`]; this file is the
//! `TheWLine = IntPatch_WLine` thin wrapper, the same shape as
//! [`crate::brep_approx::BRepApproxApprox`].
//!
//! UNPORTED:
//! - `GeomInt_ThePrmPrmSvSurfacesOfWLApprox` /
//!   `GeomInt_TheImpPrmSvSurfacesOfWLApprox` surface-pair densifiers. The
//!   two-surface `Perform` arm therefore runs the `ptrsvsurf == NULL` path
//!   (`ApproxInt_Approx.gxx:183-218`) over the existing walking-line samples.

use std::sync::Arc;

use occt_core::approx::ApproxParametrizationType;
use occt_core::gp::{GpPnt, GpPnt2d};
use occt_geom::app_par_curves::multi_bspline_curve::MultiBSpCurve as AppMultiBSpCurve;
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::Curve;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom::Surface;

use crate::approx_int::{ApproxIntApprox, LineSource};
use crate::int_tools_wline::{PntOn2S, WLine};

/// `Approx_ParametrizationType` as carried by `GeomInt_WLApprox::Approx_Data`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParametrizationType {
    #[default]
    ChordLength,
    Centripetal,
    IsoParametric,
}

impl ParametrizationType {
    fn to_approx(self) -> ApproxParametrizationType {
        match self {
            Self::ChordLength => ApproxParametrizationType::ChordLength,
            Self::Centripetal => ApproxParametrizationType::Centripetal,
            Self::IsoParametric => ApproxParametrizationType::IsoParametric,
        }
    }
}

/// `IntPatch_WLine` as `TheWLine` / `LineSource` for `ApproxInt_MultiLine`.
impl LineSource for WLine {
    fn nb_pnts(&self) -> i32 {
        WLine::nb_pnts(self)
    }

    fn point(&self, index: i32) -> PntOn2S {
        *WLine::point(self, index)
    }

    fn from_points(points: Vec<PntOn2S>) -> Self {
        let mut w = WLine::new();
        w.points = points;
        w
    }

    fn empty() -> Self {
        WLine::new()
    }
}

/// One approximated multi-curve projected for GeomInt / ShapeAlgo callers.
///
/// Built from `AppParCurves_MultiBSpCurve` (`GeomInt_WLApprox::Value`).
#[derive(Clone)]
pub struct MultiBSpCurve {
    pub curve3d: Option<Arc<dyn Curve>>,
    pub curve2d_s1: Option<Arc<dyn Curve2d>>,
    pub curve2d_s2: Option<Arc<dyn Curve2d>>,
    pub poles3d: Vec<GpPnt>,
    pub poles2d_s1: Vec<GpPnt2d>,
    pub poles2d_s2: Vec<GpPnt2d>,
    /// Distinct knots (`AppParCurves_MultiBSpCurve::Knots`).
    pub knots: Vec<f64>,
    /// Multiplicities (`AppParCurves_MultiBSpCurve::Multiplicities`).
    pub mults: Vec<i32>,
    /// `AppParCurves_MultiBSpCurve::Degree`.
    pub degree: i32,
}

/// `GeomInt_WLApprox`.
pub struct WlApprox {
    driver: ApproxIntApprox,
    cached: Option<MultiBSpCurve>,
}

impl WlApprox {
    /// `GeomInt_WLApprox()` (`ApproxInt_Approx.gxx:164-181`).
    pub fn new() -> Self {
        Self {
            driver: ApproxIntApprox::new(),
            cached: None,
        }
    }

    /// `SetParameters` (`gxx:398-428`).
    #[allow(clippy::too_many_arguments)]
    pub fn set_parameters(
        &mut self,
        tol3d: f64,
        tol2d: f64,
        deg_min: i32,
        deg_max: i32,
        nb_iter_max: i32,
        nb_pnt_max: i32,
        approx_with_tangency: bool,
        parametrization: ParametrizationType,
    ) {
        self.driver.set_parameters(
            tol3d,
            tol2d,
            deg_min,
            deg_max,
            nb_iter_max,
            nb_pnt_max,
            approx_with_tangency,
            parametrization.to_approx(),
        );
    }

    /// `Perform(aLine, ApproxXYZ, ApproxU1V1, ApproxU2V2, indicemin, indicemax)`
    /// (`gxx:183-218`, `GeomInt_WLApprox.hxx:89-94`).
    pub fn perform_line(
        &mut self,
        line: &WLine,
        approx_xyz: bool,
        approx_u1v1: bool,
        approx_u2v2: bool,
        indicemin: i32,
        indicemax: i32,
    ) {
        self.cached = None;
        self.driver.perform_line(
            line,
            approx_xyz,
            approx_u1v1,
            approx_u2v2,
            indicemin,
            indicemax,
        );
        if self.driver.is_done() {
            self.cached = Some(project_multi(
                self.driver.value(),
                approx_xyz,
                approx_u1v1,
                approx_u2v2,
            ));
        }
    }

    /// `Perform(Surf1, Surf2, aLine, …)` (`hxx:80-87`).
    ///
    /// Surface-pair SvSurfaces densification is UNPORTED; the arm runs the
    /// line-only `ApproxInt_Approx` path over the walking samples.
    pub fn perform(
        &mut self,
        _surf1: &dyn Surface,
        _surf2: &dyn Surface,
        line: &WLine,
        approx_xyz: bool,
        approx_u1v1: bool,
        approx_u2v2: bool,
        indicemin: i32,
        indicemax: i32,
    ) {
        self.perform_line(
            line,
            approx_xyz,
            approx_u1v1,
            approx_u2v2,
            indicemin,
            indicemax,
        );
    }

    /// `IsDone()` (`gxx:472-483`).
    pub fn is_done(&self) -> bool {
        self.driver.is_done()
    }

    /// `TolReached3d()` (`gxx:458-462`).
    pub fn tol_reached_3d(&self) -> f64 {
        self.driver.tol_reached_3d()
    }

    /// `TolReached2d()` (`gxx:464-468`).
    pub fn tol_reached_2d(&self) -> f64 {
        self.driver.tol_reached_2d()
    }

    /// `NbMultiCurves()` (`gxx:432-435`).
    pub fn nb_multi_curves(&self) -> i32 {
        if self.cached.is_some() {
            self.driver.nb_multi_curves()
        } else {
            0
        }
    }

    /// `Value(Index)` (`gxx:486-498`): `Index` is unused in ApproxInt.
    pub fn value(&self, _index: i32) -> Option<&MultiBSpCurve> {
        self.cached.as_ref()
    }

    /// The underlying `ApproxInt_Approx` driver.
    pub fn driver(&self) -> &ApproxIntApprox {
        &self.driver
    }
}

impl Default for WlApprox {
    fn default() -> Self {
        Self::new()
    }
}

/// Project `AppParCurves_MultiBSpCurve` into the GeomInt payload shape.
fn project_multi(
    mbsp: &AppMultiBSpCurve,
    approx_xyz: bool,
    approx_u1v1: bool,
    approx_u2v2: bool,
) -> MultiBSpCurve {
    let base = mbsp.base();
    let knots = mbsp.knots().to_vec();
    let mults = mbsp.multiplicities().to_vec();
    let degree = mbsp.degree();
    let deg = degree.max(0) as usize;

    let mut cu = 1i32;
    let mut poles3d = Vec::new();
    let mut curve3d = None;
    if approx_xyz {
        poles3d = base.curve3d(cu);
        curve3d = GeomBSplineCurve::from_poles_knots_mults(
            poles3d.clone(),
            knots.clone(),
            mults.clone(),
            deg,
        )
        .ok()
        .map(|c| Arc::new(c) as Arc<dyn Curve>);
        cu += 1;
    }

    let mut poles2d_s1 = Vec::new();
    let mut curve2d_s1 = None;
    if approx_u1v1 {
        poles2d_s1 = base.curve2d(cu);
        curve2d_s1 = geom2d_from_poles_knots_mults(&poles2d_s1, &knots, &mults, deg)
            .map(|c| Arc::new(c) as Arc<dyn Curve2d>);
        cu += 1;
    }

    let mut poles2d_s2 = Vec::new();
    let mut curve2d_s2 = None;
    if approx_u2v2 {
        poles2d_s2 = base.curve2d(cu);
        curve2d_s2 = geom2d_from_poles_knots_mults(&poles2d_s2, &knots, &mults, deg)
            .map(|c| Arc::new(c) as Arc<dyn Curve2d>);
    }

    MultiBSpCurve {
        curve3d,
        curve2d_s1,
        curve2d_s2,
        poles3d,
        poles2d_s1,
        poles2d_s2,
        knots,
        mults,
        degree,
    }
}

fn geom2d_from_poles_knots_mults(
    poles: &[GpPnt2d],
    knots: &[f64],
    mults: &[i32],
    degree: usize,
) -> Option<Geom2dBSplineCurve> {
    if poles.len() < 2 {
        return None;
    }
    let flat = occt_core::bspl::banded_interp::knot_sequence(knots, mults, degree as i32);
    let xs: Vec<f64> = poles.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = poles.iter().map(|p| p.y()).collect();
    Geom2dBSplineCurve::new(xs, ys, flat, degree).ok()
}
