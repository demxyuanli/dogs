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
//! `GeomInt_ThePrmPrmSvSurfacesOfWLApprox` /
//! `GeomInt_TheImpPrmSvSurfacesOfWLApprox` are the same `ApproxInt_*SvSurfaces`
//! gxx bodies as BRepApprox's instantiations (`GeomInt_WLApprox_0.cxx:50-59`);
//! the port reuses [`PrmPrmSvSurfaces`] / [`ImpPrmSvSurfaces`].

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

use occt_core::approx::ApproxParametrizationType;
use occt_core::gp::{GpPnt, GpPnt2d};
use occt_geom::app_par_curves::multi_bspline_curve::MultiBSpCurve as AppMultiBSpCurve;
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::Curve;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom::Surface;

use crate::approx_int::{ApproxIntApprox, LineSource, SvSurfaces};
use crate::brep_approx::{ImpPrmSvSurfaces, PrmPrmSvSurfaces, SurfaceTool};
use crate::geom_bnd_lib_surface3d::GeomAbsSurfaceType;
use crate::int_surf_quadric::IntSurfQuadric;
use crate::int_tools_wline::{PntOn2S, WLine};
use crate::topopebrep::tool::adaptor::SurfaceAdaptor;

/// `GeomInt_ThePrmPrmSvSurfacesOfWLApprox` (`GeomInt_WLApprox_0.cxx:50-51`).
pub type ThePrmPrmSvSurfacesOfWlApprox = PrmPrmSvSurfaces;

/// `GeomInt_TheImpPrmSvSurfacesOfWLApprox` (`GeomInt_WLApprox_0.cxx:58-59`).
pub type TheImpPrmSvSurfacesOfWlApprox = ImpPrmSvSurfaces;

/// `Approx_ParametrizationType` as carried by `GeomInt_WLApprox::Approx_Data`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParametrizationType {
    #[default]
    ChordLength,
    Centripetal,
    IsoParametric,
}

impl ParametrizationType {
    /// Map from `Approx_ParametrizationType` (`ApproxInt_KnotTools::DefineParType`).
    pub fn from_approx(p: ApproxParametrizationType) -> Self {
        match p {
            ApproxParametrizationType::ChordLength => Self::ChordLength,
            ApproxParametrizationType::Centripetal => Self::Centripetal,
            ApproxParametrizationType::IsoParametric => Self::IsoParametric,
        }
    }

    pub fn to_approx(self) -> ApproxParametrizationType {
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

/// `GeomAbs_SurfaceType` membership of the `isQuadric` test
/// (`ApproxInt_Approx.gxx:241-244`): `Plane`, `Cylinder`, `Sphere`, `Cone`.
fn is_quadric_type(t: GeomAbsSurfaceType) -> bool {
    matches!(
        t,
        GeomAbsSurfaceType::Plane
            | GeomAbsSurfaceType::Cylinder
            | GeomAbsSurfaceType::Sphere
            | GeomAbsSurfaceType::Cone
    )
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
        self.cache_if_done(approx_xyz, approx_u1v1, approx_u2v2);
    }

    /// `Perform(Surf1, Surf2, aLine, …)` (`hxx:80-87`, `gxx:225-345`).
    ///
    /// Dual-surface densify: builds
    /// `GeomInt_ThePrmPrmSvSurfacesOfWLApprox` /
    /// `GeomInt_TheImpPrmSvSurfacesOfWLApprox` via the shared
    /// [`PrmPrmSvSurfaces`] / [`ImpPrmSvSurfaces`] bodies and drives
    /// [`ApproxIntApprox::perform_with_surfaces`] /
    /// [`ApproxIntApprox::perform_imp_prm`].
    pub fn perform(
        &mut self,
        surf1: &dyn Surface,
        surf2: &dyn Surface,
        line: &WLine,
        approx_xyz: bool,
        approx_u1v1: bool,
        approx_u2v2: bool,
        indicemin: i32,
        indicemax: i32,
    ) {
        self.cached = None;
        self.driver.reset_tol_reached();

        let a1 = SurfaceAdaptor::of_surface(Arc::from(surf1.clone_dyn()));
        let a2 = SurfaceAdaptor::of_surface(Arc::from(surf2.clone_dyn()));

        let type_s1 = SurfaceTool::get_type(&a1);
        let type_s2 = SurfaceTool::get_type(&a2);
        let is_quadric = is_quadric_type(type_s1) || is_quadric_type(type_s2);

        if is_quadric {
            // `gxx:248-307`: pick the implicit surface.
            let mut quad = IntSurfQuadric::new();
            let mut second_is_implicit = false;
            match type_s1 {
                GeomAbsSurfaceType::Plane => quad.set_value_plane(&SurfaceTool::plane(&a1)),
                GeomAbsSurfaceType::Cylinder => {
                    quad.set_value_cylinder(&SurfaceTool::cylinder(&a1))
                }
                GeomAbsSurfaceType::Sphere => quad.set_value_sphere(&SurfaceTool::sphere(&a1)),
                GeomAbsSurfaceType::Cone => quad.set_value_cone(&SurfaceTool::cone(&a1)),
                _ => {
                    second_is_implicit = true;
                    match type_s2 {
                        GeomAbsSurfaceType::Plane => {
                            quad.set_value_plane(&SurfaceTool::plane(&a2))
                        }
                        GeomAbsSurfaceType::Cylinder => {
                            quad.set_value_cylinder(&SurfaceTool::cylinder(&a2))
                        }
                        GeomAbsSurfaceType::Sphere => {
                            quad.set_value_sphere(&SurfaceTool::sphere(&a2))
                        }
                        GeomAbsSurfaceType::Cone => {
                            quad.set_value_cone(&SurfaceTool::cone(&a2))
                        }
                        _ => {}
                    }
                }
            }

            // `gxx:296-305`: `Perform(Quad, SecondIsImplicit ? Surf1 : Surf2,
            // …, !SecondIsImplicit)`.
            let p_surf = if second_is_implicit { &a1 } else { &a2 };
            let is_the_quad_first = !second_is_implicit;
            let evaluator: Rc<RefCell<dyn SvSurfaces>> = if is_the_quad_first {
                Rc::new(RefCell::new(ImpPrmSvSurfaces::new_implicit_first(
                    quad,
                    p_surf.clone(),
                )))
            } else {
                Rc::new(RefCell::new(ImpPrmSvSurfaces::new_param_first(
                    p_surf.clone(),
                    quad,
                )))
            };
            self.driver.perform_imp_prm(
                evaluator, line, approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax,
            );
            self.cache_if_done(approx_xyz, approx_u1v1, approx_u2v2);
            return;
        }

        // Non-analytical case: Param-Param perform (`gxx:312-316`).
        let sv = Rc::new(RefCell::new(PrmPrmSvSurfaces::new(a1, a2)));
        self.driver.perform_with_surfaces(
            sv, line, approx_xyz, approx_u1v1, approx_u2v2, indicemin, indicemax,
        );
        self.cache_if_done(approx_xyz, approx_u1v1, approx_u2v2);
    }

    fn cache_if_done(&mut self, approx_xyz: bool, approx_u1v1: bool, approx_u2v2: bool) {
        if self.driver.is_done() {
            self.cached = Some(project_multi(
                self.driver.value(),
                approx_xyz,
                approx_u1v1,
                approx_u2v2,
            ));
        }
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
