//! `GeomProjLib::ProjectOnPlane` (KeepParam=true) and `ProjLib_ProjectedCurve`
//! on a plane -- the geometry half of `BRep_Tool::CurveOnPlane`
//! (`BRep_Tool.cxx:379-449`).
//!
//! Pure geometry: a 3D curve in, a `Geom2d_Curve` in the plane's `(u, v)` out.
//! `occt-topo`'s `pcurve` module re-exports it, and `occt-topology`'s
//! `brep_tool` uses it for the `BRep_Tool::CurveOnSurface` plane fallback
//! (`BRep_Tool.cxx:367-372`).

use std::sync::Arc;

use occt_core::gp::{
    GpAx1, GpAx2, GpAx2d, GpAx22d, GpAx3, GpCirc2d, GpDir, GpDir2d, GpElips2d, GpPln, GpPnt,
    GpPnt2d, GpVec, GpVec2d,
};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::{
    Geom2dBezierCurve, Geom2dBSplineCurve, Geom2dCircle, Geom2dEllipse, Geom2dHyperbola, Geom2dLine,
    Geom2dParabola,
};

use crate::projlib;
use crate::{Curve, Surface};
/// `GeomProjLib::ProjectOnPlane` KeepParam=true as a 2d curve: UV of the
/// normal projection of `C3D(t)`. Used when `C3D` is `Geom_TrimmedCurve`
/// (`GeomProjLib.cxx:339-343`) so same-t matches the remapped `[0,1]` domain
/// instead of the basis `gp_Circ` / BSpline poles.
struct PlaneKeepParam2d {
    curve: Arc<dyn Curve>,
    pln: GpPln,
}

impl PlaneKeepParam2d {
    fn uv_of(&self, p: &GpPnt) -> GpPnt2d {
        let q = projlib::project_pnt_on_plane(&self.pln, p);
        projlib::eval_pln_pnt2d(&self.pln, &q)
    }

    fn duv_of(&self, v: &GpVec) -> GpVec2d {
        let z = self.pln.pos.direction();
        let vz = v.x() * z.x() + v.y() * z.y() + v.z() * z.z();
        let tx = v.x() - vz * z.x();
        let ty = v.y() - vz * z.y();
        let tz = v.z() - vz * z.z();
        let x = self.pln.pos.x_direction();
        let y = self.pln.pos.y_direction();
        GpVec2d::new(
            tx * x.x() + ty * x.y() + tz * x.z(),
            tx * y.x() + ty * y.y() + tz * y.z(),
        )
    }
}

impl Curve2d for PlaneKeepParam2d {
    fn d0(&self, u: f64) -> GpPnt2d {
        self.uv_of(&self.curve.d0(u))
    }
    fn d1(&self, u: f64) -> (GpPnt2d, GpVec2d) {
        let (p, v) = self.curve.d1(u);
        (self.uv_of(&p), self.duv_of(&v))
    }
    fn d2(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d) {
        let (p, v1, v2) = self.curve.d2(u);
        (self.uv_of(&p), self.duv_of(&v1), self.duv_of(&v2))
    }
    fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }
    fn continuity(&self) -> u8 {
        self.curve.continuity()
    }
    fn transform(&mut self, _t: &occt_core::gp::GpTrsf2d) {}
    fn reverse(&mut self) {
        let mut c = self.curve.clone_dyn();
        c.reverse();
        self.curve = Arc::from(c);
    }
    // Kind delegation to the projected 3D curve. `GeomProjLib::ProjectOnPlane`
    // (`GeomProjLib.cxx:313-366`) returns the projected curve in the same
    // representation as the source (Line / Circle / Ellipse / Bezier / BSpline
    // arms, `cxx:327-354`) and re-wraps a trimmed source in a `Geom_TrimmedCurve`
    // (`cxx:358-363`); `BRep_Tool::CurveOnPlane` then runs
    // `ProjLib_ProjectedCurve` (`BRep_Tool.cxx:399-410`), which preserves the
    // curve kind. So the sample count of this wrapper
    // (`Geom2dAdaptor_Curve::NbSamples`, `Geom2dAdaptor_Curve.cxx:1351-1394`) is
    // the source curve's count, not the trait default 20. A bare default makes
    // a trimmed/Bezier/BSpline edge projected onto a plane face under-sample.
    //
    // `gp_circ2d` is NOT delegated: the projection of a circle is a circle only
    // when the plane is parallel to the circle's plane, otherwise an ellipse
    // (`ProjLib_Plane::Project(gp_Circ)`, `ProjLib_Plane.cxx:110-123`), and that
    // detection is not ported here. Reporting `None` keeps the circle arm of
    // `Geom2dInt_Geom2dCurveTool::NbSamples` off instead of guessing.
    fn is_line(&self) -> bool {
        self.curve.is_line()
    }
    fn bezier_nb_poles(&self) -> Option<usize> {
        self.curve.bezier_poles().map(|poles| poles.len())
    }
    fn bspline_nb_knots(&self) -> Option<usize> {
        self.curve.bspline_knots().map(|knots| knots.len())
    }
    fn bspline_degree(&self) -> Option<usize> {
        self.curve.nurbs_degree()
    }
    /// `Geom2dAdaptor_Curve::Resolution` over `ProjLib_ProjectedCurve`'s result.
    ///
    /// `GeomProjLib::ProjectOnPlane` is called with `KeepParam = true`
    /// (`BRep_Tool.cxx:379-449`), so this wrapper shares the source curve's
    /// parameter space (`first_parameter`/`last_parameter` are delegated) and
    /// `ProjLib_ProjectedCurve` preserves the curve kind. Like the other kind
    /// queries on this wrapper the answer therefore comes from the source curve.
    /// The projection contracts lengths, so the faithful projected-curve
    /// resolution is at least this value; returning the source's keeps the step
    /// on the conservative side instead of falling back to the trait default
    /// (`Precision::Parametric`), which would under-step by orders of magnitude.
    fn resolution(&self, ruv: f64) -> f64 {
        self.curve.resolution(ruv)
    }
    fn clone_dyn(&self) -> Box<dyn Curve2d> {
        Box::new(Self {
            curve: Arc::from(self.curve.clone_dyn()),
            pln: self.pln.clone(),
        })
    }
}

/// `BRep_Tool::CurveOnPlane` (`BRep_Tool.cxx:379-449`):
/// `GeomProjLib::ProjectOnPlane` (KeepParam=true) then `ProjLib_ProjectedCurve`
/// on the plane. Unwraps a 2d TrimmedCurve to its basis (`cxx:443-447`).
pub fn curve_on_plane(curve: &dyn Curve, surf: &dyn Surface) -> Option<Arc<dyn Curve2d>> {
    let pln = pln_from_surface(surf)?;
    project_curve_on_plane(curve, &pln)
}

/// `BRep_Tool::CurveOnPlane` with the edge trim (`BRep_Tool.cxx:464-479`):
/// the projector sees `Geom_TrimmedCurve(C3D, First, Last)`, exactly like
/// `cxx:469`'s `aTrimmedCurve`. The trim matters only on the arms that
/// approximate (`ProjLib_ProjectOnPlane.cxx:773-781` `PerformApprox` over
/// `myCurve`, i.e. the trimmed adaptor): there the resulting knots are the
/// edge's own `[First, Last]`, not the basis curve's domain.
pub fn curve_on_plane_trimmed(
    curve: &dyn Curve,
    surf: &dyn Surface,
    first: f64,
    last: f64,
) -> Option<Arc<dyn Curve2d>> {
    let pln = pln_from_surface(surf)?;
    let dir = pln.position().direction();
    // `cxx:469`: `Geom_TrimmedCurve(C3D, First, Last)` evaluated in the basis
    // curve's parameters, exactly like `Geom_TrimmedCurve`.
    let trimmed: Arc<dyn Curve> = Arc::new(crate::trimmed::GeomTrimmedCurveBasis::new(
        Arc::from(curve.clone_dyn()),
        first,
        last,
    ));
    let mut proj =
        crate::projlib::ProjectOnPlane::from_plane_dir(pln.position(), dir);
    proj.load(Arc::clone(&trimmed), occt_core::precision::APPROXIMATION, true);
    let gc: Arc<dyn Curve> = Arc::clone(proj.get_result()?);
    // `GeomProjLib.cxx:339-343` re-wraps the result in
    // `Geom_TrimmedCurve(GC, Proj.FirstParameter(), Proj.LastParameter())`, and
    // `GeomAdaptor_Curve::Load` unwraps it again onto the basis curve with the
    // trimmed range (`GeomAdaptor_Curve.cxx:252-255`), so `ProjLib_ProjectedCurve`
    // sees the bare `GC`: on a plane its `ProjLib_ComputeApprox` arm projects the
    // poles of `GC` and keeps `GC`'s own knots
    // (`ProjLib_ComputeApprox.cxx:1197-1252`).
    let plane: Arc<dyn Surface> = Arc::new(crate::GeomPlane::new(pln.clone()));
    let mut tolerance = occt_core::precision::APPROXIMATION;
    let pc = crate::geom_proj_lib::curve_2d_range(
        &gc,
        gc.first_parameter(),
        gc.last_parameter(),
        &plane,
        &mut tolerance,
    )?;
    if std::env::var_os("PLNDBG").is_some() {
        let want_f = projlib::eval_pln_pnt2d(&pln, &gc.d0(gc.first_parameter()));
        let want_l = projlib::eval_pln_pnt2d(&pln, &gc.d0(gc.last_parameter()));
        let got_f = pc.d0(pc.first_parameter());
        let got_l = pc.d0(pc.last_parameter());
        let mid = 0.5 * (gc.first_parameter() + gc.last_parameter());
        let want_m = projlib::eval_pln_pnt2d(&pln, &gc.d0(mid));
        let got_m = pc.d0(mid);
        eprintln!("PLNDBG gp_pln={:?}", surf.gp_pln().is_some());
        eprintln!(
            "PLNDBG want_f={:?} got_f={:?}",
            (want_f.x(), want_f.y()),
            (got_f.x(), got_f.y())
        );
        eprintln!(
            "PLNDBG want_m={:?} got_m={:?}",
            (want_m.x(), want_m.y()),
            (got_m.x(), got_m.y())
        );
        eprintln!(
            "PLNDBG want_l={:?} got_l={:?} pc_range=({}, {}) np={:?} deg={:?}",
            (want_l.x(), want_l.y()),
            (got_l.x(), got_l.y()),
            pc.first_parameter(),
            pc.last_parameter(),
            pc.bspline_nb_knots(),
            pc.bspline_degree()
        );
    }
    // `BRep_Tool.cxx:443-447`: a 2d `Geom2d_TrimmedCurve` answers its basis.
    if let Some(basis) = pc.trimmed_basis() {
        return Some(Arc::from(basis.clone_dyn()));
    }
    Some(pc)
}

/// `ProjLib_ComputeApprox.cxx:1197-1252`: project the poles of a B-spline /
/// Bezier onto the plane, keeping the knot vector, multiplicities and weights.
///
/// The plane's `(u, v)` map is affine, so the pole-wise image is the same curve
/// as the projected curve expressed in `(u, v)` -- no approximation is needed,
/// which is exactly why OCCT short-circuits `ProjLib_ComputeApprox` for
/// `GeomAbs_Plane`.
fn projected_pole_curve(curve: &dyn Curve, pln: &GpPln) -> Option<Arc<dyn Curve2d>> {
    if let (Some(poles), Some(knots), Some(degree)) = (
        curve.bspline_poles(),
        curve.bspline_knots(),
        curve.nurbs_degree(),
    ) {
        let uv: Vec<GpPnt2d> = poles
            .iter()
            .map(|p| projlib::eval_pln_pnt2d(pln, p))
            .collect();
        let xs: Vec<f64> = uv.iter().map(|p| p.x()).collect();
        let ys: Vec<f64> = uv.iter().map(|p| p.y()).collect();
        // `Geom2d_BSplineCurve(Poles, Weights, Knots, Mults, Degree, Periodic)`
        // (`ProjLib_ComputeApprox.cxx:1219-1225`): pass the source periodicity
        // into `from_flat`. `rational` / `new` always validate the
        // non-periodic `np+deg+1` knot count, which rejects a periodic flat
        // sequence (Shape FACE4: np=19 nk=31 deg=10) and fell through to
        // KeepParam, overshooting BRepGProp area by ~0.002.
        let weights = match curve.bspline_weights() {
            Some(w) if w.len() == poles.len() => Some(w.to_vec()),
            _ => None,
        };
        let bs = Geom2dBSplineCurve::from_flat(
            xs,
            ys,
            weights,
            knots.to_vec(),
            degree,
            curve.is_periodic(),
        )
        .ok()?;
        return Some(Arc::new(bs));
    }
    if let Some(poles) = curve.bezier_poles() {
        let uv: Vec<GpPnt2d> = poles
            .iter()
            .map(|p| projlib::eval_pln_pnt2d(pln, p))
            .collect();
        let bez = match curve.bezier_weights() {
            Some(w) if w.len() == poles.len() => {
                Geom2dBezierCurve::rational(uv, w.to_vec()).ok()?
            }
            _ => Geom2dBezierCurve::new(uv).ok()?,
        };
        return Some(Arc::new(bez));
    }
    None
}

/// `GeomProjLib::ProjectOnPlane` (KeepParam=true) then `ProjLib_ProjectedCurve`
/// on the plane given by its own `gp_Pln`: the normal projection of `curve`
/// expressed in that plane's `(u, v)`. Split out of [`curve_on_plane`] so the
/// caller can pass a plane that is not the surface's own frame - the
/// `ShapeConstruct_ProjectCurveOnSurface::projectAnalytic` arm projects onto the
/// *basis* plane behind a trimmed / offset surface wrapper
/// (`ShapeConstruct_ProjectCurveOnSurface.cxx:848-897`).
pub fn project_curve_on_plane(curve: &dyn Curve, pln: &GpPln) -> Option<Arc<dyn Curve2d>> {
    // `BRep_Tool::CurveOnPlane` wraps `Geom_TrimmedCurve(C,f,l)` then
    // `GeomProjLib::ProjectOnPlane`. OCCT's trim keeps basis parameters; unwrap
    // to the basis for the pole / analytic arms so a basis-parameter trim does
    // not force the KeepParam fallback.
    let basis = curve
        .untrimmed_basis()
        .map(|(c, _, _)| c)
        .unwrap_or_else(|| Arc::from(curve.clone_dyn()));
    let basis = basis.as_ref();

    // `ProjLib_ComputeApprox.cxx:1197-1252`: for a B-spline or Bezier 3D curve
    // on a plane the projection is not approximated -- every pole is projected
    // onto the plane's `(u, v)` and the knots / multiplicities / weights are
    // kept, so the stored pcurve is a concrete `Geom2d_BSplineCurve` /
    // `Geom2d_BezierCurve` in the source curve's own parameter space. Keeping
    // the concrete class matters for the consumers that branch on it, e.g.
    // `GeomBndLib_Curve2d` picks `GeomBndLib_BSplineCurve2d::Box` (pole hull,
    // `GeomBndLib_BSplineCurve2d.cxx:52-57`) instead of the sampling box.
    if let Some(pc) = projected_pole_curve(basis, pln) {
        return Some(pc);
    }
    // `GeomProjLib.cxx:339-343`: a trimmed 3D curve stays KeepParam on its
    // own `[First, Last]` when the basis is not a concrete pole curve.
    if curve.is_geom_trimmed()
        || basis.bspline_poles().is_some()
        || basis.bezier_poles().is_some()
    {
        // Trimmed / BSpline / Bezier: KeepParam UV of C3D(t). Pole-copy 2d
        // BSpline is non-rational (`Geom2dBSplineCurve`) and same-t of a
        // rational 3D BSpline was 1.322 on Shape-2 (cxx KeepParam + weights).
        return Some(Arc::new(PlaneKeepParam2d {
            curve: Arc::from(curve.clone_dyn()),
            pln: pln.clone(),
        }));
    }
    if let Some(c) = curve.gp_circ() {
        // `ProjLib_ProjectOnPlane.cxx:663-669`: the analytic arm is abandoned
        // when a projected axis or their cross product collapses below the
        // approximation tolerance. OCCT then runs `PerformApprox` over the
        // trimmed adaptor (`cxx:773-781`), which needs the edge range, so the
        // caller's [`curve_on_plane_trimmed`] supplies it.
        if !conic_projection_is_analytic(&pln, &c.position()) {
            return None;
        }
        // `ProjLib_Plane::Project(gp_Circ)` (`cxx:110-123`).
        let p2d = projlib::eval_pln_pnt2d(&pln, &c.location());
        let (xx, xy) = projlib::eval_pln_dir2d(&pln, c.position().x_direction());
        let (yx, yy) = projlib::eval_pln_dir2d(&pln, c.position().y_direction());
        let vx = GpDir2d::new(xx, xy).ok()?;
        let vy = GpDir2d::new(yx, yy).ok()?;
        let ax = GpAx22d::new(p2d, vx, vy).ok()?;
        return Some(Arc::new(Geom2dCircle::new(GpCirc2d::new(ax, c.radius()))));
    }
    if let Some(e) = curve.gp_ellipse() {
        if !conic_projection_is_analytic(&pln, e.position()) {
            return None;
        }
        // `ProjLib_Plane::Project(gp_Elips)` (`ProjLib_Plane.cxx:126-139`):
        // project the ellipse axes and keep the radii, so the 2D parameter
        // `u` stays the 3D ellipse parameter.
        let p2d = projlib::eval_pln_pnt2d(&pln, &e.location());
        let (xx, xy) = projlib::eval_pln_dir2d(&pln, e.position().x_direction());
        let (yx, yy) = projlib::eval_pln_dir2d(&pln, e.position().y_direction());
        let vx = GpDir2d::new(xx, xy).ok()?;
        let vy = GpDir2d::new(yx, yy).ok()?;
        let ax = GpAx22d::new(p2d, vx, vy).ok()?;
        return Some(Arc::new(Geom2dEllipse::new(GpElips2d::new(
            ax,
            e.major_radius(),
            e.minor_radius(),
        ))));
    }
    if curve.is_line() {
        // `ProjLib_Plane::Project(gp_Lin)` (`cxx:101-106`).
        let o = curve.d0(0.0);
        let dir3 = curve.d1(0.0).1;
        let d = GpDir::from_vec(&dir3).ok()?;
        let loc = projlib::eval_pln_pnt2d(&pln, &o);
        let (dx, dy) = projlib::eval_pln_dir2d(&pln, &d);
        let dir2 = GpDir2d::new(dx, dy).ok()?;
        return Some(Arc::new(Geom2dLine::new(GpAx2d::new(loc, dir2))));
    }
    if let Some(p) = curve.gp_parabola() {
        // `ProjLib_Plane::Project(gp_Parab)` (`cxx:143-154`): project the
        // position, keep `Focal()`.
        let p2d = projlib::eval_pln_pnt2d(&pln, &p.location());
        let (xx, xy) = projlib::eval_pln_dir2d(&pln, p.position().x_direction());
        let (yx, yy) = projlib::eval_pln_dir2d(&pln, p.position().y_direction());
        let vx = GpDir2d::new(xx, xy).ok()?;
        let vy = GpDir2d::new(yx, yy).ok()?;
        let ax = GpAx22d::new(p2d, vx, vy).ok()?;
        return Some(Arc::new(Geom2dParabola::from_axes(ax, p.focal)));
    }
    if let Some(h) = curve.gp_hyperbola() {
        // `ProjLib_Plane::Project(gp_Hypr)` (`cxx:158-169`): project the
        // position, keep both radii.
        let p2d = projlib::eval_pln_pnt2d(&pln, &h.location());
        let (xx, xy) = projlib::eval_pln_dir2d(&pln, h.position().x_direction());
        let (yx, yy) = projlib::eval_pln_dir2d(&pln, h.position().y_direction());
        let vx = GpDir2d::new(xx, xy).ok()?;
        let vy = GpDir2d::new(yx, yy).ok()?;
        let ax = GpAx22d::new(p2d, vx, vy).ok()?;
        return Some(Arc::new(Geom2dHyperbola::from_axes(
            ax,
            h.major_radius,
            h.minor_radius,
        )));
    }
    None
}

/// `ProjLib_ProjectOnPlane.cxx:663-669`: a circle / ellipse keeps its analytic
/// projection unless one of the projected axes, or their cross product, is
/// shorter than `Precision::Approximation()`; that is the `myIsApprox` switch
/// into `PerformApprox` (`cxx:773-781`).
fn conic_projection_is_analytic(pln: &GpPln, axis: &GpAx2) -> bool {
    let ax3 = pln.position();
    let dir = ax3.direction();
    let vdx = projlib::project_vec(
        &ax3,
        &dir,
        &GpVec::from_xyz(axis.x_direction().xyz()),
    );
    let vdy = projlib::project_vec(
        &ax3,
        &dir,
        &GpVec::from_xyz(axis.y_direction().xyz()),
    );
    let tol2 = occt_core::precision::APPROXIMATION * occt_core::precision::APPROXIMATION;
    vdx.square_magnitude() >= tol2
        && vdy.square_magnitude() >= tol2
        && vdx.cross_square_magnitude(&vdy) >= tol2
}

fn pln_from_surface(surf: &dyn Surface) -> Option<GpPln> {
    // `BRep_Tool::CurveOnPlane` / `GeomAdaptor_Surface(GP)` use the plane's own
    // `Position()` (`BRep_Tool.cxx:421-438`, `:469-479`), not a frame rebuilt
    // from `D1(0,0)`. Prefer `gp_pln` so left-handed / placed Ax3 stay intact.
    if let Some(pln) = surf.gp_pln() {
        return Some(pln);
    }
    let o = surf.d0(0.0, 0.0);
    let (_, du, dv) = surf.d1(0.0, 0.0);
    let z = GpDir::from_vec(&du.crossed(&dv)).ok()?;
    if let Ok(x) = GpDir::from_vec(&du) {
        if let Ok(ax) = GpAx3::new(o, z, &x) {
            return Some(GpPln::new(ax));
        }
    }
    Some(GpPln::new(GpAx3::from_ax1(&GpAx1::new(o, z))))
}

