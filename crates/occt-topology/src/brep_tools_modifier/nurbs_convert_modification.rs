//! `BRepTools_NurbsConvertModification`
//! (`BRepTools_NurbsConvertModification.cxx:227-928`).
//!
//! Converts non-NURBS geometry to BSpline. `NewSurface` / `NewCurve` /
//! `NewPoint` / `Continuity` follow the cxx control flow. `NewCurve2d` ports
//! the degenerated, already-NURBS, plane-`ProjLib_ComputeApprox`, polar
//! `ProjLib_ComputeApproxOnPolarSurface`, and closed-edge dual-pass arms.

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::Arc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::bspl::knots::reparametrize;
use occt_core::convert::ParameterisationType;
use occt_core::gp::GpVec2d;
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{INFINITE, PCONFUSION};
use occt_core::toploc::TopLocLocation;
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::convert_bspl::{curve_to_bspline_curve, surface_to_bspline_surface};
use occt_geom::projlib::{ComputeApprox, ComputeApproxOnPolarSurface};
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::surface_kind::is_plane_type;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::curve_to_bspline_curve_bspl;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface_range;
use crate::brep_tools::{eval_and_update_tol, is_really_closed, uv_bounds};
use crate::shape::{Edge, Face, TopoShape};
use crate::tgeometry::GeometryRegistry;

use super::modification::{
    geom_abs_shape_from_u8, Modification, NewCurveInfo, NewParameterInfo, NewPointInfo,
    NewSurfaceInfo,
};

/// Pointer-identity key for `myMap` (`NCollection_IndexedDataMap` of
/// `Handle(Standard_Transient)`).
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
struct GeomKey(usize);

fn curve_key(c: &Arc<dyn Curve>) -> GeomKey {
    GeomKey(Arc::as_ptr(c) as *const () as usize)
}

fn surface_key(s: &Arc<dyn Surface>) -> GeomKey {
    GeomKey(Arc::as_ptr(s) as *const () as usize)
}

fn curve2d_key(c: &Arc<dyn Curve2d>) -> GeomKey {
    GeomKey(Arc::as_ptr(c) as *const () as usize)
}

/// `BRepTools_NurbsConvertModification`
/// (`BRepTools_NurbsConvertModification.hxx`).
#[derive(Default)]
pub struct NurbsConvertModification {
    /// `myMap` (`hxx`): original geometry -> converted BSpline.
    my_map_curve: RefCell<HashMap<GeomKey, Arc<dyn Curve>>>,
    my_map_surface: RefCell<HashMap<GeomKey, Arc<dyn Surface>>>,
    my_map_curve2d: RefCell<HashMap<GeomKey, Arc<dyn Curve2d>>>,
    /// `myUpdatedEdges` (`GetUpdatedEdges`).
    my_updated_edges: RefCell<Vec<TopoShape>>,
    /// `myled` (`hxx`): closed edges already processed on the first pass.
    myled: RefCell<Vec<TopoShape>>,
    /// `mylcu` (`hxx`): second pcurves stored for the closed-edge second pass.
    mylcu: RefCell<Vec<Arc<dyn Curve2d>>>,
}

impl NurbsConvertModification {
    /// `BRepTools_NurbsConvertModification()` (`cxx:227`).
    pub fn new() -> Self {
        Self::default()
    }

    /// `GetUpdatedEdges()` (`cxx:990+`).
    pub fn updated_edges(&self) -> Vec<TopoShape> {
        self.my_updated_edges.borrow().clone()
    }

    /// Closed-edge arm of `NewCurve2d` (`cxx:757-926`).
    fn new_curve2d_closed(
        &self,
        edge: &Edge,
        face: &Face,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
        a_base_c2d: &Arc<dyn Curve2d>,
        f2d: f64,
        l2d: f64,
        tol: f64,
        is_convert_2d: bool,
    ) -> Option<Arc<dyn Curve2d>> {
        // First / second pass over `myled` / `mylcu`.
        let already = {
            let led = self.myled.borrow();
            led.iter().position(|stored| {
                crate::topo_tools::is_same_occurrence(stored, e)
            })
        };
        if let Some(idx) = already {
            // Second tour (`cxx:875-885`).
            let c2d = self.mylcu.borrow().get(idx)?.clone();
            if !(c2d.is_bspline2d() || c2d.is_bezier2d()) {
                return None;
            }
            let curve2d: Arc<dyn Curve2d> = Arc::new(curve_to_bspline_curve_bspl(
                c2d.as_ref(),
                ParameterisationType::TgtThetaOver2,
            )?);
            self.my_map_curve2d
                .borrow_mut()
                .insert(curve2d_key(a_base_c2d), curve2d.clone());
            return Some(curve2d);
        }

        let c2d = Arc::new(Geom2dTrimmedCurve::new(a_base_c2d.clone(), f2d, l2d));
        let mut e_rev = e.clone();
        e_rev.reverse();
        let edge_rev = Edge::wrap(e_rev)?;
        let (c2d_bis, f2d_bis, l2d_bis) = curve_on_surface_range(&edge_rev, face)?;
        let c2d_bis = Arc::new(Geom2dTrimmedCurve::new(c2d_bis, f2d_bis, l2d_bis));

        let mut c3d = GeometryRegistry::global().edge_curve(e);
        if c3d.is_none() {
            // `cxx:769-788`: null 3d curve — copy the trimmed pcurve when
            // `isConvert2d`, otherwise refuse.
            if is_convert_2d {
                let curve2d: Arc<dyn Curve2d> = Arc::from(c2d.clone_dyn());
                self.my_map_curve2d
                    .borrow_mut()
                    .insert(curve2d_key(a_base_c2d), curve2d.clone());
                return Some(curve2d);
            }
            return None;
        }
        if let Some(ne_c) = GeometryRegistry::global().edge_curve(new_e) {
            c3d = Some(ne_c);
        }
        let c3d = c3d?;
        let (f3d, l3d) = if let Some(ne) = Edge::wrap(new_e.clone()) {
            BRepTool::edge_parameters(&ne)
        } else {
            BRepTool::edge_parameters(edge)
        };

        let mut s = GeometryRegistry::global().face_surface(f)?;
        let new_f_nullish = crate::topo_tools::is_same_occurrence(f, new_f)
            || GeometryRegistry::global().face_surface(new_f).is_none();
        if new_f_nullish {
            self.mylcu.borrow_mut().push(c2d_bis.clone());
            if c2d.is_bspline2d() || c2d.is_bezier2d() {
                if is_convert_2d {
                    let curve2d: Arc<dyn Curve2d> = Arc::from(c2d.clone_dyn());
                    let new_tol = eval_and_update_tol(
                        &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
                        &c3d,
                        &curve2d,
                        &s,
                        f3d,
                        l3d,
                    );
                    if new_tol > tol {
                        self.my_updated_edges.borrow_mut().push(new_e.clone());
                    }
                    self.my_map_curve2d
                        .borrow_mut()
                        .insert(curve2d_key(a_base_c2d), curve2d.clone());
                    return Some(curve2d);
                }
                return None;
            }
        } else if let Some(ns) = GeometryRegistry::global().face_surface(new_f) {
            s = ns;
        }

        let (uinf, usup) = s.u_range();
        let (vinf, vsup) = s.v_range();
        let (du, dv) = enlarge_uv_window(s.as_ref(), uinf, usup, vinf, vsup);
        let windowed = GeomRectangularTrimmedSurface::window(
            s.clone(),
            uinf - du,
            usup + du,
            vinf - dv,
            vsup + dv,
        )
        .ok()
        .map(|w| {
            let a: Arc<dyn Surface> = Arc::new(w);
            a
        })
        .unwrap_or_else(|| s.clone());

        self.myled.borrow_mut().push(e.clone());
        let polar = ComputeApproxOnPolarSurface::with_dual_init(
            c2d.as_ref(),
            c2d_bis.as_ref(),
            c3d.as_ref(),
            windowed.as_ref(),
            tol,
        );
        if polar.is_done() {
            let curve2d: Arc<dyn Curve2d> = polar.bspline()?;
            if let Some(second) = polar.curve2d() {
                self.mylcu.borrow_mut().push(second);
            } else {
                self.mylcu.borrow_mut().push(c2d_bis);
            }
            let new_tol = eval_and_update_tol(
                &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
                &c3d,
                &curve2d,
                &s,
                f3d,
                l3d,
            );
            if new_tol > tol {
                self.my_updated_edges.borrow_mut().push(new_e.clone());
            }
            self.my_map_curve2d
                .borrow_mut()
                .insert(curve2d_key(a_base_c2d), curve2d.clone());
            return Some(curve2d);
        }
        let curve2d: Arc<dyn Curve2d> = Arc::new(curve_to_bspline_curve_bspl(
            c2d.as_ref(),
            ParameterisationType::TgtThetaOver2,
        )?);
        let new_tol = eval_and_update_tol(
            &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
            &c3d,
            &curve2d,
            &s,
            f3d,
            l3d,
        );
        if new_tol > tol {
            self.my_updated_edges.borrow_mut().push(new_e.clone());
        }
        self.mylcu.borrow_mut().push(c2d_bis);
        self.my_map_curve2d
            .borrow_mut()
            .insert(curve2d_key(a_base_c2d), curve2d.clone());
        Some(curve2d)
    }
}

/// UV enlargement used by both polar arms (`cxx:637-660`, `:820-842`).
fn enlarge_uv_window(s: &dyn Surface, uinf: f64, usup: f64, vinf: f64, vsup: f64) -> (f64, f64) {
    let mut u = (usup - uinf) * 0.1;
    let mut v = (vsup - vinf) * 0.1;
    if s.is_u_periodic() {
        let uperiod = s.u_period();
        if uperiod < (usup + 2.0 * u - uinf) {
            if uperiod <= (usup - uinf) {
                u = 0.0;
            } else {
                u = (uperiod - (usup - uinf)) * 0.5;
            }
        }
    }
    if s.is_v_periodic() {
        let vperiod = s.v_period();
        if vperiod < (vsup + 2.0 * v - vinf) {
            if vperiod <= (vsup - vinf) {
                v = 0.0;
            } else {
                v = (vperiod - (vsup - vinf)) * 0.5;
            }
        }
    }
    (u, v)
}


/// `IsConvert` (`cxx:344-365`): any pcurve whose surface or 2d curve is not
/// already BSpline/Bezier forces a convert of an already-NURBS 3d curve.
fn is_convert(edge: &Edge) -> bool {
    let ts = edge.0.tshape.read().unwrap();
    let Some(pc) = ts.edge_pcurves() else {
        return false;
    };
    let reg = GeometryRegistry::global();
    for (face_key, curves) in pc.curves.iter() {
        let ptr = reg.debug_repr_key(*face_key);
        let Some(surf) = reg.surface_at_ptr(ptr) else {
            continue;
        };
        for c2d in curves {
            let surf_nurbs = surf.is_bspline_surface() || surf.is_bezier_surface();
            let c2d_nurbs = c2d.is_bspline2d() || c2d.is_bezier2d();
            if !surf_nurbs || !c2d_nurbs {
                return true;
            }
        }
    }
    false
}

fn change_u_bounds(bs: &mut GeomBSplineSurface, new_u1: f64, new_u2: f64) {
    // `GeomLib_ChangeUBounds` (`cxx:60-67`).
    let (mut knots, mults) = bs.distinct_knots_and_mults_u();
    reparametrize(new_u1, new_u2, &mut knots);
    let flat = knot_sequence(&knots, &mults, bs.deg_u() as i32);
    bs.set_uknots(flat);
}

fn change_v_bounds(bs: &mut GeomBSplineSurface, new_v1: f64, new_v2: f64) {
    // `GeomLib_ChangeVBounds` (`cxx:69-76`).
    let (mut knots, mults) = bs.distinct_knots_and_mults_v();
    reparametrize(new_v1, new_v2, &mut knots);
    let flat = knot_sequence(&knots, &mults, bs.deg_v() as i32);
    bs.set_vknots(flat);
}

impl Modification for NurbsConvertModification {
    /// `NewSurface` (`cxx:231-342`).
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
        let ss = GeometryRegistry::global().face_surface(f)?;
        // Already BSpline/Bezier (`cxx:250-254`).
        if ss.is_bspline_surface() || ss.is_bezier_surface() {
            return None;
        }
        let loc = f.location().clone();
        let tol = BRepTool::face_tolerance(&face);
        let tol_par = 0.1 * tol;
        let (curv_u1, curv_u2, curv_v1, curv_v2) = uv_bounds(&face);
        let mut u1 = curv_u1;
        let mut u2 = curv_u2;
        let mut v1 = curv_v1;
        let mut v2 = curv_v2;
        let (surf_u1, surf_u2) = ss.u_range();
        let (surf_v1, surf_v2) = ss.v_range();
        let is_up = ss.is_u_periodic();
        let is_vp = ss.is_v_periodic();

        // `cxx:267-282`.
        if (u1 - surf_u1).abs() <= tol_par {
            u1 = surf_u1;
        }
        if (u2 - surf_u2).abs() <= tol_par {
            u2 = surf_u2;
        }
        if (v1 - surf_v1).abs() <= tol_par {
            v1 = surf_v1;
        }
        if (v2 - surf_v2).abs() <= tol_par {
            v2 = surf_v2;
        }
        // `cxx:284-293`.
        if !is_up {
            u1 = surf_u1.max(curv_u1);
            u2 = surf_u2.min(curv_u2);
        }
        if !is_vp {
            v1 = surf_v1.max(curv_v1);
            v2 = surf_v2.min(curv_v2);
        }
        // `cxx:296-311`.
        if is_up {
            let up = ss.u_period();
            if u2 - u1 > up {
                u2 = u1 + up;
            }
        }
        if is_vp {
            let vp = ss.v_period();
            if v2 - v1 > vp {
                v2 = v1 + vp;
            }
        }

        let mut s: Arc<dyn Surface> = ss.clone();
        // `cxx:313-317`.
        if (surf_u1 - u1).abs() > tol
            || (surf_u2 - u2).abs() > tol
            || (surf_v1 - v1).abs() > tol
            || (surf_v2 - v2).abs() > tol
        {
            s = Arc::new(
                GeomRectangularTrimmedSurface::uv(s, u1, u2, v1, v2).ok()?,
            );
        }
        let (surf_u1, _) = s.u_range();
        let (surf_v1, _) = s.v_range();
        // `cxx:320`.
        let mut bs = surface_to_bspline_surface(s.as_ref()).ok()?;
        let (u_tol, v_tol) = Surface::uv_resolution(&bs, tol).unwrap_or((0.0, 0.0));
        // `cxx:328-335`.
        if (curv_u1 - surf_u1).abs() > u_tol && !Surface::is_u_periodic(&bs) {
            change_u_bounds(&mut bs, u1, u2);
        }
        if (curv_v1 - surf_v1).abs() > v_tol && !Surface::is_v_periodic(&bs) {
            change_v_bounds(&mut bs, v1, v2);
        }
        let out: Arc<dyn Surface> = Arc::new(bs);
        {
            let mut map = self.my_map_surface.borrow_mut();
            let key = surface_key(&ss);
            map.entry(key).or_insert_with(|| out.clone());
        }
        Some(NewSurfaceInfo {
            surface: out,
            location: loc,
            tolerance: tol,
            rev_wires: false,
            rev_face: false,
        })
    }

    /// `NewCurve` (`cxx:403-485`).
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = Edge::wrap(e.clone())?;
        let tol = BRepTool::edge_tolerance(&edge);
        if BRepTool::is_degenerated(&edge) {
            return Some(NewCurveInfo {
                curve: None,
                location: TopLocLocation::identity(),
                tolerance: tol,
            });
        }
        let Some((caux, loc)) = GeometryRegistry::global().edge_curve_with_location(e) else {
            return None;
        };
        let (first, last) = BRepTool::edge_parameters(&edge);
        // Already BSpline/Bezier (`cxx:426-434`).
        if caux.bspline_poles().is_some() || caux.bezier_poles().is_some() {
            if is_convert(&edge) {
                return Some(NewCurveInfo {
                    curve: Some(Arc::from(caux.clone_dyn())),
                    location: loc,
                    tolerance: tol,
                });
            }
            return None;
        }

        let tol_par = tol * 0.1;
        let mut c: Arc<dyn Curve> = caux.clone();
        // `cxx:440-455`.
        if c.is_periodic() {
            let p = c.period();
            let d = (last - first).abs();
            if !((d - p).abs() <= tol_par && last <= p) {
                c = Arc::new(GeomTrimmedCurve::new(c, first, last));
            }
        } else {
            c = Arc::new(GeomTrimmedCurve::new(c, first, last));
        }
        // `cxx:463`: `CurveToBSplineCurve(C)` default parameterisation.
        let mut bc = curve_to_bspline_curve(c.as_ref(), ParameterisationType::TgtThetaOver2).ok()?;
        let fnew = bc.first_parameter();
        let lnew = bc.last_parameter();
        // `cxx:469-478`.
        if !bc.is_periodic() {
            let u_tol = bc.resolution(tol);
            if (first - fnew).abs() > u_tol || (last - lnew).abs() > u_tol {
                let (mut knots, _) = bc.distinct_knots_and_mults();
                reparametrize(first, last, &mut knots);
                bc.set_knots(&knots).ok()?;
            }
        }
        let out: Arc<dyn Curve> = Arc::new(bc);
        {
            let mut map = self.my_map_curve.borrow_mut();
            map.entry(curve_key(&caux)).or_insert_with(|| out.clone());
        }
        Some(NewCurveInfo {
            curve: Some(out),
            location: loc,
            tolerance: tol,
        })
    }

    /// `NewPoint` (`cxx:522-525`): never modifies vertices.
    fn new_point(&self, _v: &TopoShape) -> Option<NewPointInfo> {
        None
    }

    /// `NewCurve2d` (`cxx:529-928`) — degenerated / NURBS-copy / plane approx.
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<Arc<dyn Curve2d>> {
        let edge = Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let tol = BRepTool::edge_tolerance(&edge);
        let (a_base_c2d, f2d, l2d) = curve_on_surface_range(&edge, &face)?;
        let c3d = GeometryRegistry::global().edge_curve(e);
        let is_convert_2d = c3d
            .as_ref()
            .map(|c| c.bspline_poles().is_none() && c.bezier_poles().is_none())
            .unwrap_or(false)
            || is_convert(&edge);

        // Degenerated (`cxx:548-558`).
        if BRepTool::is_degenerated(&edge) {
            let mut c2d = a_base_c2d.clone();
            if c2d.trimmed_basis().is_none() {
                c2d = Arc::new(Geom2dTrimmedCurve::new(c2d, f2d, l2d));
            }
            let curve2d = curve_to_bspline_curve_bspl(
                c2d.as_ref(),
                ParameterisationType::TgtThetaOver2,
            )?;
            let out: Arc<dyn Curve2d> = Arc::new(curve2d);
            self.my_map_curve2d
                .borrow_mut()
                .insert(curve2d_key(&a_base_c2d), out.clone());
            return Some(out);
        }

        // Closed seam path (`cxx:560` else at `:757`).
        if is_really_closed(&edge, &face) {
            return self.new_curve2d_closed(
                &edge,
                &face,
                e,
                f,
                new_e,
                new_f,
                &a_base_c2d,
                f2d,
                l2d,
                tol,
                is_convert_2d,
            );
        }

        // Non-closed (`cxx:561-756`).
        let mut c2d = a_base_c2d.clone();
        let mut f2d = f2d;
        let mut l2d = l2d;
        if let Some(basis) = c2d.trimmed_basis() {
            c2d = Arc::from(basis.clone_dyn());
        }
        let fc = c2d.first_parameter();
        let lc = c2d.last_parameter();
        if !c2d.is_periodic() {
            if fc - f2d > PCONFUSION {
                f2d = fc;
            }
            if l2d - lc > PCONFUSION {
                l2d = lc;
            }
        }
        c2d = Arc::new(Geom2dTrimmedCurve::new(c2d, f2d, l2d));

        // `cxx:589-596`: prefer the rebuilt edge's 3d curve when present.
        let c3d = GeometryRegistry::global()
            .edge_curve(new_e)
            .or_else(|| GeometryRegistry::global().edge_curve(e))?;
        let (f3d, l3d) = if let Some(ne) = Edge::wrap(new_e.clone()) {
            BRepTool::edge_parameters(&ne)
        } else {
            BRepTool::edge_parameters(&edge)
        };

        let mut s = GeometryRegistry::global().face_surface(f)?;
        if is_plane_type(s.as_ref()) {
            // `cxx:672-698`: `ProjLib_ComputeApprox` on the plane.
            let approx = ComputeApprox::with_surface_curve_tol(c3d.as_ref(), s.as_ref(), tol);
            let curve2d: Arc<dyn Curve2d> = if let Some(bs) = approx.bspline() {
                bs
            } else if let Some(bez) = approx.bezier() {
                let converted = curve_to_bspline_curve_bspl(
                    bez.as_ref(),
                    ParameterisationType::TgtThetaOver2,
                )?;
                Arc::new(converted)
            } else {
                return None;
            };
            let new_tol = eval_and_update_tol(
                &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
                &c3d,
                &curve2d,
                &s,
                f3d,
                l3d,
            );
            if new_tol > tol {
                self.my_updated_edges.borrow_mut().push(new_e.clone());
            }
            self.my_map_curve2d
                .borrow_mut()
                .insert(curve2d_key(&a_base_c2d), curve2d.clone());
            return Some(curve2d);
        }

        // `cxx:609-636`: when newF carries no new surface (same occurrence),
        // an already-NURBS pcurve is copied only if `isConvert2d`.
        let new_face_surf = Face::wrap(new_f.clone())
            .and_then(|nf| GeometryRegistry::global().face_surface(&nf.0));
        let new_f_is_nullish = new_face_surf.is_none()
            || crate::topo_tools::is_same_occurrence(f, new_f);
        if new_f_is_nullish && (c2d.is_bspline2d() || c2d.is_bezier2d()) {
            if is_convert_2d {
                let curve2d = Arc::from(c2d.clone_dyn());
                let new_tol = eval_and_update_tol(
                    &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
                    &c3d,
                    &curve2d,
                    &s,
                    f3d,
                    l3d,
                );
                if new_tol > tol {
                    self.my_updated_edges.borrow_mut().push(new_e.clone());
                }
                self.my_map_curve2d
                    .borrow_mut()
                    .insert(curve2d_key(&a_base_c2d), curve2d.clone());
                return Some(curve2d);
            }
            return None;
        }

        if let Some(ns) = new_face_surf {
            s = ns;
        }

        // `cxx:637-755`: `ProjLib_ComputeApproxOnPolarSurface` on an enlarged
        // UV window of the (possibly converted) surface.
        let (uinf, usup) = s.u_range();
        let (vinf, vsup) = s.v_range();
        let (du, dv) = enlarge_uv_window(s.as_ref(), uinf, usup, vinf, vsup);
        let windowed = GeomRectangularTrimmedSurface::window(
            s.clone(),
            uinf - du,
            usup + du,
            vinf - dv,
            vsup + dv,
        )
        .ok()
        .map(|w| {
            let a: Arc<dyn Surface> = Arc::new(w);
            a
        })
        .unwrap_or_else(|| s.clone());

        let polar = ComputeApproxOnPolarSurface::with_init_curve(
            c2d.as_ref(),
            c3d.as_ref(),
            windowed.as_ref(),
            tol,
        );
        let curve2d: Arc<dyn Curve2d> = if polar.is_done() {
            if let Some(mut bs) = polar.bspline() {
                if s.is_u_periodic() || s.is_v_periodic() {
                    let mut a_min_dist = INFINITE;
                    if s.is_u_periodic() {
                        a_min_dist = a_min_dist.min(0.5 * s.u_period());
                    }
                    if s.is_v_periodic() {
                        a_min_dist = a_min_dist.min(0.5 * s.v_period());
                    }
                    a_min_dist *= a_min_dist;
                    let a_pf = a_base_c2d.d0(f2d);
                    let a_new_pf = bs.d0(f2d);
                    let a_t = GpVec2d::new(a_pf.x() - a_new_pf.x(), a_pf.y() - a_new_pf.y());
                    if a_t.square_magnitude() > a_min_dist {
                        let mut moved = (*bs).clone();
                        let mut trsf = occt_core::gp::GpTrsf2d::identity();
                        trsf.set_translation_vec(&a_t);
                        moved.transform(&trsf);
                        bs = Arc::new(moved);
                    }
                }
                bs
            } else {
                Arc::new(curve_to_bspline_curve_bspl(
                    c2d.as_ref(),
                    ParameterisationType::TgtThetaOver2,
                )?)
            }
        } else {
            Arc::new(curve_to_bspline_curve_bspl(
                c2d.as_ref(),
                ParameterisationType::TgtThetaOver2,
            )?)
        };
        let new_tol = eval_and_update_tol(
            &Edge::wrap(new_e.clone()).unwrap_or(edge.clone()),
            &c3d,
            &curve2d,
            &s,
            f3d,
            l3d,
        );
        if new_tol > tol {
            self.my_updated_edges.borrow_mut().push(new_e.clone());
        }
        self.my_map_curve2d
            .borrow_mut()
            .insert(curve2d_key(&a_base_c2d), curve2d.clone());
        Some(curve2d)
    }

    /// `NewParameter` — default false via `None` is wrong; cxx inherits
    /// `BRepTools_CopyModification` which returns false. Trait is pure, so
    /// answer `None`.
    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<NewParameterInfo> {
        None
    }

    /// `Continuity` — same as the source edge regularity.
    fn continuity(
        &self,
        e: &TopoShape,
        f1: &TopoShape,
        f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        let (Some(edge), Some(face1), Some(face2)) = (
            Edge::wrap(e.clone()),
            Face::wrap(f1.clone()),
            Face::wrap(f2.clone()),
        ) else {
            return GeomAbsShape::C0;
        };
        geom_abs_shape_from_u8(crate::tshape_continuity::stored_continuity(
            &edge, &face1, &face2,
        ))
    }
}
