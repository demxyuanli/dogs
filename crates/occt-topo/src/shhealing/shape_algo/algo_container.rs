//! `ShapeAlgo_AlgoContainer` (`ShapeAlgo_AlgoContainer.cxx`, ~642 lines).
//!
//! Methods that are thin forwards to already-ported helpers are wired here.
//! `ApproxBSplineCurve` 3d/2d (`cxx:117-386`) drives `GeomInt_WLApprox`.

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpPnt2d};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{APPROXIMATION, CONFUSION, PAPPROXIMATION, PCONFUSION};
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::{Curve, Surface};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;

use crate::brep_tool::BRepTool;
use crate::geom_int::WlApprox;
use crate::shape_fix_compose_shell::shape_analysis_face_uv_bounds;
use crate::int_tools_wline::{PntOn2S, WLine};
use crate::shape::{Face, TopoShape, Wire};
use crate::shape_analysis::outer_wire as shape_analysis_outer_wire;
use crate::shape_custom_surface::convert_to_periodic;
use crate::shape_upgrade::{
    c0_bspline2d_to_sequence_of_c1_bspline_curve, c0_bspline_to_sequence_of_c1_bspline_curve,
};
use crate::shhealing::shape_construct::{
    convert_curve_to_bspline_approx, convert_surface_to_bspline, CONVERT_TO_BSPLINE_MAX_DEGREE,
};
use crate::shhealing::wire_fix::{first_vertex, last_vertex};

/// `ShapeAlgo_AlgoContainer` (`ShapeAlgo_AlgoContainer.hxx`).
///
/// `myTC` (`ShapeAlgo_ToolContainer`) is UNPORTED as a separate type; the
/// methods that used it are inlined through the helpers already ported.
#[derive(Debug, Default, Clone)]
pub struct ShapeAlgoAlgoContainer;

impl ShapeAlgoAlgoContainer {
    /// `ShapeAlgo_AlgoContainer()` (`cxx:54-57`).
    pub fn new() -> Self {
        Self
    }

    /// `ConnectNextWire` (`cxx:61-113`).
    pub fn connect_next_wire(
        &self,
        sewd: &mut Vec<crate::shape::Edge>,
        next: &mut Vec<crate::shape::Edge>,
        maxtol: f64,
        precision: f64,
        distmin: &mut f64,
        revsewd: &mut bool,
        revnextsewd: &mut bool,
    ) -> bool {
        *distmin = 0.0;
        *revsewd = false;
        *revnextsewd = false;
        if next.is_empty() {
            return true;
        }
        if sewd.is_empty() {
            sewd.append(next);
            return true;
        }
        let check = check_shape_connect(sewd, next, precision, maxtol);
        *distmin = check.tailhead;
        if check.tailhead > precision
            && check.tailtail > precision
            && (has(check.status, DONE4) || has(check.status, DONE3))
        {
            sewd.reverse();
            for e in sewd.iter_mut() {
                e.0.reverse();
            }
            *distmin = check.headhead;
            *revsewd = true;
            if has(check.status, DONE3) {
                next.reverse();
                for e in next.iter_mut() {
                    e.0.reverse();
                }
                *revnextsewd = true;
                *distmin = check.headtail;
            }
        } else if !has(check.status, FAIL) && !has(check.status, DONE5) {
            next.reverse();
            for e in next.iter_mut() {
                e.0.reverse();
            }
            *revnextsewd = true;
            *distmin = check.tailtail;
        }
        let ok = !has(check.status, FAIL);
        if ok {
            sewd.append(next);
        }
        ok
    }

    /// `ApproxBSplineCurve` 3d (`cxx:117-247`).
    pub fn approx_bspline_curve_3d(&self, bspline: &GeomBSplineCurve) -> Vec<Arc<dyn Curve>> {
        let mut seq: Vec<Arc<dyn Curve>> = Vec::new();
        if bspline.degree() != 1 {
            seq.push(Arc::new(bspline.clone()));
            return seq;
        }

        let nb_poles = bspline.nb_poles();
        let poles = &bspline.poles;
        let knots = bspline.distinct_knots();
        let mults = bspline.multiplicities();
        let deg = bspline.degree();

        let mut s_curve: Vec<GeomBSplineCurve> = Vec::new();
        let mut jpole: usize = 1;
        let mut pole_index: usize = 0;
        let mut i1: usize = 0;
        for ipole in 0..nb_poles.saturating_sub(1) {
            if poles[ipole].is_equal_with_tolerance(&poles[ipole + 1], CONFUSION) {
                if jpole == 1 {
                    pole_index += 1;
                } else {
                    let nb_new = jpole - deg + 1;
                    let mut new_poles = Vec::with_capacity(jpole);
                    let mut new_weigs = vec![1.0; jpole];
                    let mut new_knots = Vec::with_capacity(nb_new);
                    let mut new_mults = Vec::with_capacity(nb_new);
                    for j in 0..nb_new {
                        new_knots.push(knots[i1 + j]);
                        new_mults.push(mults[i1 + j]);
                    }
                    if !new_mults.is_empty() {
                        new_mults[0] = (deg + 1) as i32;
                        let last = new_mults.len() - 1;
                        new_mults[last] = (deg + 1) as i32;
                    }
                    for j in 0..jpole {
                        new_weigs[j] = bspline.weight((pole_index + 1) as i32);
                        new_poles.push(poles[pole_index]);
                        pole_index += 1;
                    }
                    if let Ok(new_c) = GeomBSplineCurve::rational(
                        new_poles,
                        new_weigs,
                        occt_core::bspl::banded_interp::knot_sequence(
                            &new_knots,
                            &new_mults,
                            deg as i32,
                        ),
                        deg,
                    ) {
                        s_curve.push(new_c);
                    }
                    i1 = ipole + 1;
                    jpole = 1;
                }
            } else {
                jpole += 1;
            }
        }

        let mut nbcurves = s_curve.len();
        if nbcurves == 0 {
            nbcurves = 1;
            s_curve.push(bspline.clone());
        }

        for itab in 0..nbcurves {
            let mycurve = &s_curve[itab];
            let jpole = mycurve.nb_poles();
            let modif = if jpole > 2 {
                let new_p = &mycurve.poles;
                let mut wl = WLine::new();
                for j in 0..jpole {
                    let mut p = PntOn2S {
                        p: GpPnt::zero(),
                        u1: 0.0,
                        v1: 0.0,
                        u2: 0.0,
                        v2: 0.0,
                    };
                    p.set_value(new_p[j], 0.0, 0.0, 1.0, 1.0);
                    wl.add(p);
                }
                let mut theapp3d = WlApprox::new();
                let tol = APPROXIMATION;
                theapp3d.set_parameters(tol, tol, 4, 8, 0, 30, true, Default::default());
                let indicemin = 1;
                let indicemax = jpole as i32;
                theapp3d.perform_line(&wl, true, false, false, indicemin, indicemax);
                if !theapp3d.is_done() || theapp3d.nb_multi_curves() != 1 {
                    mycurve.clone()
                } else if let Some(mbspc) = theapp3d.value(1) {
                    GeomBSplineCurve::from_poles_knots_mults(
                        mbspc.poles3d.clone(),
                        mbspc.knots.clone(),
                        mbspc.mults.clone(),
                        mbspc.degree.max(0) as usize,
                    )
                    .unwrap_or_else(|_| mycurve.clone())
                } else {
                    mycurve.clone()
                }
            } else {
                mycurve.clone()
            };
            seq.push(Arc::new(modif));
        }
        seq
    }

    /// `ApproxBSplineCurve` 2d (`cxx:251-386`).
    pub fn approx_bspline_curve_2d(&self, bspline: &Geom2dBSplineCurve) -> Vec<Arc<dyn Curve2d>> {
        let mut seq: Vec<Arc<dyn Curve2d>> = Vec::new();
        if bspline.degree() != 1 {
            seq.push(Arc::new(bspline.clone()));
            return seq;
        }

        let nb_poles = bspline.nb_poles();
        let (uknots, umults) = bspline.distinct_knots_and_mults();
        let deg = bspline.degree();

        let mut s_curve: Vec<Geom2dBSplineCurve> = Vec::new();
        let mut jpole: usize = 1;
        let mut pole_index: usize = 1;
        let mut i1: usize = 0;
        for ipole in 1..nb_poles {
            let p_cur = bspline.pole(ipole).unwrap_or_else(|| GpPnt2d::new(0.0, 0.0));
            let p_nxt = bspline
                .pole(ipole + 1)
                .unwrap_or_else(|| GpPnt2d::new(0.0, 0.0));
            if p_cur.is_equal(&p_nxt, PCONFUSION) {
                if jpole == 1 {
                    pole_index += 1;
                } else {
                    let nb_new = jpole - deg + 1;
                    let mut xs = Vec::with_capacity(jpole);
                    let mut ys = Vec::with_capacity(jpole);
                    let mut new_weigs = vec![1.0; jpole];
                    let mut new_knots = Vec::with_capacity(nb_new);
                    let mut new_mults = Vec::with_capacity(nb_new);
                    for j in 0..nb_new {
                        new_knots.push(uknots[i1 + j]);
                        new_mults.push(umults[i1 + j]);
                    }
                    if !new_mults.is_empty() {
                        new_mults[0] = (deg + 1) as i32;
                        let last = new_mults.len() - 1;
                        new_mults[last] = (deg + 1) as i32;
                    }
                    for j in 0..jpole {
                        new_weigs[j] = bspline.weight(pole_index);
                        if let Some(p) = bspline.pole(pole_index) {
                            xs.push(p.x());
                            ys.push(p.y());
                        }
                        pole_index += 1;
                    }
                    let flat = occt_core::bspl::banded_interp::knot_sequence(
                        &new_knots,
                        &new_mults,
                        deg as i32,
                    );
                    if let Ok(new_c) = Geom2dBSplineCurve::rational(xs, ys, new_weigs, flat, deg)
                    {
                        s_curve.push(new_c);
                    }
                    i1 = ipole;
                    jpole = 1;
                }
            } else {
                jpole += 1;
            }
        }

        let mut nbcurves = s_curve.len();
        if nbcurves == 0 {
            nbcurves = 1;
            s_curve.push(bspline.clone());
        }

        for itab in 0..nbcurves {
            let mycurve = &s_curve[itab];
            let jpole = mycurve.nb_poles();
            let modif = if jpole > 10 {
                // `cxx:341-350`: `P` is default-constructed `(0,0,0)`; UV from 2d poles.
                let mut wl = WLine::new();
                for j in 1..=jpole {
                    let p2 = mycurve.pole(j).unwrap_or_else(|| GpPnt2d::new(0.0, 0.0));
                    let mut p = PntOn2S {
                        p: GpPnt::zero(),
                        u1: 0.0,
                        v1: 0.0,
                        u2: 0.0,
                        v2: 0.0,
                    };
                    p.set_value(GpPnt::zero(), p2.x(), p2.y(), 1.0, 1.0);
                    wl.add(p);
                }
                let mut theapp3d = WlApprox::new();
                let tol = PAPPROXIMATION;
                theapp3d.set_parameters(tol, tol, 4, 8, 0, 30, true, Default::default());
                theapp3d.perform_line(&wl, false, true, false, 1, jpole as i32);
                if !theapp3d.is_done() || theapp3d.nb_multi_curves() != 1 {
                    mycurve.clone()
                } else if let Some(mbspc) = theapp3d.value(1) {
                    let flat = occt_core::bspl::banded_interp::knot_sequence(
                        &mbspc.knots,
                        &mbspc.mults,
                        mbspc.degree,
                    );
                    let xs: Vec<f64> = mbspc.poles2d_s1.iter().map(|p| p.x()).collect();
                    let ys: Vec<f64> = mbspc.poles2d_s1.iter().map(|p| p.y()).collect();
                    Geom2dBSplineCurve::new(xs, ys, flat, mbspc.degree.max(0) as usize)
                        .unwrap_or_else(|_| mycurve.clone())
                } else {
                    mycurve.clone()
                }
            } else {
                mycurve.clone()
            };
            seq.push(Arc::new(modif));
        }
        seq
    }

    /// `C0ShapeToC1Shape` (`cxx:390-399`).
    pub fn c0_shape_to_c1_shape(&self, shape: &TopoShape, tol: f64) -> TopoShape {
        use occt_core::kernel::geomabs::Shape as GeomAbsShape;
        use crate::shhealing::ShapeDivideContinuity;
        let mut sdc = ShapeDivideContinuity::new();
        sdc.init(shape);
        sdc.set_tolerance(tol);
        sdc.set_boundary_criterion(GeomAbsShape::C1);
        sdc.set_surface_criterion(GeomAbsShape::C1);
        sdc.perform();
        sdc.result().cloned().unwrap_or_else(|| shape.clone())
    }

    /// `ConvertSurfaceToBSpline` (`cxx:403-419`).
    pub fn convert_surface_to_bspline(
        &self,
        surf: &dyn Surface,
        uf: f64,
        ul: f64,
        vf: f64,
        vl: f64,
    ) -> Option<GeomBSplineSurface> {
        convert_surface_to_bspline(
            surf,
            uf,
            ul,
            vf,
            vl,
            CONFUSION,
            GeomAbsShape::C1,
            100,
            CONVERT_TO_BSPLINE_MAX_DEGREE,
        )
    }

    /// `HomoWires` (`cxx:423-632`).
    ///
    /// Full parametric homogenisation lives in
    /// `occt_exchange::iges_read::ruled_surface`. This entry returns false;
    /// callers that need it use the exchange helper.
    pub fn homo_wires(
        &self,
        _wire_in1: &Wire,
        _wire_in2: &Wire,
        _wire_out1: &mut Wire,
        _wire_out2: &mut Wire,
        _by_param: bool,
    ) -> bool {
        // ShapeAlgo_AlgoContainer.cxx:423-632
        false
    }

    /// `C0BSplineToSequenceOfC1BSplineCurve` 3d (`cxx:636-641`).
    pub fn c0_bspline_to_sequence_of_c1_3d(
        &self,
        bs: &dyn Curve,
    ) -> Option<Vec<Arc<dyn Curve>>> {
        c0_bspline_to_sequence_of_c1_bspline_curve(bs)
    }

    /// `C0BSplineToSequenceOfC1BSplineCurve` 2d (`cxx:645-650`).
    pub fn c0_bspline_to_sequence_of_c1_2d(
        &self,
        bs: &dyn Curve2d,
    ) -> Option<Vec<Arc<dyn Curve2d>>> {
        c0_bspline2d_to_sequence_of_c1_bspline_curve(bs)
    }

    /// `OuterWire` (`cxx:654-657`) → `ShapeAnalysis::OuterWire`.
    pub fn outer_wire(&self, face: &Face) -> Option<Wire> {
        shape_analysis_outer_wire(face)
    }

    /// `ConvertToPeriodic` (`cxx:661-666`).
    pub fn convert_to_periodic(&self, surf: Arc<dyn Surface>) -> Option<Arc<dyn Surface>> {
        convert_to_periodic(&surf, CONFUSION)
    }

    /// `GetFaceUVBounds` (`cxx:670-677` → `ShapeAnalysis::GetFaceUVBounds`).
    pub fn get_face_uv_bounds(&self, face: &Face) -> (f64, f64, f64, f64) {
        shape_analysis_face_uv_bounds(face)
    }

    /// `ConvertCurveToBSpline` (`cxx:681-697`).
    pub fn convert_curve_to_bspline(
        &self,
        c3d: &dyn Curve,
        first: f64,
        last: f64,
        tol3d: f64,
        continuity: GeomAbsShape,
        max_segments: i32,
        max_degree: i32,
    ) -> Option<GeomBSplineCurve> {
        convert_curve_to_bspline_approx(
            c3d,
            first,
            last,
            tol3d,
            continuity,
            max_segments,
            max_degree,
        )
    }
}

const DONE1: i32 = 0x0001;
const DONE2: i32 = 0x0002;
const DONE3: i32 = 0x0004;
const DONE4: i32 = 0x0008;
const DONE5: i32 = 0x0010;
const DONE6: i32 = 0x0020;
const FAIL1: i32 = 0x0100;
const FAIL2: i32 = 0x0200;
const FAIL: i32 = 0xff00;

fn has(bits: i32, mask: i32) -> bool {
    bits & mask != 0
}

struct ConnectCheck {
    status: i32,
    tailhead: f64,
    tailtail: f64,
    headhead: f64,
    headtail: f64,
}

fn boundary_ends(edges: &[crate::shape::Edge]) -> Option<(GpPnt, GpPnt)> {
    let first = edges.first()?;
    let last = edges.last()?;
    let head = first_vertex(first)?;
    let tail = last_vertex(last)?;
    Some((BRepTool::vertex_point(&head), BRepTool::vertex_point(&tail)))
}

fn check_shape_connect(
    prev: &[crate::shape::Edge],
    next: &[crate::shape::Edge],
    precision: f64,
    prec: f64,
) -> ConnectCheck {
    let (Some((pf, pl)), Some((p1, p2))) = (boundary_ends(prev), boundary_ends(next)) else {
        return ConnectCheck {
            status: FAIL1,
            tailhead: 0.0,
            tailtail: 0.0,
            headhead: 0.0,
            headtail: 0.0,
        };
    };
    let tailhead = p1.distance(&pl);
    let tailtail = p2.distance(&pl);
    let headhead = p1.distance(&pf);
    let headtail = p2.distance(&pf);
    let mut dm1 = tailhead;
    let mut dm2 = headtail;
    let mut res1 = 0;
    let mut res2 = 0;
    if tailhead > tailtail {
        res1 = 1;
        dm1 = tailtail;
    }
    if headtail > headhead {
        res2 = 1;
        dm2 = headhead;
    }
    let mut result = res1;
    let min3d = dm1.min(dm2);
    if dm1 > dm2 {
        result = res2 + 2;
    }
    let mut status = match result {
        1 => DONE2,
        2 => DONE3,
        3 => DONE4,
        _ => DONE1,
    };
    if res1 == 0 {
        status |= DONE5;
    }
    if res2 == 0 {
        status |= DONE6;
    }
    if min3d > precision.max(prec) {
        status = FAIL2;
    }
    let _ = (DONE1, DONE6);
    ConnectCheck {
        status,
        tailhead,
        tailtail,
        headhead,
        headtail,
    }
}
