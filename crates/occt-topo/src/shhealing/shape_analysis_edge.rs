//! ShapeAnalysis_Edge (ShapeAnalysis_Edge.cxx, ~1033 lines).
use std::sync::Arc;

use occt_core::gp::{GpPnt, GpPnt2d, GpVec2d};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::extrema_surf::{ExtremaExtAlgo, ExtremaExtFlag};
use occt_geom::gcpnts::{abscissa_point_with_tolerance, curve_length_range};
use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_extrema_dist_shape_shape::DistShapeShape;
use crate::brep_extrema_solution_elem::SupportType;
use crate::brep_measure::edge_length;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::pcurve_full::classify_surface_kind;
use crate::brep_surface::SurfaceKind;
use crate::shape::{Edge, Face, Vertex};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3,
    SHAPEEXTEND_DONE4, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_FAIL3, SHAPEEXTEND_OK,
};
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::is_same;

pub struct ShapeAnalysisEdge {
    status: i32,
}

impl Default for ShapeAnalysisEdge {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisEdge {
    pub fn new() -> Self {
        Self { status: 0 }
    }

    /// `Status` (`cxx:209-213`).
    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }

    pub fn has_curve3d(edge: &Edge) -> bool {
        BRepTool::edge_curve(edge).is_some()
    }

    /// `Curve3d` with default `orient=true` (`hxx:63-67`).
    pub fn curve3d(edge: &Edge) -> Option<(Arc<dyn Curve>, f64, f64)> {
        Self::curve3d_oriented(edge, true)
    }

    /// `Curve3d(..., orient)` (`cxx:72-96`).
    pub fn curve3d_oriented(edge: &Edge, orient: bool) -> Option<(Arc<dyn Curve>, f64, f64)> {
        let c = BRepTool::edge_curve_world(edge)?;
        let (mut f, mut l) = BRepTool::edge_parameters(edge);
        if orient && edge.0.orientation().is_reversed() {
            std::mem::swap(&mut f, &mut l);
        }
        Some((c, f, l))
    }

    pub fn first_vertex(edge: &Edge) -> Option<Vertex> {
        first_vertex(edge)
    }

    pub fn last_vertex(edge: &Edge) -> Option<Vertex> {
        last_vertex(edge)
    }

    /// `IsSeam(edge, face)` (`cxx:159-162`).
    pub fn is_seam(edge: &Edge, face: &Face) -> bool {
        BRepTool::is_closed_edge_face(edge, face)
    }

    /// `PCurve(edge, face, ..., orient)` (`cxx:135-152`).
    pub fn pcurve(
        edge: &Edge,
        face: &Face,
        orient: bool,
    ) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
        curve_on_surface_oriented(edge, face, orient)
    }

    /// `CheckCurve3dWithPCurve(edge, face)` (`cxx:370-425`).
    pub fn check_curve3d_with_pcurve(&mut self, edge: &Edge, face: &Face) -> bool {
        self.status = SHAPEEXTEND_OK;
        // `cxx:374-375`: `BRep_Tool::Surface(face, L)` then every surface value
        // lifted by `L` (`cxx:421-424`). `face_surface_world` already composes
        // `F.Location() * TF->Location()` (`BRep_Tool.cxx:123-141`), and the
        // companion `c3d` is world too (`cxx:107-114`), so both sides match.
        let Some(surf) = BRepTool::face_surface_world(face) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:385-388`: plane surfaces skip the check.
        if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
            return false;
        }
        let Some((c2d, f2d, l2d)) = Self::pcurve(edge, face, false) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some((c3d, f3d, l3d)) = Self::curve3d_oriented(edge, false) else {
            self.status |= SHAPEEXTEND_FAIL2;
            return false;
        };
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            return false;
        };
        let preci1 = BRepTool::vertex_tolerance(&v1);
        let preci2 = BRepTool::vertex_tolerance(&v2);
        let p2d1 = c2d.d0(f2d);
        let p2d2 = c2d.d0(l2d);
        self.check_points(
            &c3d.d0(f3d),
            &c3d.d0(l3d),
            &surf.d0(p2d1.x(), p2d1.y()),
            &surf.d0(p2d2.x(), p2d2.y()),
            preci1,
            preci2,
        )
    }

    /// `CheckPoints` (`cxx:429-446`).
    fn check_points(
        &mut self,
        p1a: &GpPnt,
        p1b: &GpPnt,
        p2a: &GpPnt,
        p2b: &GpPnt,
        preci1: f64,
        preci2: f64,
    ) -> bool {
        self.status = SHAPEEXTEND_OK;
        if p1a.square_distance(p2a) <= preci1 * preci1
            && p1b.square_distance(p2b) <= preci2 * preci2
        {
            return false;
        } else if p1a.distance(p2b) + p1b.distance(p2a) < p1a.distance(p2a) + p1b.distance(p2b) {
            self.status |= SHAPEEXTEND_DONE1;
        }
        true
    }

    /// `CheckVerticesWithCurve3d(edge, preci=-1, vtx=0)` (`cxx:450-493`).
    pub fn check_vertices_with_curve3d(&mut self, edge: &Edge, preci: f64, vtx: i32) -> bool {
        self.status = SHAPEEXTEND_OK;
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:457-458`: `BRep_Tool::Pnt(V1/V2)`, i.e. the world point.
        let p1v = BRepTool::vertex_point_world(&v1);
        let p2v = BRepTool::vertex_point_world(&v2);
        let Some((c3d, cf, cl)) = Self::curve3d_oriented(edge, true) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        if vtx != 2 {
            let p13d = c3d.d0(cf);
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v1)
            } else {
                preci
            };
            if p1v.distance(&p13d) > tol {
                self.status |= SHAPEEXTEND_DONE1;
            }
        }
        if vtx != 1 {
            let p23d = c3d.d0(cl);
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v2)
            } else {
                preci
            };
            if p2v.distance(&p23d) > tol {
                self.status |= SHAPEEXTEND_DONE2;
            }
        }
        self.status(SHAPEEXTEND_DONE)
    }

    /// `CheckVerticesWithPCurve(edge, face, preci=-1, vtx=0)` (`cxx:497-564`).
    pub fn check_vertices_with_pcurve(
        &mut self,
        edge: &Edge,
        face: &Face,
        preci: f64,
        vtx: i32,
    ) -> bool {
        self.status = SHAPEEXTEND_OK;
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:521-522`: `BRep_Tool::Pnt(V1/V2)`, i.e. the world point, compared
        // against the pcurve lifted by `L` (`cxx:502-503`, `:536-540`).
        let p1v = BRepTool::vertex_point_world(&v1);
        let p2v = BRepTool::vertex_point_world(&v2);
        let Some(surf) = BRepTool::face_surface_world(face) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some((c2d, cf, cl)) = Self::pcurve(edge, face, true) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        if vtx != 2 {
            let p1uv = c2d.d0(cf);
            let p12d = surf.d0(p1uv.x(), p1uv.y());
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v1)
            } else {
                preci
            };
            if p1v.distance(&p12d) > tol {
                self.status |= SHAPEEXTEND_DONE1;
            }
        }
        if vtx != 1 {
            let p2uv = c2d.d0(cl);
            let p22d = surf.d0(p2uv.x(), p2uv.y());
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v2)
            } else {
                preci
            };
            if p2v.distance(&p22d) > tol {
                self.status |= SHAPEEXTEND_DONE2;
            }
        }
        self.status(SHAPEEXTEND_DONE)
    }

    /// Empty-face `CheckSameParameter(edge, maxdev)` (`cxx:694-700` / `:704-835`).
    pub fn check_same_parameter(&mut self, edge: &Edge) -> (bool, f64) {
        self.status = SHAPEEXTEND_OK;
        match crate::shape_analysis_edge::check_same_parameter(edge, None) {
            Some(r) => {
                if r.done {
                    self.status |= SHAPEEXTEND_DONE1;
                }
                (r.done, r.maxdev)
            }
            None => {
                self.status |= SHAPEEXTEND_FAIL1;
                (false, 0.0)
            }
        }
    }

    /// `BoundUV(edge, face, first, last)` (`cxx:61-69`).
    pub fn bound_uv(edge: &Edge, face: &Face) -> Option<(GpPnt2d, GpPnt2d)> {
        let (c2d, uf, ul) = Self::pcurve(edge, face, false)?;
        Some((c2d.d0(uf), c2d.d0(ul)))
    }

    /// `GetEndTangent2d(edge, face, atend, pnt, v, dparam)` (`cxx:269-279` /
    /// `:283-366`).
    pub fn get_end_tangent2d(
        edge: &Edge,
        face: &Face,
        at_end: bool,
        dparam: f64,
    ) -> Option<(GpPnt2d, GpVec2d)> {
        let (c2d, cf, cl) = Self::pcurve(edge, face, false)?;
        let mut dpnew = dparam;
        let mut pnt = GpPnt2d::new(0.0, 0.0);
        let mut v = GpVec2d::new(0.0, 0.0);

        if dpnew > CONFUSION {
            let delta = (cl - cf) * dpnew;
            if delta.abs() < PCONFUSION {
                dpnew = 0.0;
            } else {
                let (par1, par2) = if at_end {
                    (cl, cl - delta)
                } else {
                    (cf, cf + delta)
                };
                pnt = c2d.d0(par1);
                let ptmp = c2d.d0(par2);
                v = if at_end {
                    GpVec2d::new(pnt.x() - ptmp.x(), pnt.y() - ptmp.y())
                } else {
                    GpVec2d::new(ptmp.x() - pnt.x(), ptmp.y() - pnt.y())
                };
                if v.square_magnitude() < PCONFUSION * PCONFUSION {
                    dpnew = 0.0;
                }
            }
        }

        if dpnew <= CONFUSION {
            let par = if at_end { cl } else { cf };
            let (p, d1) = c2d.d1(par);
            pnt = p;
            v = d1;
            if v.square_magnitude() < PCONFUSION * PCONFUSION {
                let (_, _, d2) = c2d.d2(par);
                v = d2;
                if v.square_magnitude() < PCONFUSION * PCONFUSION {
                    let (_, _, _, d3) = c2d.d3(par);
                    v = d3;
                    if v.square_magnitude() < PCONFUSION * PCONFUSION {
                        let p2 = c2d.d0(if at_end { cf } else { cl });
                        v = GpVec2d::new(p2.x() - pnt.x(), p2.y() - pnt.y());
                        if v.square_magnitude() < PCONFUSION * PCONFUSION {
                            return None;
                        }
                    }
                }
            }
            if edge.0.orientation() == Orientation::Reversed {
                v.reverse();
            }
        }
        Some((pnt, v))
    }

    /// `CheckVertexTolerance(edge, face, toler1, toler2)` (`cxx:672-679`):
    /// `checkAll = false`.
    pub fn check_vertex_tolerance_face(
        &mut self,
        edge: &Edge,
        face: &Face,
    ) -> (bool, f64, f64) {
        let (status, t1, t2) = check_vertex_tolerance(edge, Some(face), false);
        self.status = status;
        (self.status(SHAPEEXTEND_DONE), t1, t2)
    }

    /// `CheckVertexTolerance(edge, toler1, toler2)` (`cxx:683-690`):
    /// `checkAll = true`.
    pub fn check_vertex_tolerance(&mut self, edge: &Edge) -> (bool, f64, f64) {
        let (status, t1, t2) = check_vertex_tolerance(edge, None, true);
        self.status = status;
        (self.status(SHAPEEXTEND_DONE), t1, t2)
    }

    /// `CheckPCurveRange(theFirst, theLast, thePC)` (`cxx:999-1033`).
    pub fn check_pcurve_range(the_first: f64, the_last: f64, the_pc: &dyn Curve2d) -> bool {
        let eps = PCONFUSION;
        let mut is_valid = true;
        let mut is_periodic = the_pc.is_periodic();
        let mut a_period = f64::MAX;
        if is_periodic {
            a_period = the_pc.period();
        }
        let mut fp = the_pc.first_parameter();
        let mut lp = the_pc.last_parameter();
        if let Some(basis) = the_pc.trimmed_basis() {
            fp = basis.first_parameter();
            lp = basis.last_parameter();
            is_periodic = basis.is_periodic();
            if is_periodic {
                a_period = basis.period();
            }
        }
        if is_periodic && (the_last - the_first > a_period + eps) {
            is_valid = false;
        } else if !is_periodic && (the_first < fp - eps || the_last > lp + eps) {
            is_valid = false;
        }
        is_valid
    }

    /// `CheckOverlapping(theEdge1, theEdge2, theTolOverlap, theDomainDist)`
    /// (`cxx:894-995`). Updates `theTolOverlap` to the measured min distance
    /// when the domain branch runs.
    pub fn check_overlapping(
        &mut self,
        edge1: &Edge,
        edge2: &Edge,
        the_tol_overlap: &mut f64,
        the_domain_dist: f64,
    ) -> bool {
        let a_length1 = edge_length(edge1);
        let a_length2 = edge_length(edge2);
        let (a_first_edge, a_sec_edge) = if a_length1 >= a_length2 {
            (edge2, edge1)
        } else {
            (edge1, edge2)
        };
        let a_length = a_length1.min(a_length2);
        let a_step = a_length / 2.0;
        let mut is_overlap = is_overlap_part_edges(
            a_first_edge,
            a_sec_edge,
            *the_tol_overlap,
            a_step,
            0.0,
            a_length,
        );
        if is_overlap {
            self.status |= SHAPEEXTEND_DONE3;
            return is_overlap;
        }
        if the_domain_dist == 0.0 {
            return is_overlap;
        }

        let a_domain_tol = if the_domain_dist > a_length {
            a_length
        } else {
            the_domain_dist
        };
        let a_min_dist = DistShapeShape::new(
            &a_first_edge.0,
            &a_sec_edge.0,
            *the_tol_overlap,
            ExtremaExtFlag::MinMax,
            ExtremaExtAlgo::Grad,
        );
        let mut ares_tol = *the_tol_overlap;
        if a_min_dist.is_done() {
            ares_tol = a_min_dist.value();
            if ares_tol >= *the_tol_overlap {
                return false;
            }
            let nb_sol = a_min_dist.nb_solution();
            for i in 1..=nb_sol {
                if is_overlap {
                    break;
                }
                let a_type1 = a_min_dist.support_type_shape1(i);
                let a_length_p = match a_type1 {
                    SupportType::IsVertex => {
                        let Some(supp) = a_min_dist.support_on_shape1(i) else {
                            continue;
                        };
                        let Some(v1) = first_vertex(a_first_edge) else {
                            continue;
                        };
                        if is_same(&v1.0, &supp) {
                            0.0
                        } else {
                            a_length
                        }
                    }
                    SupportType::IsOnEdge => {
                        let a_param1 = a_min_dist.par_on_edge_s1(i);
                        let (a_first, _) = BRepTool::edge_parameters(a_first_edge);
                        let Some(c) = BRepTool::edge_curve_world(a_first_edge) else {
                            continue;
                        };
                        curve_length_range(c.as_ref(), a_first, a_param1, CONFUSION)
                    }
                    SupportType::IsInFace => continue,
                };
                let mut a_start_length = a_length_p - a_domain_tol / 2.0;
                let mut a_end_length;
                if a_start_length < 0.0 {
                    a_start_length = 0.0;
                    a_end_length = a_domain_tol;
                } else {
                    a_end_length = a_length_p + a_domain_tol / 2.0;
                }
                if a_end_length > a_length {
                    a_end_length = a_length;
                    a_start_length = a_end_length - a_domain_tol;
                }
                let step = (a_end_length - a_start_length) / 5.0;
                is_overlap = is_overlap_part_edges(
                    a_first_edge,
                    a_sec_edge,
                    *the_tol_overlap,
                    step,
                    a_start_length,
                    a_end_length,
                );
            }
        }
        if is_overlap {
            self.status |= SHAPEEXTEND_DONE4;
        }
        *the_tol_overlap = ares_tol;
        is_overlap
    }
}

/// `CheckVertexTolerance` static helper (`cxx:568-668`).
fn check_vertex_tolerance(
    edge: &Edge,
    face: Option<&Face>,
    check_all: bool,
) -> (i32, f64, f64) {
    let mut status = SHAPEEXTEND_OK;
    let (Some(v1), Some(v2)) = (first_vertex(edge), last_vertex(edge)) else {
        status |= SHAPEEXTEND_FAIL1;
        return (status, 0.0, 0.0);
    };
    let old1 = BRepTool::vertex_tolerance(&v1);
    let old2 = BRepTool::vertex_tolerance(&v2);
    // `cxx:586-588`: `BRep_Tool::Pnt(V1/V2)` -- the world point. Every branch
    // below compares it against world geometry: `Curve3d` is pre-transformed by
    // the edge location (`cxx:107-114`), `checkAll` lifts by
    // `edge.Location() * GC->Location()` (`cxx:622-628`), and the face branch
    // lifts by `BRep_Tool::Surface(face, L)`'s `L` (`cxx:637-643`). Mixing a
    // local `vertex_point` into that is a transform error, not a perturbation.
    let pnt1 = BRepTool::vertex_point_world(&v1);
    let pnt2 = BRepTool::vertex_point_world(&v2);

    let (mut toler1, mut toler2) = match ShapeAnalysisEdge::curve3d_oriented(edge, true) {
        Some((c3d, a, b)) => (
            pnt1.square_distance(&c3d.d0(a)),
            pnt2.square_distance(&c3d.d0(b)),
        ),
        None => {
            if !BRepTool::is_degenerated(edge) {
                status |= SHAPEEXTEND_FAIL2;
            }
            (0.0, 0.0)
        }
    };

    if check_all {
        // `cxx:607-629`: every `IsCurveOnSurface` representation.
        let edge_loc = edge.0.location().clone();
        for (s, pcurve, mut a, mut b, gc_loc) in
            GeometryRegistry::global().edge_pcurve_reps_with_location(&edge.0)
        {
            // `sae.PCurve(..., true)` swaps range when the edge is reversed.
            if edge.0.orientation() == Orientation::Reversed {
                std::mem::swap(&mut a, &mut b);
            }
            let l = edge_loc.multiplied(&gc_loc);
            let p1 = pcurve.d0(a);
            let p2 = pcurve.d0(b);
            let mut p1_3d = s.d0(p1.x(), p1.y());
            let mut p2_3d = s.d0(p2.x(), p2.y());
            if !l.is_identity() {
                let t = l.transformation();
                p1_3d = p1_3d.transformed(&t);
                p2_3d = p2_3d.transformed(&t);
            }
            toler1 = toler1.max(pnt1.square_distance(&p1_3d));
            toler2 = toler2.max(pnt2.square_distance(&p2_3d));
        }
    } else if let Some(face) = face {
        // `cxx:637`: `BRep_Tool::Surface(face, L)` then `S->Value(uv)` lifted by
        // `L` (`cxx:642`). `face_surface_world` is exactly that composite
        // (`BRep_Tool.cxx:123-141`), so the lift must not be applied twice.
        let Some(surf) = BRepTool::face_surface_world(face) else {
            status |= SHAPEEXTEND_FAIL3;
            return finalize_vertex_toler(status, edge, old1, old2, toler1, toler2);
        };
        if let Some((pcurve, a, b)) = ShapeAnalysisEdge::pcurve(edge, face, true) {
            let p1 = pcurve.d0(a);
            let p2 = pcurve.d0(b);
            let p1_3d = surf.d0(p1.x(), p1.y());
            let p2_3d = surf.d0(p2.x(), p2.y());
            toler1 = toler1.max(pnt1.square_distance(&p1_3d));
            toler2 = toler2.max(pnt2.square_distance(&p2_3d));
        } else {
            status |= SHAPEEXTEND_FAIL3;
        }
    }

    finalize_vertex_toler(status, edge, old1, old2, toler1, toler2)
}

fn finalize_vertex_toler(
    mut status: i32,
    edge: &Edge,
    old1: f64,
    old2: f64,
    toler1: f64,
    toler2: f64,
) -> (i32, f64, f64) {
    let tole = BRepTool::edge_tolerance(edge);
    let toler1 = (1.0000001 * toler1.sqrt()).max(tole);
    let toler2 = (1.0000001 * toler2.sqrt()).max(tole);
    if toler1 > old1 {
        status |= SHAPEEXTEND_DONE1;
    }
    if toler2 > old2 {
        status |= SHAPEEXTEND_DONE2;
    }
    (status, toler1, toler2)
}

/// `IsOverlapPartEdges` (`cxx:842-890`).
fn is_overlap_part_edges(
    first_edge: &Edge,
    sec_edge: &Edge,
    the_tolerance: f64,
    the_step: f64,
    the_start_length: f64,
    the_end_length: f64,
) -> bool {
    let Some(c1) = BRepTool::edge_curve_world(first_edge) else {
        return false;
    };
    let (c_first, _) = BRepTool::edge_parameters(first_edge);
    let mut a_s = the_start_length;
    while a_s <= the_end_length {
        let a_point = if a_s <= CONFUSION {
            let Some(v1) = first_vertex(first_edge) else {
                a_s += the_step / 2.0;
                continue;
            };
            // `cxx:862`: `BRep_Tool::Pnt(V1)` -- world, matching the world
            // `BRepAdaptor_Curve` and the world `DistShapeShape` below.
            BRepTool::vertex_point_world(&v1)
        } else {
            match abscissa_point_with_tolerance(c1.as_ref(), a_s, c_first, CONFUSION) {
                Ok(u) => c1.d0(u),
                Err(_) => {
                    a_s += the_step / 2.0;
                    continue;
                }
            }
        };
        let a_v = TopoBuilder::new().make_vertex(a_point, CONFUSION);
        let mut a_min_dist = DistShapeShape::default();
        a_min_dist.load_s1(&sec_edge.0);
        a_min_dist.load_s2(&a_v);
        a_min_dist.perform();
        if a_min_dist.is_done() && a_min_dist.value() >= the_tolerance {
            return false;
        }
        a_s += the_step / 2.0;
    }
    true
}
