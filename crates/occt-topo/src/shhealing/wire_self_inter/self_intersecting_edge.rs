use super::*;

/// Out-parameters of `ShapeAnalysis_Wire::CheckSelfIntersectingEdge`
/// (`ShapeAnalysis_Wire.cxx:1269-1342`).
#[derive(Clone, Default)]
pub struct SelfIntersectingEdgeCheck {
    /// `points2d` (`cxx:1270`).
    pub points2d: Vec<IntRes2dIntersectionPoint>,
    /// `points3d` (`cxx:1271`).
    pub points3d: Vec<GpPnt>,
    /// `ShapeExtend_FAIL1` (`cxx:1289`): no pcurve on the face.
    pub fail1: bool,
    /// `ShapeExtend_FAIL2` (`cxx:1312`): a vertex of the edge is null.
    pub fail2: bool,
    /// `ShapeExtend_DONE1` (`cxx:1337`): at least one accepted point.
    pub done1: bool,
}

impl SelfIntersectingEdgeCheck {
    /// `LastCheckStatus(ShapeExtend_FAIL)` (`cxx:2726`, `:2728`).
    pub fn is_failed(&self) -> bool {
        self.fail1 || self.fail2
    }

    /// `LastCheckStatus(ShapeExtend_DONE)` (`cxx:2729`, `cxx:2821`).
    pub fn is_done(&self) -> bool {
        self.done1
    }
}

/// `GetPointOnEdge(edge, surf, Crv2d, param)` (`ShapeAnalysis_Wire.cxx:1247-1264`).
///
/// The 3D point comes from the edge's own curve *only* when the edge is
/// `SameParameter`; otherwise `surf->Adaptor3d()->Value(p2d.X(), p2d.Y())`.
pub(in crate::shhealing) fn point_on_edge(edge: &Edge, surf: &dyn Surface, c2d: &dyn Curve2d, param: f64) -> GpPnt {
    if BRepTool::same_parameter(edge) {
        // `cxx:1253-1261`: `BRep_Tool::Curve(edge, L, f, l)` then
        // `ConS->Value(param).Transformed(L.Transformation())`.
        if let Some(curve) = BRepTool::edge_curve_world(edge) {
            return curve.d0(param);
        }
    }
    let p2d = c2d.d0(param);
    surf.d0(p2d.x(), p2d.y())
}

/// `ShapeAnalysis_Wire::CheckSelfIntersectingEdge(num, points2d, points3d)`
/// (`ShapeAnalysis_Wire.cxx:1269-1342`).
///
/// `num` is the 1-based wire position (`cxx:1283`: `0` means the last edge).
/// `IsReady()` is satisfied by construction here - the port's callers always
/// hold both the wire and the face - so the guard at `cxx:1277-1281` is not
/// repeated.
pub fn check_self_intersecting_edge(
    wire: &Wire,
    face: &Face,
    num: usize,
) -> SelfIntersectingEdgeCheck {
    let mut out = SelfIntersectingEdgeCheck::default();
    let t0 = std::time::Instant::now();
    // `ShapeAnalysis_Wire::Edge(n)` indexes `WireData()` (`ShapeExtend_WireData`
    // built by `Init`, which prepends the edges when the wire itself is
    // `REVERSED`, `ShapeExtend_WireData.cxx:92-124`), i.e.
    // [`stored_manifold_edges`], not `TopoDS_Iterator` child order.
    let edges = stored_manifold_edges(wire);
    sic_time::add(&sic_time::T_EDGES, t0);
    let nb = edges.len();
    if nb == 0 || num > nb {
        return out;
    }
    // `cxx:1283`.
    let edge = edges[if num > 0 { num } else { nb } - 1].clone();

    // `cxx:1286-1292`: `sae.PCurve(edge, myFace, Crv, a, b, false)`.
    let t_pc = std::time::Instant::now();
    let pcurve = curve_on_surface_oriented(&edge, face, false);
    sic_time::add(&sic_time::T_PCURVE, t_pc);
    if sic_time::on() {
        sic_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let Some((crv, a, b)) = pcurve else {
        out.fail1 = true;
        return out;
    };
    if (a - b).abs() <= PCONFUSION {
        return out;
    }

    // `cxx:1296-1302`: the domain spans `[a, b]` with `tolint` end tolerances,
    // and the intersector is the *single-curve* overload.
    let domain = IntRes2dDomain::bounded(&crv.d0(a), a, TOLINT, &crv.d0(b), b, TOLINT);
    let mut inter = Geom2dIntGInter::new();
    let t_i = std::time::Instant::now();
    inter.perform_curve(crv.as_ref(), &domain, TOLINT, TOLINT);
    sic_time::add(&sic_time::T_INTER, t_i);
    if crate::debug_flags::zz_si() {
        eprintln!(
            "ZZ_SI num={num} range=({a:.9},{b:.9}) done={} nbp={} nbs={}",
            inter.is_done() as i32,
            inter.nb_points(),
            inter.nb_segments()
        );
        for i in 1..=inter.nb_points() {
            let ip = inter.point(i);
            eprintln!(
                "ZZ_SI   p{i} t1={:.9} t2={:.9} tr1={:?} tr2={:?}",
                ip.param_on_first(),
                ip.param_on_second(),
                ip.transition_of_first().position_on_curve(),
                ip.transition_of_second().position_on_curve()
            );
        }
    }
    if !inter.is_done() {
        return out;
    }

    // `cxx:1308-1313`.
    let (Some(v1), Some(v2)) = (first_vertex(&edge), last_vertex(&edge)) else {
        out.fail2 = true;
        return out;
    };
    let tol1 = BRepTool::vertex_tolerance(&v1);
    let tol2 = BRepTool::vertex_tolerance(&v2);
    let pnt1 = vertex_position(&v1);
    let pnt2 = vertex_position(&v2);

    // `cxx:1320-1338`. The surface of `mySurf` is the face's surface
    // (`ShapeAnalysis_Wire::Load(face, ...)`; `ShapeAnalysis_Surface::Adaptor3d`
    // is the underlying `Geom_Surface`).
    let Some(surf) = BRepTool::face_surface(face) else {
        return out;
    };
    for i in 1..=inter.nb_points() {
        let ip = inter.point(i);
        let tr1 = ip.transition_of_first();
        let tr2 = ip.transition_of_second();
        if tr1.position_on_curve() != IntRes2dPosition::Middle
            && tr2.position_on_curve() != IntRes2dPosition::Middle
        {
            continue;
        }
        let pint = point_on_edge(&edge, surf.as_ref(), crv.as_ref(), ip.param_on_first());
        let dist21 = pnt1.square_distance(&pint);
        let dist22 = pnt2.square_distance(&pint);
        if dist21 > tol1 * tol1 && dist22 > tol2 * tol2 {
            out.points2d.push(ip);
            out.points3d.push(pint);
            out.done1 = true;
        }
    }
    out
}
