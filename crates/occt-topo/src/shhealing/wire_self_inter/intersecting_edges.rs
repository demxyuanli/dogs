use super::*;

/// Out-parameters of `ShapeAnalysis_Wire::CheckIntersectingEdges`
/// (`ShapeAnalysis_Wire.cxx:1360-1541`).
#[derive(Clone, Default)]
pub struct IntersectingEdgesCheck {
    /// `points2d` (`cxx:1362`).
    pub points2d: Vec<IntRes2dIntersectionPoint>,
    /// `points3d` (`cxx:1363`).
    pub points3d: Vec<GpPnt>,
    /// `errors` (`cxx:1364`): `0.5 * pi1.Distance(pi2)` per point.
    pub errors: Vec<f64>,
    /// `ShapeExtend_FAIL1` (`cxx:1387`): a junction vertex is null.
    pub fail1: bool,
    /// `ShapeExtend_FAIL2` (`cxx:1391`): the two junction vertices differ.
    pub fail2: bool,
    /// `ShapeExtend_FAIL3` (`cxx:1403`, `:1407`): a pcurve is missing.
    pub fail3: bool,
    /// `ShapeExtend_DONE1` (`cxx:1538`): at least one accepted point.
    pub done1: bool,
}

impl IntersectingEdgesCheck {
    /// `LastCheckStatus(ShapeExtend_FAIL)` (`cxx:1126-1132`).
    pub fn is_failed(&self) -> bool {
        self.fail1 || self.fail2 || self.fail3
    }

    /// `LastCheckStatus(ShapeExtend_DONE)` (`cxx:1136`).
    pub fn is_done(&self) -> bool {
        self.done1
    }
}

/// `ShapeAnalysis_Wire::CheckIntersectingEdges(num, points2d, points3d, errors)`
/// (`ShapeAnalysis_Wire.cxx:1360-1541`).
///
/// `num` is the 1-based position of the *second* edge; the pair checked is
/// `(num - 1, num)` (`cxx:1375-1379`). `preci` is
/// `ShapeFix_Root::Precision()` (`cxx:1458`), `ShapeFix_Root.cxx:26`.
pub fn check_intersecting_edges(
    wire: &Wire,
    face: &Face,
    num: usize,
    preci: f64,
) -> IntersectingEdgesCheck {
    let mut out = IntersectingEdgesCheck::default();
    let t0 = std::time::Instant::now();
    // `ShapeAnalysis_Wire::myWire` is a `ShapeExtend_WireData`
    // (`ShapeAnalysis_Wire.hxx:577`), so `Edge(n)` is WireData order: the wire's
    // manifold edges in child order, prepended when the wire itself is
    // `REVERSED` (`ShapeExtend_WireData.cxx:92-124`).
    let edges = stored_manifold_edges(wire);
    ie_time::add(&ie_time::T_EDGES, t0);
    let nb = edges.len();
    // `cxx:1370-1373`: `!IsReady() || NbEdges() < 2`.
    if nb < 2 || num > nb {
        return out;
    }

    // `cxx:1375-1379`: `myWire->Edge(n1)` / `myWire->Edge(n2)`.
    let n2 = if num > 0 { num } else { nb };
    let n1 = if n2 > 1 { n2 - 1 } else { nb };
    let e1 = edges[n1 - 1].clone();
    let e2 = edges[n2 - 1].clone();

    // `cxx:1381-1392`.
    let (Some(v1), Some(v2)) = (last_vertex(&e1), first_vertex(&e2)) else {
        out.fail1 = true;
        return out;
    };
    if !vertices_coincide(&v1, &v2) {
        if zz_ie() {
            let a = vertex_position(&v1);
            let b = vertex_position(&v2);
            eprintln!(
                "ZZ_IECHK fail2 num={num} v1=({:.9},{:.9},{:.9}) v2=({:.9},{:.9},{:.9})",
                a.x(),
                a.y(),
                a.z(),
                b.x(),
                b.y(),
                b.z()
            );
        }
        out.fail2 = true;
        return out;
    }
    // `cxx:1394-1395`.
    let vp = first_vertex(&e1);
    let vn = last_vertex(&e2);

    let trace = zz_ie();
    if trace {
        let pv = vertex_position(&v1);
        let mut mn = (f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut mx = (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for e in edges_of_wire(wire) {
            for v in [first_vertex(&e), last_vertex(&e)].into_iter().flatten() {
                let p = vertex_position(&v);
                mn.0 = mn.0.min(p.x());
                mn.1 = mn.1.min(p.y());
                mn.2 = mn.2.min(p.z());
                mx.0 = mx.0.max(p.x());
                mx.1 = mx.1.max(p.y());
                mx.2 = mx.2.max(p.z());
            }
        }
        eprintln!(
            "ZZ_IECHK begin num={num} nb={nb} jv=({:.9},{:.9},{:.9}) v1tol={:.9e} v2tol={:.9e} samevtx={} wbox=({:.6},{:.6},{:.6})-({:.6},{:.6},{:.6})",
            pv.x(),
            pv.y(),
            pv.z(),
            BRepTool::vertex_tolerance(&v1),
            BRepTool::vertex_tolerance(&v2),
            if is_same(&v1.0, &v2.0) { 1 } else { 0 },
            mn.0,
            mn.1,
            mn.2,
            mx.0,
            mx.1,
            mx.2
        );
    }

    // `cxx:1399-1408`.
    let t_pc = std::time::Instant::now();
    let pc1 = curve_on_surface_oriented(&e1, face, false);
    let pc2 = curve_on_surface_oriented(&e2, face, false);
    ie_time::add(&ie_time::T_PCURVE, t_pc);
    if ie_time::on() {
        ie_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let Some((crv1, a1, b1)) = pc1 else {
        out.fail3 = true;
        return out;
    };
    let Some((crv2, a2, b2)) = pc2 else {
        out.fail3 = true;
        return out;
    };
    if (a1 - b1).abs() <= PCONFUSION || (a2 - b2).abs() <= PCONFUSION {
        return out;
    }

    // `cxx:1416-1420`.
    let is_forward1 = e1.0.orientation() != Orientation::Reversed;
    let is_forward2 = e2.0.orientation() != Orientation::Reversed;
    let tol0 = BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2));
    let tol = tol0;
    let pnt = vertex_position(&v1);

    // `cxx:1428-1437`.
    let d1 = IntRes2dDomain::bounded(&crv1.d0(a1), a1, TOLINT, &crv1.d0(b1), b1, TOLINT);
    let d2 = IntRes2dDomain::bounded(&crv2.d0(a2), a2, TOLINT, &crv2.d0(b2), b2, TOLINT);

    // `cxx:1438-1448`: the intersection algorithm is not symmetrical, so the
    // edge with the lower number is always the *first* argument - for the
    // `(last, first)` junction (`num == 1`) the roles are swapped.
    let mut inter = Geom2dIntGInter::new();
    let t_i = std::time::Instant::now();
    if num == 1 {
        inter.perform(crv2.as_ref(), &d2, crv1.as_ref(), &d1, TOLINT, TOLINT);
    } else {
        inter.perform(crv1.as_ref(), &d1, crv2.as_ref(), &d2, TOLINT, TOLINT);
    }
    ie_time::add(&ie_time::T_INTER, t_i);
    if trace {
        let p1a = crv1.d0(a1);
        let p1b = crv1.d0(b1);
        let p2a = crv2.d0(a2);
        let p2b = crv2.d0(b2);
        eprintln!(
            "ZZ_IEDOM num={num} r1=({:.12e},{:.12e}) r2=({:.12e},{:.12e}) d0a1=({:.12},{:.12}) d0b1=({:.12},{:.12}) d0a2=({:.12},{:.12}) d0b2=({:.12},{:.12}) done={} nbp={} nbs={}",
            a1,
            b1,
            a2,
            b2,
            p1a.x(),
            p1a.y(),
            p1b.x(),
            p1b.y(),
            p2a.x(),
            p2a.y(),
            p2b.x(),
            p2b.y(),
            inter.is_done() as i32,
            inter.nb_points(),
            inter.nb_segments()
        );
    }
    if !inter.is_done() {
        return out;
    }

    // `cxx:1455-1458`.
    let tole = if BRepTool::same_parameter(&e1) {
        BRepTool::edge_tolerance(&e1)
    } else {
        tol0
    }
    .max(if BRepTool::same_parameter(&e2) {
        BRepTool::edge_tolerance(&e2)
    } else {
        tol0
    });
    let tolt = tol.min(tole.max(preci));

    // `cxx:1460-1461`: `isLacking` is computed once, at the first iteration.
    let mut is_lacking: Option<bool> = None;

    let Some(surf) = BRepTool::face_surface(face) else {
        return out;
    };

    let nb_points = inter.nb_points();
    let nb_segments = inter.nb_segments();
    for i in 1..=(nb_points + nb_segments) {
        // `cxx:1466-1486`: points first, then the segments' first or last point.
        let ip = if i <= nb_points {
            inter.point(i)
        } else {
            let seg = inter.segment(i - nb_points);
            if !seg.has_first_point() || !seg.has_last_point() {
                continue;
            }
            let first = *seg.first_point();
            let t1 = first.transition_of_first();
            let t2 = first.transition_of_second();
            if t1.position_on_curve() == IntRes2dPosition::Middle
                || t2.position_on_curve() == IntRes2dPosition::Middle
            {
                *seg.last_point()
            } else {
                first
            }
        };
        let tr1 = ip.transition_of_first();
        let tr2 = ip.transition_of_second();
        if crate::debug_flags::zz_sitr() {
            eprintln!(
                "ZZ_SITR num={num} i={i}/{nb_points} tr1={:?} tr2={:?} p1={:.17} p2={:.17} r1=({:.12},{:.12}) r2=({:.12},{:.12})",
                tr1.position_on_curve(),
                tr2.position_on_curve(),
                ip.param_on_first(),
                ip.param_on_second(),
                a1,
                b1,
                a2,
                b2
            );
            eprintln!(
                "ZZ_SITR types c1: line={} circ={} elips={} bsp={} c2: line={} circ={} elips={} bsp={}",
                crv1.is_geom2d_line() as i32,
                crv1.is_geom2d_circle() as i32,
                crv1.is_geom2d_ellipse() as i32,
                crv1.is_bspline2d() as i32,
                crv2.is_geom2d_line() as i32,
                crv2.is_geom2d_circle() as i32,
                crv2.is_geom2d_ellipse() as i32,
                crv2.is_bspline2d() as i32
            );
        }
        if tr1.position_on_curve() != IntRes2dPosition::Middle
            && tr2.position_on_curve() != IntRes2dPosition::Middle
        {
            continue;
        }

        // `cxx:1493-1494`.
        let param1 = if num == 1 { ip.param_on_second() } else { ip.param_on_first() };
        let param2 = if num == 1 { ip.param_on_first() } else { ip.param_on_second() };

        // `cxx:1498-1503`.
        if a1 - param1 > PCONFUSION
            || param1 - b1 > PCONFUSION
            || a2 - param2 > PCONFUSION
            || param2 - b2 > PCONFUSION
        {
            continue;
        }

        // `cxx:1508-1510`.
        let pi1 = point_on_edge(&e1, surf.as_ref(), crv1.as_ref(), param1);
        let pi2 = point_on_edge(&e2, surf.as_ref(), crv2.as_ref(), param2);
        let pint = GpPnt::new(
            0.5 * (pi1.x() + pi2.x()),
            0.5 * (pi1.y() + pi2.y()),
            0.5 * (pi1.z() + pi2.z()),
        );
        let di1 = pi1.square_distance(&pnt);
        let di2 = pi2.square_distance(&pnt);
        let dist2 = di1.max(di2);

        // `cxx:1517-1524`: the once-only `isLacking` test, done like BRepCheck.
        if is_lacking.is_none() {
            let end1 = crv1.d0(if is_forward1 { b1 } else { a1 });
            let end2 = crv2.d0(if is_forward2 { a2 } else { b2 });
            let tol2d = 2.0
                * occt_geom::approx_same_parameter::u_resolution(surf.as_ref(), tol)
                    .max(occt_geom::approx_same_parameter::v_resolution(surf.as_ref(), tol));
            is_lacking = Some(end1.square_distance(&end2) >= tol2d * tol2d);
        }
        let is_lacking = is_lacking.unwrap_or(false);

        // `cxx:1526-1539`.
        let accept = (dist2 > tolt * tolt || is_lacking)
            && match (&vp, &vn) {
                (Some(vp), Some(vn)) => {
                    !vertices_coincide(vp, vn)
                        || dist2 < pint.square_distance(&vertex_position(vp))
                }
                // `BRepTools::Compare(null, null)` - not reachable in practice
                // because `vp`/`vn` come from the same edges as `v1`/`v2`.
                _ => true,
            };
        if trace {
            eprintln!(
                "ZZ_IEPT num={num} param1={param1:.12e} param2={param2:.12e} pint=({:.9},{:.9},{:.9}) dist2={dist2:.6e} tolt2={:.6e} lacking={} accept={}",
                pint.x(),
                pint.y(),
                pint.z(),
                tolt * tolt,
                is_lacking as i32,
                accept as i32
            );
        }
        if accept {
            out.points2d.push(ip);
            out.points3d.push(pint);
            out.errors.push(0.5 * pi1.distance(&pi2));
            out.done1 = true;
        }
    }
    if trace {
        eprintln!(
            "ZZ_IECHK end num={num} nbp={nb_points} nbs={nb_segments} accepted={} tolt={tolt:.9e} tole={tole:.9e} tol0={tol0:.9e}",
            out.points3d.len()
        );
    }
    out
}

// ---------------------------------------------------------------------------
// ShapeFix_Wire::FixSelfIntersectingEdge / FixIntersectingEdges actions
// ---------------------------------------------------------------------------
