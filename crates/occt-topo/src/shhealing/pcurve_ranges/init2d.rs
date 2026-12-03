use super::*;

/// `ShapeFix_EdgeProjAux::Init2d` (`cxx:208-536`).
/// Returns `(first, last, need_reverse)` without mutating the edge pcurve.
pub(crate) fn init2d(edge: &Edge, face: &Face, preci: f64) -> Option<(f64, f64, bool)> {
    let surf = BRepTool::face_surface(face)?;
    let (pc, _, _) = curve_on_surface_oriented(edge, face, false)?;
    let (pt1, pt2) = if let Some(c3d) = BRepTool::edge_curve(edge) {
        let (a, b) = BRepTool::edge_parameters(edge);
        (c3d.d0(a), c3d.d0(b))
    } else {
        let (v1, v2) = edge_vertices(edge);
        (BRepTool::vertex_point(&v1?), BRepTool::vertex_point(&v2?))
    };
    let (v1, v2) = edge_vertices(edge);
    if let (Some(v1), Some(v2)) = (v1.as_ref(), v2.as_ref()) {
        if is_same(&v1.0, &v2.0) {
            let dg = degenerated_values(surf.as_ref(), &pt1, preci);
            if let Some((pt1_val, pt2_val, firstpar, lastpar)) = dg
            {
                if is_geom2d_line(pc.as_ref())
                    && pt1_val.distance(&pc.d0(firstpar)) <= preci
                    && pt2_val.distance(&pc.d0(lastpar)) <= preci
                {
                    return Some((firstpar, lastpar, false));
                }
            }
        }
    }

    let mut cf = pc.first_parameter();
    let mut cl = pc.last_parameter();
    let mut par_u = false;
    let mut par_v = false;
    if !cf.is_finite() || !cl.is_finite() {
        if is_geom2d_line(pc.as_ref()) {
            let cut = cut_infinite_line(pc.as_ref(), surf.as_ref());
            cf = cut.0;
            cl = cut.1;
            par_u = cut.2;
            par_v = cut.3;
        } else {
            // `cxx:386-399` BSpline Reparametrize on infinite non-line is
            // unported (`BSplCLib::Reparametrize` on a Geom2d_BSpline copy).
            cf = -10000.0;
            cl = 10000.0;
        }
    }

    // `cxx:421-439`: `Project` returns the distance only to guard
    // `Precision::IsInfinite(dist)`; `project_cons` already maps that case to
    // `None`, so the value itself has no further use.
    let (w1, d1) = project_cons(&pc, &surf, &pt1, cf, cl, preci)?;
    let (w2, d2) = project_cons(&pc, &surf, &pt2, cf, cl, preci)?;
    if crate::debug_flags::pcinit() {
        let (a, b) = BRepTool::edge_parameters(edge);
        let e0 = cons_d0(pc.as_ref(), surf.as_ref(), cf);
        let e1 = cons_d0(pc.as_ref(), surf.as_ref(), cl);
        eprintln!(
            "PCINIT edge={:p} id={} 3d=({a:.9},{b:.9}) nat=({cf:.9},{cl:.9}) p0=({:.9},{:.9}) pcl=({:.9},{:.9}) dl={:.6e} dh={:.6e} w1=({w1:.9},{d1:.6e}) w2=({w2:.9},{d2:.6e})",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            edge.0.tshape.read().unwrap().id,
            pc.d0(cf).x(),
            pc.d0(cf).y(),
            pc.d0(cl).x(),
            pc.d0(cl).y(),
            e0.distance(&pt2),
            e1.distance(&pt2),
        );
    }
    let mut first = w1;
    let mut last = w2;
    let mut rev = false;
    if (w1 - w2).abs() < PCONFUSION && !surf.is_u_periodic() && !surf.is_v_periodic() {
        return Some((first, last, false));
    }
    if first == cf && last == cl {
        return Some((first, last, false));
    }
    if first == cl && last == cf {
        // `cxx:455-457` Reverse — deferred until `B.Range` accepts this window.
        first = reversed_parameter(pc.as_ref(), cl);
        last = reversed_parameter(pc.as_ref(), cf);
        return Some((first, last, true));
    }
    if cons_d0(pc.as_ref(), surf.as_ref(), cf)
        .distance(&cons_d0(pc.as_ref(), surf.as_ref(), cl))
        < CONFUSION
    {
        if (first - cf).abs() < PCONFUSION && (last - cf).abs() < PCONFUSION {
            last = cl;
        } else if (first - cl).abs() < PCONFUSION && (last - cl).abs() < PCONFUSION {
            first = cf;
        }
    }
    if par_u || par_v {
        let (uf, ul) = surf.u_range();
        let (vf, vl) = surf.v_range();
        let period = if par_u { ul - uf } else { vl - vf };
        // `cxx:486-489` AdjustToPeriod(w, 0, period) == AdjustByPeriod(w, period/2, period).
        first += adjust_by_period(first, 0.5 * period, period);
        last += adjust_by_period(last, 0.5 * period, period);
        if let Some(c3d) = BRepTool::edge_curve(edge) {
            let (a, b) = BRepTool::edge_parameters(edge);
            let mid = c3d.d0((a + b) / 2.0);
            if let Some((mut wmid, _)) = project_cons(&pc, &surf, &mid, cf, cl, preci) {
                wmid += adjust_by_period(wmid, 0.5 * period, period);
                // `ShapeFix_EdgeProjAux.cxx:500-533` (equal ends use `w1 >= w2`).
                // Torus V-seam LINE Point(t)=(0,t): the cut window is the surface
                // V bounds `cf=0, cl=2pi`, both vertices project to `pi` (cxx:449
                // is skipped because `pi != 0/2pi`), the COS ends coincide
                // (`cxx:462`), and `Project(mid)` returns `uMin=cf=0` because the
                // mid point equals the low bound within `Confusion`
                // (`ShapeAnalysis_Curve.cxx:231-236`), so cxx:503-504 yields
                // `(-pi, pi)`. Measured: `cf=0 cl=2pi w1=w2=pi wmid=0` -> window
                // `(-pi,pi)`; u-seam: `cf=-2pi cl=-0 w1=w2=-2pi wmid=pi` ->
                // `(-2pi,0)`. Both windows are written verbatim (see the caller).
                if first >= last {
                    if last > wmid {
                        first -= period;
                    } else if first > wmid {
                        rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                    } else {
                        last += period;
                    }
                } else if first > wmid {
                    last -= period;
                    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                } else if last < wmid {
                    first += period;
                    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
                }
            }
        } else {
            rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
            return Some((first, last, rev));
        }
    }
    // `cxx:535` UpdateParam2d. Its final arm (`cxx:679-682`) reverses the shared
    // pcurve in place; the caller applies that reverse, so `first`/`last` here
    // are already the reversed parameters (`ReversedParameter`, set by
    // `update_param2d`).
    let before = (first, last);
    rev |= update_param2d(pc.as_ref(), &mut first, &mut last);
    if crate::debug_flags::pcinit() {
        eprintln!(
            "PCINIT2 id={} rev={rev} pre=({:.9},{:.9}) post=({first:.9},{last:.9})",
            edge.0.tshape.read().unwrap().id,
            before.0,
            before.1
        );
    }
    Some((first, last, rev))
}

pub(crate) fn make_edge_on_curve(edge: &Edge) -> Option<Edge> {
    let c3d = BRepTool::edge_curve(edge)?;
    let (first, last) = BRepTool::edge_parameters(edge);
    if !first.is_finite() || !last.is_finite() {
        return None;
    }
    let b = TopoBuilder::new();
    let mut tmp = b.make_edge(c3d.clone(), first, last);
    let v1 = b.make_vertex(c3d.d0(first), 0.0);
    let v2 = b.make_vertex(c3d.d0(last), 0.0);
    b.add_edge_vertices(&mut tmp, &v1, &v2);
    Some(tmp)
}

/// `ShapeAnalysis_Edge::PCurve(TopoDS::Edge(theEdge.Reversed()), theFace, C,
/// ..., false)`: the curve `BRep_Tool::CurveOnSurface` returns for the
/// *flipped* orientation of `edge`, i.e. `PCurve2` instead of `PCurve` when the
/// representation is a curve on a closed surface (`BRep_Tool.cxx:354-361`). On a
/// seam (closed surface) that is the other curve of the pair; when the edge
/// carries a single pcurve the rule collapses to that same curve, which is what
/// `XSAlgo_ShapeProcessor.cxx:422-427` / `:473-478` compare against the forward
/// one before falling back to a copy.
///
/// `TopoDS::Edge(theEdge.Reversed())` is `TopoDS_Shape::Reversed()`
/// (`TopoDS_Shape.lxx`), which *flips* `FORWARD <-> REVERSED`; it is not
/// `Oriented(TopAbs_REVERSED)`, which *sets* the orientation and would leave an
/// already-REVERSED edge unchanged.
pub(crate) fn pcurve_on_reversed(edge: &Edge, face: &Face) -> Option<Arc<dyn Curve2d>> {
    let mut flipped = edge.0.clone();
    flipped.reverse();
    curve_on_surface_oriented(&Edge(flipped), face, false).map(|(pc, _, _)| pc)
}
