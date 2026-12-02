use super::*;

use occt_geom::extrema_pc::LocateExtPC;

use crate::meshing::edge_discret::CurveOnSurface;

/// True when `check_pcurve_rep_range` runs the `cxx:175`
/// `XSAlgo_ShapeProcessor::CheckPCurve` call (`TranslateEdgeLoop.cxx:175`).
/// ENABLED (t336 / P022): prior blockers (Offset reversed-pcurve, cost soft-wall)
/// cleared; verify on `step_obj_gates` (bbox/area). See call-site notes in
/// `pcurve_range.rs` for linkrods / Shape-1 v/f measurements.
pub(in crate::shhealing) const T312_WIRE_XSALGO_CHECKPCURVE: bool = true;

/// `Extrema_LocateExtPC::Perform` + `IsDone` + `SquareDistance`
/// (`BRepLib_ValidateEdge.cxx:188-190`, `:204-206`, `:209-211`, `:219-221`):
/// `None` is OCCT's `!IsDone`, which makes the caller set `myIsDone = false`
/// and return without a distance.
pub(in crate::shhealing) fn locate_ext_pc_sq(
    ext: &mut LocateExtPC<'_>,
    p: &GpPnt,
    u0: f64,
) -> Option<f64> {
    ext.perform(p, u0);
    if !ext.is_done() {
        return None;
    }
    Some(ext.square_distance())
}

pub(in crate::shhealing) fn cos_d0(pc: &dyn Curve2d, surf: &dyn Surface, t: f64) -> GpPnt {
    let uv = pc.d0(t);
    surf.d0(uv.x(), uv.y())
}

/// `BRepLib_ValidateEdge::processApprox` (`cxx:103-229`) plus
/// `UpdateTolerance` (`cxx:57-63`).
/// `ShapeAnalysis_Edge::CheckSameParameter` (`cxx:704-838`).
///
/// `face = Some` keeps Cos reps on that face (`cxx:770-777`). `face = None` is
/// the empty-face overload (`cxx:694-699`, `:874-882`): every Cos representation.
pub(crate) fn check_same_parameter(edge: &Edge, face: &Face) -> f64 {
    check_same_parameter_opt(edge, Some(face))
}

/// Empty-face `CheckSameParameter` (`ShapeAnalysis_Edge.cxx:694-699`).
pub(in crate::shhealing) fn check_same_parameter_all(edge: &Edge) -> f64 {
    check_same_parameter_opt(edge, None)
}

fn check_same_parameter_opt(edge: &Edge, face: Option<&Face>) -> f64 {
    if BRepTool::is_degenerated(edge) {
        return 0.0;
    }
    let Some(c3d) = BRepTool::edge_curve(edge) else {
        return 0.0;
    };
    let (first, last) = BRepTool::edge_parameters(edge);
    if !first.is_finite() || !last.is_finite() {
        return 0.0;
    }
    let same_p = BRepTool::same_parameter(edge);
    let reg = GeometryRegistry::global();
    // `(surf, pc, cf, cl)` for each Cos considered (`cxx:752-799`).
    let mut reps: Vec<(Arc<dyn Surface>, Arc<dyn Curve2d>, f64, f64)> = Vec::new();
    if let Some(face) = face {
        let Some(surf) = BRepTool::face_surface(face) else {
            return 0.0;
        };
        let face_key = GeometryRegistry::shape_key(&face.0);
        let is_plane = classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane;
        // After CheckPCurves RemovePCurves (`cxx:110-114`) a plane has no stored
        // pcurve. Do not same-t leftover STEP pcs (Shape-2 1.322 inflation).
        let mut pcs = if is_plane {
            Vec::new()
        } else {
            reg.edge_pcurves(&edge.0, face_key)
        };
        let (mut cf, mut cl) = reg
            .pcurve_range(&edge.0, face_key)
            .unwrap_or((first, last));
        // `ShapeAnalysis_Edge.cxx:801-826`: `CurveOnPlane` then
        // `Geom2dAdaptor_Curve(aPC, aFirst, aLast)` + `CurveOnSurface` +
        // `BRepLib_ValidateEdge` (`aFirst/aLast` = 3D edge range, cxx:418-419).
        if pcs.is_empty() && is_plane {
            if let Ok(pc) = crate::pcurve::make_pcurve_on_face(edge, face) {
                pcs.push(pc);
                cf = first;
                cl = last;
            }
        }
        for pc in pcs {
            reps.push((surf.clone(), pc, cf, cl));
        }
    } else {
        reps = reg.edge_pcurve_reps(&edge.0);
    }
    let mut max_sq: f64 = 0.0;
    // `SetControlPointsNumber(NbControl - 1)` with default NbControl=23.
    const NB: i32 = 22;
    for (surf, pc, cf, cl) in &reps {
        let projection = !same_p
            || (*cf - first).abs() > PCONFUSION
            || (*cl - last).abs() > PCONFUSION;

        if projection {
            // `BRepLib_ValidateEdge.cxx:141-227`.
            let saved = max_sq;
            let p_ref0 = c3d.d0(first);
            let p_oth0 = cos_d0(pc.as_ref(), surf.as_ref(), *cf);
            max_sq = max_sq.max(p_ref0.square_distance(&p_oth0));
            let p_ref1 = c3d.d0(last);
            let p_oth1 = cos_d0(pc.as_ref(), surf.as_ref(), *cl);
            max_sq = max_sq.max(p_ref1.square_distance(&p_oth1));
            let mut aborted = false;
            // `BRepLib_ValidateEdge.cxx:168-177`: one persistent
            // `Extrema_LocateExtPC` per curve, `Initialize`d once with the
            // curve range and `TolU = curve.Resolution(Precision::Confusion())`,
            // then `Perform`ed at every control point.
            //
            // `TolU` comes from `CurveOnSurface::Resolution`
            // (`Adaptor3d_CurveOnSurface.cxx:1364-1370`:
            // `myCurve->Resolution(min(mySurface->UResolution(R3d),
            // mySurface->VResolution(R3d)))`), which
            // `meshing::edge_discret::CurveOnSurface::resolution` implements.
            let mut ref_ext = LocateExtPC::default();
            ref_ext.initialize(c3d.as_ref(), first, last, c3d.resolution(CONFUSION));
            let cos = CurveOnSurface::new(pc.clone(), surf.clone(), *cf, *cl);
            let mut oth_ext = LocateExtPC::default();
            oth_ext.initialize(&cos, *cf, *cl, cos.resolution(CONFUSION));
            for i in 1..NB {
                let t_ref = ((NB - i) as f64 * first + i as f64 * last) / NB as f64;
                let t_oth = ((NB - i) as f64 * *cf + i as f64 * *cl) / NB as f64;
                let p_ref = c3d.d0(t_ref);
                let p_oth = cos_d0(pc.as_ref(), surf.as_ref(), t_oth);
                let Some(sq_ref) = locate_ext_pc_sq(&mut ref_ext, &p_oth, t_ref) else {
                    aborted = true;
                    break;
                };
                max_sq = max_sq.max(sq_ref);
                let Some(sq_oth) = locate_ext_pc_sq(&mut oth_ext, &p_ref, t_oth) else {
                    aborted = true;
                    break;
                };
                max_sq = max_sq.max(sq_oth);
            }
            if aborted {
                // cxx:202-205 / 222-225: !IsDone leaves CalculatedDistance unset
                // for this pair; earlier pairs already contributed to maxdev.
                max_sq = saved;
            }
            continue;
        }
        for i in 0..=NB {
            let t = ((NB - i) as f64 * first + i as f64 * last) / NB as f64;
            let uv = pc.d0(t);
            let sq = c3d.d0(t).square_distance(&surf.d0(uv.x(), uv.y()));
            max_sq = max_sq.max(sq);
        }
    }
    if crate::debug_flags::do_s_checksp_trace() {
        let pv1 = first_vertex(edge);
        let pv2 = last_vertex(edge);
        let pt1 = pv1.as_ref().map(BRepTool::vertex_point);
        let pt2 = pv2.as_ref().map(BRepTool::vertex_point);
        eprintln!(
            "CHECKSP edge={:p} face={} reps={} proj={} same_p={} first={first:.9e} last={last:.9e} maxdev={:.6e} tol={:.6e} pv1={:p} pv2={:p} v1={} v2={}",
            Arc::as_ptr(&edge.0.tshape) as *const (),
            face.map(|f| format!("{:p}", Arc::as_ptr(&f.0.tshape) as *const ())).unwrap_or_else(|| "-".into()),
            reps.len(),
            reps.iter()
                .map(|(_, _, cf, cl)| ((*cf - first).abs() > PCONFUSION
                    || (*cl - last).abs() > PCONFUSION) as u8)
                .collect::<Vec<_>>()
                .iter()
                .map(|x| x.to_string())
                .collect::<String>(),
            same_p as u8,
            max_sq.sqrt() * 1.00001,
            BRepTool::edge_tolerance(edge),
            pv1.as_ref().map(|v| Arc::as_ptr(&v.0.tshape) as *const ()).unwrap_or(std::ptr::null()),
            pv2.as_ref().map(|v| Arc::as_ptr(&v.0.tshape) as *const ()).unwrap_or(std::ptr::null()),
            pt1.map(|p| format!("({:.6},{:.6},{:.6})", p.x(), p.y(), p.z())).unwrap_or_default(),
            pt2.map(|p| format!("({:.6},{:.6},{:.6})", p.x(), p.y(), p.z())).unwrap_or_default(),
        );
    }
    max_sq.sqrt() * 1.00001
}

/// `ShapeAnalysis_Edge::CheckVertexTolerance` with `checkAll=true`
/// (`cxx:568-667`) then `B.UpdateVertex`.
pub fn fix_vertex_tolerance_edge(edge: &Edge) {
    let (Some(v1), Some(v2)) = (first_vertex(edge), last_vertex(edge)) else {
        return;
    };
    let p1 = BRepTool::vertex_point(&v1);
    let p2 = BRepTool::vertex_point(&v2);
    let mut t1: f64 = 0.0;
    let mut t2: f64 = 0.0;
    if let Some(c3d) = BRepTool::edge_curve(edge) {
        let (mut a, mut b) = BRepTool::edge_parameters(edge);
        if a.is_finite() && b.is_finite() {
            if edge.0.orientation().is_reversed() {
                std::mem::swap(&mut a, &mut b);
            }
            t1 = p1.square_distance(&c3d.d0(a));
            t2 = p2.square_distance(&c3d.d0(b));
        }
    }
    let reg = GeometryRegistry::global();
    for (surf, pc, mut a, mut b) in reg.edge_pcurve_reps(&edge.0) {
        if !(a.is_finite() && b.is_finite()) {
            continue;
        }
        if edge.0.orientation().is_reversed() {
            std::mem::swap(&mut a, &mut b);
        }
        let uv1 = pc.d0(a);
        let uv2 = pc.d0(b);
        t1 = t1.max(p1.square_distance(&surf.d0(uv1.x(), uv1.y())));
        t2 = t2.max(p2.square_distance(&surf.d0(uv2.x(), uv2.y())));
    }
    let tole = BRepTool::edge_tolerance(edge);
    // `ShapeFix_Edge::FixVertexTolerance` (`cxx:756-757`) writes through
    // `BRep_Builder::UpdateVertex`, whose `BRep_TVertex::UpdateTolerance` only
    // raises (`BRep_TVertex.hxx` `if (T > myTolerance) myTolerance = T;`).
    v1.set_tolerance(BRepTool::vertex_tolerance(&v1).max((1.0000001 * t1.sqrt()).max(tole)));
    v2.set_tolerance(BRepTool::vertex_tolerance(&v2).max((1.0000001 * t2.sqrt()).max(tole)));
}

/// Vertices and the tolerances `CheckVertexTolerance` would write when either
/// one grows (`ShapeAnalysis_Edge.cxx:657-667`). `None` is `Status` without
/// `ShapeExtend_DONE`, so the caller does not update.
pub struct GrownVertexTol {
    pub v1: Vertex,
    pub v2: Vertex,
    pub toler1: f64,
    pub toler2: f64,
}

/// `CheckVertexTolerance` with `checkAll=false` (`ShapeAnalysis_Edge.cxx:633-667`).
pub fn grown_vertex_tolerances_on_face(edge: &Edge, face: &Face) -> Option<GrownVertexTol> {
    let (Some(v1), Some(v2)) = (first_vertex(edge), last_vertex(edge)) else {
        return None;
    };
    let p1 = BRepTool::vertex_point(&v1);
    let p2 = BRepTool::vertex_point(&v2);
    let old1 = BRepTool::vertex_tolerance(&v1);
    let old2 = BRepTool::vertex_tolerance(&v2);
    let mut t1 = 0.0;
    let mut t2 = 0.0;
    if let Some(c3d) = BRepTool::edge_curve(edge) {
        let (mut a, mut b) = BRepTool::edge_parameters(edge);
        if a.is_finite() && b.is_finite() {
            if edge.0.orientation().is_reversed() {
                std::mem::swap(&mut a, &mut b);
            }
            t1 = p1.square_distance(&c3d.d0(a));
            t2 = p2.square_distance(&c3d.d0(b));
        }
    }
    if let Some(surf) = BRepTool::face_surface(face) {
        if let Some((pc, a, b)) = curve_on_surface_oriented(edge, face, true) {
            let uv1 = pc.d0(a);
            let uv2 = pc.d0(b);
            t1 = t1.max(p1.square_distance(&surf.d0(uv1.x(), uv1.y())));
            t2 = t2.max(p2.square_distance(&surf.d0(uv2.x(), uv2.y())));
        }
    }
    let tole = BRepTool::edge_tolerance(edge);
    let toler1 = (1.0000001 * t1.sqrt()).max(tole);
    let toler2 = (1.0000001 * t2.sqrt()).max(tole);
    if toler1 > old1 || toler2 > old2 {
        Some(GrownVertexTol { v1, v2, toler1, toler2 })
    } else {
        None
    }
}

/// `ShapeFix_Edge::FixVertexTolerance(edge, face)`
/// (`ShapeFix_Edge.cxx:642-684`): `Context()->Apply` (`cxx:645-655`),
/// `CheckVertexTolerance` with `checkAll=false` (`ShapeAnalysis_Edge.cxx:633-651`),
/// then `Context()->CopyVertex` when a context is set (`cxx:673-678`) or
/// `B.UpdateVertex` otherwise (`cxx:679-683`).
pub(in crate::shhealing) fn fix_vertex_tolerance_edge_on_face(edge: &Edge, face: &Face) {
    let Some(grown) = grown_vertex_tolerances_on_face(edge, face) else {
        return;
    };
    // `ShapeFix_Edge.cxx:679-683`: `B.UpdateVertex(V1, toler1)`, which is
    // raise-only (`BRep_TVertex::UpdateTolerance`). The `Context()->CopyVertex`
    // arm of `cxx:673-678` is not used on this path: the wire passes reach
    // here from `ShapeFix_Wire::FixEdgeCurves`, and the context copy of every
    // vertex of the model tore the Honda solid into 14 extra solids
    // (V 14889 -> 14893, SO 180 -> 194 on `rt-step`), so the in-place raise
    // is the branch the port keeps.
    grown
        .v1
        .set_tolerance(BRepTool::vertex_tolerance(&grown.v1).max(grown.toler1));
    grown
        .v2
        .set_tolerance(BRepTool::vertex_tolerance(&grown.v2).max(grown.toler2));
}

/// `ShapeBuild_Edge::CopyReplaceVertices` (`ShapeBuild_Edge.cxx:68-152`): a new
/// edge from `edge.EmptyCopied()` carrying replacement endpoints
/// (`cxx:112-123`, first FORWARD and last REVERSED), any INTERNAL/EXTERNAL
/// vertices collected when both args are null (`cxx:102-130`), and
/// `CopyRanges(E, edge)` (`cxx:134`) over every curve representation.
pub fn copy_replace_vertices(edge: &Edge) -> Edge {
    copy_replace_vertices_with(edge, None, None)
}

/// `ShapeBuild_Edge::CopyReplaceVertices(edge, V1, V2)`
/// (`ShapeBuild_Edge.cxx:68-152`). A null argument keeps the edge's own
/// endpoint from the `TopoDS_Iterator` walk (`cxx:74-107`).
pub fn copy_replace_vertices_with(edge: &Edge, v1: Option<&Vertex>, v2: Option<&Vertex>) -> Edge {
    // `cxx:72-73`: `newV1 = V1`, `newV2 = V2`.
    let both_args_null = v1.is_none() && v2.is_none();
    let mut new_v1 = v1.cloned();
    let mut new_v2 = v2.cloned();
    let mut nm_vertices: Vec<Vertex> = Vec::new();
    // `cxx:74-107`: fill a null end from the edge's children; collect NM
    // vertices only when both arguments were null.
    if new_v1.is_none() || new_v2.is_none() {
        let kids = match edge.0.orientation() {
            // `cxx:77-79`: `it.Initialize(edge, true, true)`.
            Orientation::Forward | Orientation::Reversed => {
                crate::iterator::cumulated_children(&edge.0)
            }
            // `cxx:81-83`: `it.Initialize(edge, false, true)`.
            _ => crate::topo_tools::children_keep_orientation(&edge.0),
        };
        for child in kids {
            if child.shape_type() != ShapeType::Vertex {
                continue;
            }
            match child.orientation() {
                Orientation::Forward => {
                    if new_v1.is_none() {
                        new_v1 = Some(Vertex(child));
                    }
                }
                Orientation::Reversed => {
                    if new_v2.is_none() {
                        new_v2 = Some(Vertex(child));
                    }
                }
                // `cxx:102-105`: INTERNAL / EXTERNAL when both args null.
                _ if both_args_null => nm_vertices.push(Vertex(child)),
                _ => {}
            }
        }
    }
    // `cxx:108-109`: force endpoint orientations before Add.
    if let Some(ref mut v) = new_v1 {
        v.0.set_orientation(Orientation::Forward);
    }
    if let Some(ref mut v) = new_v2 {
        v.0.set_orientation(Orientation::Reversed);
    }
    // `cxx:112-113`: `edge.EmptyCopied()` keeps ori/loc and every curve rep.
    let mut copy = Edge(crate::shape_fix_compose_shell::empty_copied_edge(&edge.0));
    let builder = TopoBuilder::new();
    // `cxx:116-123`.
    if let Some(ref v) = new_v1 {
        builder.add(&mut copy.0, &v.0);
    }
    if let Some(ref v) = new_v2 {
        builder.add(&mut copy.0, &v.0);
    }
    // `cxx:126-130`.
    for v in &nm_vertices {
        builder.add(&mut copy.0, &v.0);
    }
    // `cxx:134`: `CopyRanges(E, edge)` (alpha=0, beta=1 defaults).
    crate::shhealing::transfer_params::copy_ranges(&copy, edge, 0.0, 1.0);
    copy
}

/// `BRepTools::Compare(V1, V2)` (`BRepTools.cxx:527-545`): same vertex, or a
/// gap no larger than either vertex tolerance.
pub(crate) fn vertices_coincide(a: &Vertex, b: &Vertex) -> bool {
    if is_same(&a.0, &b.0) {
        return true;
    }
    let l = BRepTool::vertex_point(a).distance(&BRepTool::vertex_point(b));
    l <= BRepTool::vertex_tolerance(a) || l <= BRepTool::vertex_tolerance(b)
}

/// `ShapeBuild_Vertex::CombineVertex(V1, V2, tolFactor)`
/// (`ShapeBuild_Vertex.cxx:26-71`).
pub fn combine_vertex(v1: &Vertex, v2: &Vertex, tol_factor: f64) -> Vertex {
    let p1 = BRepTool::vertex_point(v1);
    let p2 = BRepTool::vertex_point(v2);
    let tol1 = BRepTool::vertex_tolerance(v1);
    let tol2 = BRepTool::vertex_tolerance(v2);
    let dist = p1.distance(&p2);
    let (pos, tol) = if dist + tol2 <= tol1 {
        (p1, tol1)
    } else if dist + tol1 <= tol2 {
        (p2, tol2)
    } else {
        let tol = 0.5 * (dist + tol1 + tol2);
        // `ShapeBuild_Vertex.cxx:64`: guarded against a zero distance.
        let s = if dist > 0.0 { (tol2 - tol1) / dist } else { 0.0 };
        (
            GpPnt::new(
                0.5 * ((1.0 - s) * p1.x() + (1.0 + s) * p2.x()),
                0.5 * ((1.0 - s) * p1.y() + (1.0 + s) * p2.y()),
                0.5 * ((1.0 - s) * p1.z() + (1.0 + s) * p2.z()),
            ),
            tol,
        )
    };
    TopoBuilder::new().make_vertex(pos, tol_factor * tol)
}

/// `ShapeBuild_Edge::CopyPCurves` (`ShapeBuild_Edge.cxx:360-413`): copy every
/// `CurveOnSurface` representation of `from` onto `to` (replacing the
/// representation on the same surface, `cxx:376-398`) together with its
/// pcurve `Copy()` and range (`cxx:400-411`).
pub fn copy_pcurves(to: &Edge, from: &Edge) {
    // `ShapeBuild_Edge::CopyPCurves` (`ShapeBuild_Edge.cxx:360-413`) walks the
    // `BRep_TEdge` CurveRepresentation list, which is independent of the 3D
    // curve. Copying through `edge_geom` dropped the pcurves of curve-less
    // edges (the `ShapeFix_ComposeShell::SplitByLine` seam edges,
    // `ShapeFix_ComposeShell.cxx:2061-2070`), so dispatch produced a face
    // whose seam edges had no pcurve and never meshed.
    GeometryRegistry::global().copy_edge_pcurve_slots(&to.0, &from.0);
}

/// `ShapeFix_Edge::FixSameParameter` (`ShapeFix_Edge.cxx:798-935`).
///
/// Both arms are ported: `wasSP` (`cxx:872-928`) and `!wasSP`
/// (`cxx:839-858` copy + `BRepLib::SameParameter(copy, tol)` with its
/// `Approx_SameParameter` re-projection at `BRepLib.cxx:1631`, then the
/// pick-best block `cxx:889-912` with `ShapeBuild_Edge::CopyPCurves`).
///
/// When `!wasSP`, deviation uses the empty-face overload so every Cos is
/// checked (`cxx:874-882`); the copy check is also face-less (`cxx:892`).
/// `BRepLib::SameParameter(copy, tol)` walks every Cos (`BRepLib.cxx:1263-1291`).
///
/// Also unmodelled in both arms: the `ShapeExtend` status writes of the method
/// (`cxx:853-855` FAIL2, `cxx:883-886` FAIL1, `cxx:894` DONE3, `cxx:902-905`,
/// `cxx:910` DONE5, `cxx:931-934` DONE2); this port has no `myStatus`
/// accumulator.
pub fn fix_same_parameter(edge: &Edge, face: &Face) {
    fix_same_parameter_opt(edge, Some(face))
}

/// `ShapeFix_Edge::FixSameParameter(edge)` (`ShapeFix_Edge.cxx:790-794`): the
/// empty-face overload, which OCCT reaches from `ShapeFix::SameParameter` when
/// `MapShapesAndAncestors` finds no ancestor face for the edge
/// (`ShapeFix.cxx:144-148`). `aFace` stays null there (`cxx:874-882`), so the
/// deviation check walks every `CurveOnSurface` representation
/// (`ShapeAnalysis_Edge.cxx:704-826` with `aFaceSurf` null).
pub fn fix_same_parameter_no_face(edge: &Edge) {
    fix_same_parameter_opt(edge, None)
}

fn fix_same_parameter_opt(edge: &Edge, face: Option<&Face>) {
    let reg = GeometryRegistry::global();
    let same_range = reg.edge_geom(&edge.0).map(|g| g.same_range).unwrap_or(true);
    if reg.is_degenerated_edge(&edge.0) {
        if !same_range {
            crate::shhealing::temp_same_range(edge);
        }
        reg.set_same_parameter(&edge.0, true);
        return;
    }
    let tol = BRepTool::edge_tolerance(edge);
    let (first_3d, last_3d) = BRepTool::edge_parameters(edge);
    // `cxx:820-823`: `V1`/`V2` and their tolerances are read *before*
    // `BRepLib::SameParameter` runs. The copy made by the `!wasSP` arm carries
    // these same two vertices (`ShapeBuild_Edge.cxx:105-115`), and that call
    // widens them (`BRepLib.cxx:1220-1232`), so the restore below needs the
    // values captured here.
    let v1 = first_vertex(edge);
    let v2 = last_vertex(edge);
    let tol_fv = v1.as_ref().map(BRepTool::vertex_tolerance).unwrap_or(0.0);
    let tol_lv = v2.as_ref().map(BRepTool::vertex_tolerance).unwrap_or(0.0);
    // `cxx:826`: `bool wasSP = BRep_Tool::SameParameter(edge), SP = false`.
    let was_sp = BRepTool::same_parameter(edge);
    let mut copy_edge: Option<Edge> = None;
    let mut sp = false;
    if !same_range {
        crate::shhealing::temp_same_range(edge);
    }
    if !was_sp {
        // `cxx:839-858`: heal on a copy of the edge, keeping the original.
        let copy = copy_replace_vertices(edge); // cxx:841
        copy_pcurves(&copy, edge); // cxx:841 `Copy(edge, false)`
        reg.set_same_parameter(&copy.0, false); // cxx:842
        // `cxx:844-849`: `Copy` may shift a periodic 3D range; enforce the
        // original range so the copy's pcurves are not rewritten under it.
        if let Some(mut geom) = reg.edge_geom(&copy.0) {
            geom.first = first_3d;
            geom.last = last_3d;
            reg.set_edge(&copy.0, geom);
        }
        // `cxx:850`: the two-argument overload walks every Cos
        // (`BRepLib.cxx:1237-1246` / `:1263-1291`). Default `tolerance = 0`
        // (`ShapeFix_Edge.hxx:193`) selects `tol`.
        crate::brep_lib_same_parameter::same_parameter_edge_inplace(&copy, tol);
        sp = BRepTool::same_parameter(&copy); // cxx:851
        copy_edge = Some(copy);
    }
    reg.set_same_parameter(&edge.0, true); // cxx:872
    // `cxx:874-882`: empty face when `!wasSP` so every Cos is checked.
    // `cxx:883`: deviation on the original pcurves.
    let mut maxdev = if was_sp {
        match face {
            Some(face) => check_same_parameter(edge, face),
            None => check_same_parameter_all(edge),
        }
    } else {
        check_same_parameter_all(edge)
    };
    if sp {
        if let Some(copy) = copy_edge.as_ref() {
            // `cxx:889-912`: compare and select the best variant.
            // `cxx:892`: two-arg `CheckSameParameter` (empty face).
            let mut brl_tol = BRepTool::edge_tolerance(copy); // cxx:891
            let brl_dev = check_same_parameter_all(copy);
            if brl_tol < brl_dev {
                brl_tol = brl_dev; // cxx:895-898
            }
            let picked = brl_tol < maxdev;
            if zz_sp() {
                let (fp, lp) = BRepTool::edge_parameters(edge);
                eprintln!(
                    "ZZ_SPP was_sp={} tol={tol:.9e} maxdev={maxdev:.9e} brl_tol={brl_tol:.9e} brl_dev={brl_dev:.9e} picked={} range=[{fp:.9e},{lp:.9e}]",
                    was_sp as i32,
                    picked as i32
                );
            }
            if picked {
                copy_pcurves(edge, copy); // cxx:906
                maxdev = brl_tol; // cxx:907
                reg.set_edge_tolerance(&edge.0, brl_tol); // cxx:908
            }
        }
    }
    // `cxx:915-922`: restore the vertex tolerances captured at `cxx:820-823`,
    // because `BRepLib::SameParameter` may have widened them through the copy.
    // `ShapeFix_ShapeTolerance::SetTolerance` writes the value *exactly*
    // (`ShapeFix_ShapeTolerance.cxx:142-164`) and ignores a non-positive
    // precision (`cxx:149-152`).
    for (v, tol_v) in [(v1.as_ref(), tol_fv), (v2.as_ref(), tol_lv)] {
        if let Some(v) = v {
            let value = maxdev.max(tol_v);
            if value > 0.0 {
                v.set_tolerance(value);
            }
        }
    }
    if maxdev > tol {
        if zz_sp() {
            let (fp, lp) = BRepTool::edge_parameters(edge);
            eprintln!(
                "ZZ_SP raise tol={tol:.9e} maxdev={maxdev:.9e} was_sp={} face={} range=[{fp:.9e},{lp:.9e}]",
                was_sp as i32,
                face.is_some() as i32
            );
        }
        reg.set_edge_tolerance(&edge.0, maxdev);
        fix_vertex_tolerance_edge(edge);
    }
}

/// `ZZ_SP` traces every edge tolerance raised by `FixSameParameter`.
fn zz_sp() -> bool {
    static FLAG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FLAG.get_or_init(|| std::env::var_os("ZZ_SP").is_some())
}
