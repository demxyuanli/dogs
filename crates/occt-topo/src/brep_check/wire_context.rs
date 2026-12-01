//! `BRepCheck_Wire::SelfIntersect` (`BRepCheck_Wire.cxx:1074-1744`), the first
//! of the four controls `BRepCheck_Wire::InContext(face)` runs (`cxx:228-254`:
//! `SelfIntersect`, `Closed`, `Orientation`, `Closed2d`).
//!
//! The check pair-tests every wire edge's pcurve on the face in 2D
//! (`Geom2dInt_GInter` with `IntRes2d_Domain` bounds), and accepts an
//! intersection only when it lands inside a vertex tolerance of a common
//! vertex of the two edges. Points that sit off that tolerance but still on one
//! common vertex go through the "yawn" test (`cxx:1409-1560`): the straight line
//! from the nearest common vertex to the intersection point must stay within
//! `2 * edge tolerance` of the edges at seven sampled parameters.
//!
//! UNPORTED, and why:
//! * `BRepCheck_Wire::Orientation` (`cxx:719-1070`) and `Closed2d`
//!   (`cxx:523-717`) have no port branch yet, so [`wire_in_context`] stops after
//!   `SelfIntersect` / `Closed`. Adding them needs their own `.cxx` alignment
//!   runs; guessing them here would inject rules OCCT does not have.
//! * `retE1` / `retE2` are returned for diagnostics only; none of the OCCT
//!   status consumers reads them.

use occt_core::bnd::BndBox2d;
use occt_core::elib::clib2d::parameter_lin2d;
use occt_core::gp::{GpDir, GpLin, GpPnt, GpVec};
use occt_core::intres2d::{IntRes2dDomain, IntRes2dPosition};
use occt_core::precision::{PCONFUSION, REAL_SMALL};
use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;

use crate::abs::{Orientation, ShapeType};
use crate::brep_check::{wire_closed, Status};
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, TopoShape, Wire};

/// `Inter2dTol` (`BRepCheck_Wire.cxx:1103`: `tolint = 1.e-10`).
const TOLINT: f64 = 1.0e-10;

/// `aPAR_T` (`BRepCheck_Wire.cxx:1621`), the fixed blend factor of the
/// line-coincidence probe.
const PAR_T: f64 = 0.43213918;

/// `ZZ_WIRECHK` diagnostic: the failing branch plus the two edge identities,
/// printed to stderr only. The record keeps its format; this is for tracing a
/// port/OCCT verdict split back to a `.cxx` branch.
fn dbg_fail(code: &str, e1: &Edge, e2: Option<&Edge>, extra: &str) {
    if !crate::debug_flags::zz_wirechk() {
        return;
    }
    let a = e1.0.shape_addr();
    let b = e2.map(|e| e.0.shape_addr()).unwrap_or(0);
    eprintln!("WIRECHK {code} e1={a} e2={b} {extra}");
}

/// Outcome of `BRepCheck_Wire::SelfIntersect`.
#[derive(Debug, Clone)]
pub struct SelfIntersectResult {
    pub status: Status,
    /// `retE1`.
    pub e1: Option<TopoShape>,
    /// `retE2`.
    pub e2: Option<TopoShape>,
}

impl SelfIntersectResult {
    fn status(status: Status) -> Self {
        Self { status, e1: None, e2: None }
    }

    fn pair(status: Status, e1: &TopoShape, e2: Option<&TopoShape>) -> Self {
        Self { status, e1: Some(e1.clone()), e2: e2.cloned() }
    }
}

/// 3D point of a pcurve parameter (`cxx:1193-1204`, `:1364-1384`,
/// `:1666-1686`): `BRep_Tool::Curve(E, L, f, l)` evaluated and transformed, or
/// the face surface at the pcurve's UV when the edge has no 3D curve.
fn point_on_pcurve(e: &Edge, surf: Option<&dyn Surface>, pc: &dyn Curve2d, param: f64) -> GpPnt {
    if let Some(c3d) = BRepTool::edge_curve_world(e) {
        return c3d.d0(param);
    }
    match surf {
        Some(s) => {
            let p = pc.d0(param);
            s.d0(p.x(), p.y())
        }
        None => {
            let p = pc.d0(param);
            GpPnt::new(p.x(), p.y(), 0.0)
        }
    }
}

/// `TopoDS_Iterator(E)` (`TopoDS_Iterator.cxx:47-77`): the edge's direct vertex
/// children, in occurrence order and with every occurrence kept. A closed edge
/// stores one `TShape` twice, once `FORWARD` and once `REVERSED`, and
/// `BRepCheck_Wire::SelfIntersect` needs both: its nearest-common-vertex search
/// (`cxx:1444-1457`) is what turns the two occurrences into two candidate
/// parameter pairs, and the tie branch picks the end that matches the
/// intersection parameter. Deduplicating here silently drops the far end and
/// leaves the `VParaOnEdge` of the near end in charge `(cxx:1469-1558)`.
fn edge_vertices(e: &Edge) -> Vec<TopoShape> {
    match e.0.tshape.read() {
        Ok(ts) => ts
            .children
            .iter()
            .filter(|c| c.shape_type() == ShapeType::Vertex)
            .cloned()
            .collect(),
        Err(_) => Vec::new(),
    }
}

/// The pcurve of `e` on `f` plus the range, or `None` for a null
/// `BRep_Tool::CurveOnSurface`. Shares `BRep_Tool::CurveOnSurface` semantics
/// with [`super::face`] (reversed face, seam `PCurve2`).
fn curve_on_face(e: &Edge, f: &Face) -> Option<(std::sync::Arc<dyn Curve2d>, f64, f64)> {
    let face_reversed = f.0.orientation() == Orientation::Reversed;
    let local_reversed = e.0.orientation().is_reversed() != face_reversed;
    let face_key = crate::tgeometry::GeometryRegistry::shape_key(&f.0);
    let reg = crate::tgeometry::GeometryRegistry::global();
    let pcs = reg.edge_pcurves(&e.0, face_key);
    if pcs.is_empty() {
        return Some(crate::boptools_2d::curve_on_surface_oriented(e, f, false)?);
    }
    let pc = if pcs.len() >= 2 && local_reversed { pcs[1].clone() } else { pcs[0].clone() };
    let (first, last) = reg
        .pcurve_range(&e.0, face_key)
        .unwrap_or_else(|| reg.edge_parameters(&e.0));
    Some((pc, first, last))
}

/// `CheckVertexTolerance` of the point comparison shared by the point and
/// segment arms: `p3dvttDistance <= (k * tolvtt)^2` for both 3D points.
fn inside_common_vertex(
    common: &[TopoShape],
    p3d: &GpPnt,
    p3d2: &GpPnt,
    scale: f64,
) -> bool {
    common.iter().any(|v| {
        let tolvtt = scale * BRepTool::vertex_tolerance(&crate::shape::Vertex(v.clone()));
        let lim = tolvtt * tolvtt;
        let d1 = BRepTool::vertex_point(&crate::shape::Vertex(v.clone())).square_distance(p3d);
        let d2 = BRepTool::vertex_point(&crate::shape::Vertex(v.clone())).square_distance(p3d2);
        d1 <= lim && d2 <= lim
    })
}

/// `BRepCheck_Wire::SelfIntersect(F, retE1, retE2, Update)`
/// (`BRepCheck_Wire.cxx:1074-1744`).
pub fn self_intersect(w: &Wire, f: &Face) -> SelfIntersectResult {
    // `cxx:1101-1106`: `BRepAdaptor_Surface HS; HS->Initialize(F, false)`.
    let surf = BRepTool::face_surface_world(f);

    // `cxx:1108-1113`: the wire's direct edges, deduplicated by `IsSame`.
    let mut emap: Vec<Edge> = Vec::new();
    for e in crate::topo_tools::edges_of_wire(w) {
        if !emap.iter().any(|o| crate::topo_tools::is_same(&o.0, &e.0)) {
            emap.push(e);
        }
    }
    let nbedges = emap.len();
    if nbedges == 0 {
        // `cxx:1117-1123`.
        return SelfIntersectResult::status(Status::EmptyWire);
    }

    // `cxx:1128-1129`: per-edge curve, domain and 2D box tables.
    let mut tab_cur: Vec<Option<std::sync::Arc<dyn Curve2d>>> = vec![None; nbedges];
    let mut tab_dom: Vec<IntRes2dDomain> = vec![IntRes2dDomain::new(); nbedges];
    let mut boxes: Vec<BndBox2d> = vec![BndBox2d::new(); nbedges];
    let mut first1 = 0.0f64;
    let mut last1 = 0.0f64;

    for i in 1..=nbedges {
        let e1 = emap[i - 1].clone();
        let c1: std::sync::Arc<dyn Curve2d>;
        let domain1: IntRes2dDomain;
        if i == 1 {
            // `cxx:1131-1167`.
            let Some((pc, mut f1, mut l1)) = curve_on_face(&e1, f) else {
                dbg_fail("cxx1134-null-pcurve-e1", &e1, None, "");
                return SelfIntersectResult::pair(
                    Status::SelfIntersectingWire,
                    &e1.0,
                    None,
                );
            };
            c1 = pc;
            // `cxx:1147-1158`: a periodic adaptor keeps its own range.
            if !c1.is_periodic() {
                if c1.first_parameter() > f1 {
                    f1 = c1.first_parameter();
                }
                if c1.last_parameter() < l1 {
                    l1 = c1.last_parameter();
                }
            }
            first1 = f1;
            last1 = l1;
            let (pfirst1, plast1) = BRepTool::uv_points(&e1, f);
            domain1 = IntRes2dDomain::bounded(&pfirst1, first1, TOLINT, &plast1, last1, TOLINT);
            crate::bnd_lib_add2d::add_geom2d_range(
                c1.as_ref(),
                first1,
                last1,
                PCONFUSION,
                &mut boxes[i - 1],
            );
        } else {
            // `cxx:1168-1171`: reuse the table filled by the `i == 1` pair loop.
            let Some(pc) = tab_cur[i - 1].clone() else {
                return SelfIntersectResult::status(Status::NoCurveOnSurface);
            };
            c1 = pc;
            domain1 = tab_dom[i - 1];
        }

        // `cxx:1172-1241`: self-intersection of `C1` inside its own domain.
        let mut inter = Geom2dIntGInter::new();
        inter.perform_curve(c1.as_ref(), &domain1, TOLINT, TOLINT);
        if inter.is_done() {
            for p in 1..=inter.nb_points() {
                let ip = inter.point(p);
                let tr1 = *ip.transition_of_first();
                let tr2 = *ip.transition_of_second();
                if tr1.position_on_curve() != IntRes2dPosition::Middle
                    && tr2.position_on_curve() != IntRes2dPosition::Middle
                {
                    continue;
                }
                // `cxx:1193-1220`: a point inside a vertex tolerance is the
                // wire meeting itself at that vertex, not a defect.
                let p3d = point_on_pcurve(&e1, surf.as_deref(), c1.as_ref(), ip.param_on_first());
                let mut localok = false;
                for v in edge_vertices(&e1) {
                    let tolvtt = BRepTool::vertex_tolerance(&crate::shape::Vertex(v.clone()));
                    if BRepTool::vertex_point(&crate::shape::Vertex(v)).square_distance(&p3d)
                        <= tolvtt * tolvtt
                    {
                        localok = true;
                    }
                }
                if !localok {
                    // `cxx:1221-1237`.
                    dbg_fail(
                        "cxx1221-selfpoint",
                        &e1,
                        None,
                        &format!("p={} npoints={}", p, inter.nb_points()),
                    );
                    return SelfIntersectResult::pair(Status::SelfIntersectingWire, &e1.0, None);
                }
            }
        }

        // `cxx:1243-1731`: every later edge against this one.
        for j in (i + 1)..=nbedges {
            let e2 = emap[j - 1].clone();
            let c2: std::sync::Arc<dyn Curve2d>;
            if i == 1 {
                // `cxx:1246-1282`.
                let (pc, mut f2, mut l2) = match curve_on_face(&e2, f) {
                    Some(t) => t,
                    None => return SelfIntersectResult::status(Status::NoCurveOnSurface),
                };
                if l2 <= f2 {
                    return SelfIntersectResult::status(Status::InvalidRange);
                }
                c2 = pc;
                if !c2.is_periodic() {
                    if c2.first_parameter() > f2 {
                        f2 = c2.first_parameter();
                    }
                    if c2.last_parameter() < l2 {
                        l2 = c2.last_parameter();
                    }
                }
                let (pfirst2, plast2) = BRepTool::uv_points(&e2, f);
                tab_dom[j - 1] =
                    IntRes2dDomain::bounded(&pfirst2, f2, TOLINT, &plast2, l2, TOLINT);
                crate::bnd_lib_add2d::add_geom2d_range(
                    c2.as_ref(),
                    f2,
                    l2,
                    PCONFUSION,
                    &mut boxes[j - 1],
                );
                tab_cur[j - 1] = Some(c2.clone());
            } else {
                // `cxx:1283-1287`.
                let Some(pc) = tab_cur[j - 1].clone() else {
                    return SelfIntersectResult::status(Status::NoCurveOnSurface);
                };
                c2 = pc;
            }
            // `cxx:1289-1292`.
            if boxes[i - 1].is_out_box(&boxes[j - 1]) {
                continue;
            }
            // `cxx:1294-1297`.
            if crate::topo_tools::is_same(&e1.0, &e2.0) {
                continue;
            }

            // `cxx:1303-1305`.
            inter.perform(c1.as_ref(), &domain1, c2.as_ref(), &tab_dom[j - 1], TOLINT, TOLINT);
            if !inter.is_done() {
                continue;
            }

            // `cxx:1307-1327`: `Vmap` is filled from `E1`'s vertex children and
            // the list itself from `E2`'s, so every entry carries **E2**'s
            // orientation - that orientation is what `BRep_Tool::Parameter`
            // reads for the closed-curve end (`BRep_Tool.cxx:1405-1415`,
            // `:1472-1486`). Building the list from `E1` instead hands `E2`'s
            // query a foreign orientation and pins the parameter to the wrong
            // end of a closed edge.
            let e1_children = edge_vertices(&e1);
            let common: Vec<TopoShape> = edge_vertices(&e2)
                .into_iter()
                .filter(|v| e1_children.iter().any(|w| crate::topo_tools::is_same(v, w)))
                .collect();

            let (f1r, l1r) = BRepTool::edge_parameters(&e1);
            let (f2r, l2r) = BRepTool::edge_parameters(&e2);

            // `cxx:1336-1581`: isolated intersection points.
            for p in 1..=inter.nb_points() {
                let ip = inter.point(p);
                let tr1 = *ip.transition_of_first();
                let tr2 = *ip.transition_of_second();
                if tr1.position_on_curve() != IntRes2dPosition::Middle
                    && tr2.position_on_curve() != IntRes2dPosition::Middle
                {
                    continue;
                }
                let p1 = ip.param_on_first();
                let p2 = ip.param_on_second();
                // `cxx:1356-1360`: an out-of-edge-range intersection is stale.
                if f1r - p1 > PCONFUSION
                    || p1 - l1r > PCONFUSION
                    || f2r - p2 > PCONFUSION
                    || p2 - l2r > PCONFUSION
                {
                    continue;
                }
                let p3d = point_on_pcurve(&e1, surf.as_deref(), c1.as_ref(), p1);
                let p3d2 = point_on_pcurve(&e2, surf.as_deref(), c2.as_ref(), p2);

                // `cxx:1387-1403`: inside a common vertex tolerance.
                let mut localok = inside_common_vertex(&common, &p3d, &p3d2, 1.1);
                if !localok && !common.is_empty() {
                    // `cxx:1412-1559`: the yawn test.
                    let mut nearest = GpPnt::new(0.0, 0.0, 0.0);
                    let mut dist_nearest = f64::MAX;
                    let mut vpar1 = 0.0f64;
                    let mut vpar2 = 0.0f64;
                    for v in &common {
                        let vtx = crate::shape::Vertex(v.clone());
                        let pv = BRepTool::vertex_point(&vtx);
                        let d = p3d.distance(&pv);
                        if d < dist_nearest {
                            nearest = pv;
                            dist_nearest = d;
                            vpar1 = BRepTool::parameter_of_vertex(&e1.0, v);
                            vpar2 = BRepTool::parameter_of_vertex(&e2.0, v);
                        } else if (d - dist_nearest).abs() < REAL_SMALL {
                            // `cxx:1446-1457`: a closed edge has two slots for
                            // the same vertex; take the nearer pair.
                            let n1 = BRepTool::parameter_of_vertex(&e1.0, v);
                            let n2 = BRepTool::parameter_of_vertex(&e2.0, v);
                            if (p1 - vpar1).abs() + (p2 - vpar2).abs()
                                > (p1 - n1).abs() + (p2 - n2).abs()
                            {
                                nearest = pv;
                                vpar1 = n1;
                                vpar2 = n2;
                            }
                        }
                    }
                    // `cxx:1458-1467`: tolerance-zero vertices.
                    if nearest.distance(&p3d) <= REAL_SMALL || nearest.distance(&p3d2) <= REAL_SMALL
                    {
                        localok = true;
                    } else {
                        // `cxx:1469-1558`.
                        let dir = GpVec::from_pnts(&nearest, &p3d);
                        // A null direction makes OCCT's `gp_Lin` constructor
                        // raise, which `BRepCheck_Analyzer` records as a
                        // failure (`BRepCheck_Analyzer.cxx:245-253`).
                        let Some(dir1) = GpDir::from_vec(&dir).ok() else {
                            return SelfIntersectResult::pair(
                                Status::CheckFail,
                                &e1.0,
                                Some(&e2.0),
                            );
                        };
                        let mut lig = GpLin::from_pnt_dir(nearest, dir1);
                        let du1 = 0.1 * (p1 - vpar1);
                        let du2 = 0.1 * (p2 - vpar2);
                        let tole1 = BRepTool::edge_tolerance(&e1);
                        let trace = crate::debug_flags::zz_wirechk();
                        if trace {
                            eprintln!(
                                "YAWN nearest=({:.9},{:.9},{:.9}) vpar1={vpar1:.17e} vpar2={vpar2:.17e} p1={p1:.17e} p2={p2:.17e} du1={du1:.9e} du2={du2:.9e}",
                                nearest.x(),
                                nearest.y(),
                                nearest.z()
                            );
                        }
                        localok = true;
                        for k in 2..9 {
                            let u = vpar1 + k as f64 * du1;
                            let p1s = point_on_pcurve(&e1, surf.as_deref(), c1.as_ref(), u);
                            let d = lig.distance(&p1s);
                            if trace {
                                eprintln!("YAWN e1 k={k} u={u:.17e} d={d:.9e} lim={:.9e}", tole1 * 2.0);
                            }
                            if d > tole1 * 2.0 {
                                localok = false;
                            }
                        }
                        // `cxx:1506-1537`: the same probe along edge 2.
                        let dir2 = GpVec::from_pnts(&nearest, &p3d2);
                        let Some(dir2) = GpDir::from_vec(&dir2).ok() else {
                            return SelfIntersectResult::pair(
                                Status::CheckFail,
                                &e1.0,
                                Some(&e2.0),
                            );
                        };
                        lig.set_direction(dir2);
                        let tole2 = BRepTool::edge_tolerance(&e2);
                        for k in 2..9 {
                            let u = vpar2 + k as f64 * du2;
                            let p2s = point_on_pcurve(&e2, surf.as_deref(), c2.as_ref(), u);
                            let d = lig.distance(&p2s);
                            if trace {
                                eprintln!("YAWN e2 k={k} u={u:.17e} d={d:.9e} lim={:.9e}", tole2 * 2.0);
                            }
                            if d > tole2 * 2.0 {
                                localok = false;
                            }
                        }
                        if trace {
                            eprintln!("YAWN localok={localok} tole1={tole1:.9e} tole2={tole2:.9e}");
                        }
                    }
                }
                if !localok {
                    // `cxx:1563-1578`.
                    let mut vtxt = String::new();
                    for v in &common {
                        let vtx = crate::shape::Vertex(v.clone());
                        let pv = BRepTool::vertex_point(&vtx);
                        let tv = BRepTool::vertex_tolerance(&vtx);
                        vtxt.push_str(&format!(
                            " v=({:.9},{:.9},{:.9},tol={tv:.12e},d3d={:.6e},d3d2={:.6e})",
                            pv.x(),
                            pv.y(),
                            pv.z(),
                            pv.square_distance(&p3d).sqrt(),
                            pv.square_distance(&p3d2).sqrt(),
                        ));
                    }
                    let (ef1, el1) = BRepTool::edge_parameters(&e1);
                    let (ef2, el2) = BRepTool::edge_parameters(&e2);
                    dbg_fail(
                        "cxx1563-pairpoint",
                        &e1,
                        Some(&e2),
                        &format!(
                            "p={} p1={p1:.17e} p2={p2:.17e} common={} range1=[{ef1:.9e},{el1:.9e}] range2=[{ef2:.9e},{el2:.9e}] p3d=({:.9},{:.9},{:.9}) p3d2=({:.9},{:.9},{:.9}){vtxt}",
                            p,
                            common.len(),
                            p3d.x(), p3d.y(), p3d.z(),
                            p3d2.x(), p3d2.y(), p3d2.z()
                        ),
                    );
                    return SelfIntersectResult::pair(
                        Status::SelfIntersectingWire,
                        &e1.0,
                        Some(&e2.0),
                    );
                }
            }

            // `cxx:1583-1729`: overlapping segments.
            for s in 1..=inter.nb_segments() {
                let seg = inter.segment(s);
                if !seg.has_first_point() || !seg.has_last_point() {
                    continue;
                }
                let pseg = [*seg.first_point(), *seg.last_point()];
                let mut localok = false;
                for k in 0..2 {
                    let ip = pseg[k];
                    let p1 = ip.param_on_first();
                    let p2 = ip.param_on_second();
                    let tr1 = *ip.transition_of_first();
                    let tr2 = *ip.transition_of_second();
                    let a_pcr1 = tr1.position_on_curve();
                    let a_pcr2 = tr2.position_on_curve();
                    if a_pcr1 != IntRes2dPosition::Middle && a_pcr2 != IntRes2dPosition::Middle {
                        // `cxx:1611-1657`: two coincident lines are a real
                        // overlap; any other pair meeting only at its
                        // extremities is accepted.
                        if c1.is_line() && c2.is_line() {
                            let tol_e1 = BRepTool::edge_tolerance(&e1);
                            let tol_e2 = BRepTool::edge_tolerance(&e2);
                            let tol2 = (tol_e1 + tol_e2) * (tol_e1 + tol_e2);
                            let (Some(l1), Some(l2)) = (c1.gp_lin2d(), c2.gp_lin2d()) else {
                                localok = true;
                                break;
                            };
                            let t11 = pseg[0].param_on_first();
                            let t12 = pseg[1].param_on_first();
                            let t21 = pseg[0].param_on_second();
                            let t22 = pseg[1].param_on_second();
                            let t1m = (1.0 - PAR_T) * t11 + PAR_T * t12;
                            let p1m = c1.value(t1m);
                            if l2.square_distance(&p1m) < tol2 {
                                let t2m = parameter_lin2d(&l2, &p1m);
                                if t2m > t21 && t2m < t22 {
                                    let d1 = l1.direction();
                                    let d2 = l2.direction();
                                    if d1.is_parallel(d2, occt_core::precision::ANGULAR) {
                                        localok = false;
                                        break;
                                    }
                                }
                            }
                        }
                        localok = true;
                        break;
                    }
                    // `cxx:1661-1708`.
                    let p3d = point_on_pcurve(&e1, surf.as_deref(), c1.as_ref(), p1);
                    let p3d2 = point_on_pcurve(&e2, surf.as_deref(), c2.as_ref(), p2);
                    if inside_common_vertex(&common, &p3d, &p3d2, 1.1) {
                        localok = true;
                        break;
                    }
                }
                if !localok {
                    // `cxx:1712-1727`.
                    dbg_fail("cxx1712-segment", &e1, Some(&e2), &format!("s={s}"));
                    return SelfIntersectResult::pair(
                        Status::SelfIntersectingWire,
                        &e1.0,
                        Some(&e2.0),
                    );
                }
            }
        }
    }

    SelfIntersectResult::status(Status::NoError)
}

/// `BRepCheck_Wire::InContext(face)` (`BRepCheck_Wire.cxx:228-254`): the first
/// failing control answers, and `NoError` is recorded only when none fails.
pub fn wire_in_context(w: &Wire, f: &Face) -> Vec<Status> {
    // `cxx:234-239`: `SelfIntersect` runs only under geometric controls, which
    // `BRepCheck_Analyzer` always turns on (`BRepCheck_Wire.cxx:130-132`).
    let st = self_intersect(w, f).status;
    if st != Status::NoError {
        return vec![st];
    }
    // `cxx:240-244`.
    let st = wire_closed(w);
    if st != Status::NoError {
        return vec![st];
    }
    // `cxx:245-254`: `Orientation` / `Closed2d` are unported (see the module
    // doc), so a wire that passes both ported controls answers `NoError`.
    vec![Status::NoError]
}
