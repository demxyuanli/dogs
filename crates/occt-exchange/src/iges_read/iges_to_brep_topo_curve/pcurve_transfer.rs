use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;

use occt_topo::abs::Orientation;
use occt_topo::builder::TopoBuilder;
use occt_topo::meshing::edge_discret::CurveOnSurface;
use occt_topo::shape::{Edge, TopoShape};
use occt_topo::tgeometry::GeometryRegistry;

use super::super::iges_data_iges_model::EntityData;
use super::super::iges_to_brep_curve_and_surface::Session;

use super::pcurve_edge::{attach_pcurve, mapped_pcurve};

pub(in crate::iges_read) fn transfer_pcurve(
    from: &Edge,
    to: &Edge,
    face: &TopoShape,
) -> bool {
    // `IGESToBRep::TransferPCurve` (`IGESToBRep.cxx:396-478`): copies the
    // pcurve of `from` on `face` onto `to`. When `to` already carries one the
    // edge becomes a seam edge holding both (`PCurve` and `PCurve2`), after
    // re-parameterising the stored one to the incoming range.
    let reg = GeometryRegistry::global();
    let key = GeometryRegistry::shape_key(face);
    let pcs = reg.edge_pcurves(&from.0, key);
    let Some(pc) = pcs.into_iter().next() else {
        return false;
    };
    let (a, b) = reg
        .pcurve_range(&from.0, key)
        .unwrap_or_else(|| reg.edge_parameters(&from.0));

    // `BRep_Tool::CurveOnSurface(toedge, face, olda, oldb)` (`cxx:407`), whose
    // closed-surface arm (`BRep_Tool.cxx:388-395`) answers `PCurve2` for the
    // occurrence that is REVERSED relative to the face.
    let stored = reg.edge_pcurves(&to.0, key);
    let reversed = (to.0.orientation() == Orientation::Reversed)
        != (face.orientation() == Orientation::Reversed);
    let old = if reversed && stored.len() > 1 {
        stored.get(1).cloned()
    } else {
        stored.into_iter().next()
    };
    let Some(mut old_pc) = old else {
        // `cxx:459-464`: first pcurve on `to`.
        attach_pcurve(to, face, pc, a, b);
        return true;
    };

    let mut result = true;
    let (old_a, old_b) = reg
        .pcurve_range(&to.0, key)
        .unwrap_or_else(|| reg.edge_parameters(&to.0));
    if old_a != a || old_b != b {
        // `cxx:411-441`: `GeomLib::SameRange(Precision::PConfusion(), ...)`;
        // a failure keeps the stored pcurve as it is and reports false.
        match occt_geom::geom_lib_same_range_2d::same_range_2d(
            PCONFUSION, &old_pc, old_a, old_b, a, b,
        ) {
            Ok(c) => old_pc = c,
            Err(_) => result = false,
        }
    }
    // `cxx:443-457`: the two representations are ordered by the orientation of
    // `to`. `cxx:465`: `B.Range(toedge, face, a, b)`.
    let curves = if to.0.orientation() == Orientation::Forward {
        vec![pc, old_pc]
    } else {
        vec![old_pc, pc]
    };
    reg.set_edge_pcurves(&to.0, key, curves);
    reg.set_pcurve_range(&to.0, key, a, b);
    // `cxx:466-476`: SameRange asks whether the 3D range equals `[a, b]`; a
    // null 3D curve (`BRep_Tool::Curve` answers null after
    // `ShapeBuild_Edge::RemoveCurve3d`, `IGESToBRep_BRepEntity.cxx:435`) keeps
    // the flag true.
    let (f3, l3) = reg.edge_parameters(&to.0);
    let same = match reg.edge_curve(&to.0) {
        Some(_) => !(f3 != a || l3 != b),
        None => true,
    };
    reg.set_same_range(&to.0, same);
    result
}

/// Diagnostic only: `DOGS_IGES_MERGE_TRACE` dumps the pcurve a merged edge
/// carries at each step of `IGESToBRep_IGESBoundary::Transfer`'s both-sides arm
/// (`cxx:369-434`), with the 3D value at the same parameters, so a range that a
/// later step rewrites can be pinned to that step.
pub(in crate::iges_read) fn trace_merge(
    tag: &str,
    k: usize,
    edge: &Edge,
    face: &TopoShape,
) {
    if std::env::var_os("DOGS_IGES_MERGE_TRACE").is_none() {
        return;
    }
    let reg = GeometryRegistry::global();
    let key = GeometryRegistry::shape_key(face);
    let (a, b) = reg
        .pcurve_range(&edge.0, key)
        .unwrap_or_else(|| reg.edge_parameters(&edge.0));
    let (f3, l3) = reg.edge_parameters(&edge.0);
    let pcs = reg.edge_pcurves(&edge.0, key);
    let mut text = String::new();
    for (i, pc) in pcs.iter().enumerate() {
        let p = pc.d0(a);
        let q = pc.d0(b);
        text.push_str(&format!(
            " pc{i}({})[{:.9},{:.9}]=({:.9},{:.9})->({:.9},{:.9})",
            curve2d_kind(pc.as_ref()),
            a,
            b,
            p.x(),
            p.y(),
            q.x(),
            q.y()
        ));
    }
    let (c3a, c3b) = match reg.edge_curve(&edge.0) {
        Some(c) => {
            let p = c.d0(a);
            let q = c.d0(b);
            (
                format!("({:.6},{:.6},{:.6})", p.x(), p.y(), p.z()),
                format!("({:.6},{:.6},{:.6})", q.x(), q.y(), q.z()),
            )
        }
        None => ("null".into(), "null".into()),
    };
    eprintln!(
        "MERGE {tag} k={k} edge={:#x} ori={:?} npc={} pcrange=[{a:.9},{b:.9}] 3drange=[{f3:.9},{l3:.9}] c3d {c3a}->{c3b}{text}",
        std::sync::Arc::as_ptr(&edge.0.tshape) as usize,
        edge.0.orientation(),
        pcs.len()
    );
}

/// Diagnostic only: one line per edge with the shape address, orientation,
/// 3D endpoints and tolerances, so the same edge can be followed across
/// `connect_next_wire`, `boundary_after_check` and `rebuild_disconnected`.
pub(in crate::iges_read) fn trace_edges_addr(tag: &str, edges: &[Edge]) {
    if std::env::var_os("DOGS_IGES_MERGE_TRACE").is_none() {
        return;
    }
    let list = edges
        .iter()
        .map(|e| format!("{:x}/{:?}", std::sync::Arc::as_ptr(&e.0.tshape) as usize, e.0.orientation()))
        .collect::<Vec<_>>()
        .join(" ");
    eprintln!("MERGE edges {tag} n={} [{list}]", edges.len());
}

fn curve2d_kind(pc: &dyn Curve2d) -> &'static str {    if pc.gp_lin2d().is_some() {
        "line"
    } else if pc.gp_circ2d().is_some() {
        "circ"
    } else if pc.bspline_poles2d().is_some() {
        "bspl"
    } else if pc.trimmed_basis().is_some() {
        "trim"
    } else {
        "other"
    }
}

pub(in crate::iges_read) fn curve_sequence(
    model: &super::super::iges_data_iges_model::IgesModel,
    index: usize,
) -> Result<Vec<usize>, String> {
    // `IGESToBRep::IGESCurveToSequenceOfIGESCurve`.
    match &model.entity(index)?.data {
        EntityData::Composite { curves } => {
            let mut out = Vec::new();
            for child in curves.clone() {
                out.extend(curve_sequence(model, child)?);
            }
            Ok(out)
        }
        _ => Ok(vec![index]),
    }
}

pub(in crate::iges_read) fn edges_from_2d(
    session: &mut Session<'_>,
    index: usize,
    face: &TopoShape,
    trans: &occt_core::gp::GpTrsf2d,
    u_fact: f64,
) -> Result<Vec<Edge>, String> {
    // `Transfer2dTopoCurve` (`cxx:910-946`). Entity 130 is
    // `Transfer2dOffsetCurve` (`cxx:941-943`), which may be a wire.
    if session.model.entity(index)?.type_number == 130 {
        let shape = super::super::offset_curve::transfer_2d_offset_curve(
            session, index, face, trans, u_fact,
        )?;
        return edges_of(&shape);
    }
    edges_from_2d_basic(session, index, face, trans, u_fact)
}

/// `Transfer2dTopoBasicCurve` (`IGESToBRep_TopoCurve.cxx:1127-1309`): the
/// single pcurve edge, except that a C0 B-spline pcurve becomes one edge per
/// C1 piece (`cxx:1232-1256`).
pub(in crate::iges_read) fn edges_from_2d_basic(
    session: &Session<'_>,
    index: usize,
    face: &TopoShape,
    trans: &occt_core::gp::GpTrsf2d,
    u_fact: f64,
) -> Result<Vec<Edge>, String> {
    let (pc, first, last) = mapped_pcurve(session, index, face, trans, u_fact)?;
    // `cxx:1232-1237`: `IsKind(STANDARD_TYPE(Geom2d_BSplineCurve))` &&
    // `Continuity() < GeomAbs_C1` && `GetContinuity() >= 1`.
    let mut pieces = None;
    if session.continuity >= 1
        && pc.is_bspline2d()
        && pc.continuity() < occt_topo::shape_upgrade::GEOMABS_C1
    {
        // `cxx:1238`: `ShapeAlgo::AlgoContainer()->C0BSplineToSequenceOfC1BSplineCurve`.
        pieces = occt_topo::shape_upgrade::c0_bspline2d_to_sequence_of_c1_bspline_curve(pc.as_ref());
    }
    let Some(pieces) = pieces else {
        // `cxx:1257-1274`: `ShapeBuild_Edge().MakeEdge(myedge, mycurve2d, face, a, b)`.
        return Ok(vec![edge_from_pcurve(pc, first, last, face)?]);
    };
    // `cxx:1239-1253`: `ShapeBuild_Edge().MakeEdge(myedge, seqBS->Value(i), face)`
    // -> `BRepLib_MakeEdge(C2d, S)` -> `Init(C2d, S, FirstParameter, LastParameter)`.
    let mut edges = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let f = piece.first_parameter();
        let l = piece.last_parameter();
        edges.push(edge_from_pcurve(piece, f, l, face)?);
    }
    Ok(edges)
}

/// The edge tail of `Transfer2dTopoBasicCurve` (`cxx:1259-1274`) for one
/// pcurve span, shared by the split and unsplit arms.
fn edge_from_pcurve(
    pc: Arc<dyn Curve2d>,
    first: f64,
    last: f64,
    face: &TopoShape,
) -> Result<Edge, String> {
    let surf = GeometryRegistry::global()
        .face_surface(face)
        .ok_or_else(|| "IGES face has no surface".to_string())?;
    // `ShapeBuild_Edge().MakeEdge(myedge, mycurve2d, face, a, b)`
    // (`IGESToBRep_TopoCurve.cxx:1263`) -> `BRepBuilderAPI_MakeEdge(C2d, S,
    // p1, p2)` -> `BRepLib_MakeEdge::Init(C2d, S, null, null, p1, p2)`
    // (`BRepLib_MakeEdge.cxx:905-1094`). `Err` is the `Transfer2dTopoBasicCurve`
    // failure arm for a null edge (`cxx:1265-1271`).
    let Some(build) = occt_topo::brep_lib_make_edge::init_2d(&pc, &surf, first, last) else {
        return Err(
            "IGES_1005 edge construction error: IGESToBRep_TopoCurve.cxx:1265-1271".into(),
        );
    };
    let curve3d: Arc<dyn occt_geom::Curve> =
        Arc::new(CurveOnSurface::new(pc.clone(), surf, build.first, build.last));
    let b = TopoBuilder::new();
    let mut edge = b.make_edge(curve3d, build.first, build.last);
    // `ShapeBuild_Edge::MakeEdge(edge, C2d, S, L, p1, p2)`
    // (`ShapeBuild_Edge.cxx:851-870`): the edge carries the pcurve only, so
    // `BRep_Tool::Curve` is null. `ShapeFix_Edge::FixAddCurve3d`
    // (`ShapeFix_Edge.cxx:618-638`) rebuilds it from the pcurve.
    GeometryRegistry::global().set_curve3d_null(&edge.0, true);
    occt_topo::brep_lib_make_edge::add_endpoint_vertices(&b, &mut edge, &build);
    // `cxx:1089-1092`: a swapped non-periodic range stores the edge REVERSED.
    if build.reverse {
        edge.0.set_orientation(occt_topo::abs::Orientation::Reversed);
    }
    attach_pcurve(&edge, face, pc, build.first, build.last);
    Ok(edge)
}

pub(in crate::iges_read) fn edges_of(shape: &TopoShape) -> Result<Vec<Edge>, String> {
    if shape.is_edge() {
        return Ok(vec![Edge(shape.clone())]);
    }
    if shape.is_wire() {
        let kids = shape.tshape.read().expect("lock").children.clone();
        let mut edges = Vec::new();
        for kid in kids {
            if kid.is_edge() {
                edges.push(Edge(kid));
            } else {
                return Err("IGES wire child is not an edge".into());
            }
        }
        return Ok(edges);
    }
    Err("IGES curve transfer did not produce an edge or a wire".into())
}
