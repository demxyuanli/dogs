//! `BRepGraph_Tool::Face` (`BRepGraph_Tool.cxx:51-81`, `:825-1100`).

use std::sync::Arc;

use occt_core::bnd::BndBox2d;
use occt_core::gp::GpTrsf;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_core::toploc::TopLocLocation;
use occt_geom::geom_bnd_lib::curve2d::add_curve2d;
use occt_geom::Surface;

use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::ref_id::FaceRefId;
use super::super::rep_id::RepKind;
use super::super::{FaceId, WireId};
use super::coedge;
use super::lookup::face_of;
use super::{FaceUsage, TransformedSurfaceQuery};

/// `addWireUVBounds` (`BRepGraph_Tool.cxx:51-63`).
fn add_wire_uv_bounds(graph: &BRepGraph, wire: WireId, bnd: &mut BndBox2d) -> bool {
    let storage = graph.storage();
    if !wire.is_valid_in(storage.nb(NodeKind::Wire)) {
        return false;
    }
    for &coedge_id in &storage.wire_relations(wire).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let adaptor = coedge::pcurve_adaptor(graph, coedge_id);
        if let Some(curve) = adaptor.curve() {
            add_curve2d(
                curve.as_ref(),
                adaptor.first_parameter(),
                adaptor.last_parameter(),
                CONFUSION,
                bnd,
            );
        }
    }
    !bnd.is_void()
}

/// `wireUVBounds` (`BRepGraph_Tool.cxx:65-81`).
fn wire_uv_bounds(graph: &BRepGraph, wire: WireId) -> Option<(f64, f64, f64, f64)> {
    let mut bnd = BndBox2d::new();
    if !add_wire_uv_bounds(graph, wire, &mut bnd) {
        return None;
    }
    bnd.get()
}

/// `BRepGraph_Tool::Face::Usage` (`cxx:825-838`).
pub fn usage(graph: &BRepGraph, face_ref: FaceRefId) -> FaceUsage {
    let storage = graph.storage();
    if !face_ref.is_valid_in(storage.nb_face_refs())
        || storage.is_ref_removed(face_ref.to_ref_id())
    {
        return FaceUsage::default();
    }
    let a_ref = storage.face_ref(face_ref);
    if !a_ref.child_face_id.is_valid() || storage.is_node_removed(a_ref.child_face_id.to_node_id())
    {
        return FaceUsage::default();
    }
    FaceUsage::new(
        a_ref.child_face_id,
        TopLocLocation::identity(),
        a_ref.orientation.to_orientation(),
    )
}

/// `BRepGraph_Tool::Face::Tolerance(FaceId)` (`cxx:842-845`).
pub fn tolerance(graph: &BRepGraph, face: FaceId) -> f64 {
    graph.storage().face(face).tolerance
}

/// `BRepGraph_Tool::Face::Tolerance(FaceRefId)` (`cxx:849-854`).
pub fn tolerance_ref(graph: &BRepGraph, face_ref: FaceRefId) -> f64 {
    let face = face_of(graph, face_ref);
    if face.is_valid() {
        tolerance(graph, face)
    } else {
        0.0
    }
}

/// `BRepGraph_Tool::Face::HasSurface(FaceId)` (`cxx:858-861`).
pub fn has_surface(graph: &BRepGraph, face: FaceId) -> bool {
    surface(graph, face).is_some()
}

/// `BRepGraph_Tool::Face::HasSurface(FaceRefId)` (`cxx:865-870`).
pub fn has_surface_ref(graph: &BRepGraph, face_ref: FaceRefId) -> bool {
    let face = face_of(graph, face_ref);
    face.is_valid() && has_surface(graph, face)
}

/// `BRepGraph_Tool::Face::Surface(FaceId)` (`cxx:935-946`).
pub fn surface(graph: &BRepGraph, face: FaceId) -> Option<Arc<dyn Surface>> {
    let storage = graph.storage();
    let rep_id = storage.face(face).surface_rep_id;
    if !rep_id.is_valid_in(storage.nb_face_surfaces())
        || storage.is_rep_removed(RepKind::FaceSurface, rep_id.index)
    {
        return None;
    }
    storage.face_surface_rep(rep_id).surface.clone()
}

/// `BRepGraph_Tool::Face::Surface(FaceRefId)` (`cxx:950-955`).
pub fn surface_ref(graph: &BRepGraph, face_ref: FaceRefId) -> Option<Arc<dyn Surface>> {
    let face = face_of(graph, face_ref);
    if face.is_valid() {
        surface(graph, face)
    } else {
        None
    }
}

/// `BRepGraph_Tool::Face::NbWires(FaceId)` (`cxx:1053-1056`).
pub fn nb_wires(graph: &BRepGraph, face: FaceId) -> u32 {
    graph.storage().face_relations(face).wire_ref_ids.len() as u32
}

/// `BRepGraph_Tool::Face::NbWires(FaceRefId)` (`cxx:1060-1065`).
pub fn nb_wires_ref(graph: &BRepGraph, face_ref: FaceRefId) -> u32 {
    let face = face_of(graph, face_ref);
    if face.is_valid() {
        nb_wires(graph, face)
    } else {
        0
    }
}

/// `BRepGraph_Tool::Face::Bounds(FaceId)` (`cxx:1069-1082`).
pub fn bounds(graph: &BRepGraph, face: FaceId) -> (f64, f64, f64, f64) {
    match surface(graph, face) {
        Some(surf) => {
            let (u_min, u_max) = surf.u_range();
            let (v_min, v_max) = surf.v_range();
            (u_min, u_max, v_min, v_max)
        }
        None => (0.0, 0.0, 0.0, 0.0),
    }
}

/// `BRepGraph_Tool::Face::Bounds(FaceRefId)` (`cxx:1086-1100`).
pub fn bounds_ref(graph: &BRepGraph, face_ref: FaceRefId) -> (f64, f64, f64, f64) {
    let face = face_of(graph, face_ref);
    if face.is_valid() {
        bounds(graph, face)
    } else {
        (0.0, 0.0, 0.0, 0.0)
    }
}

/// `BRepGraph_Tool::Face::OuterWire(FaceId)` (`cxx:874-920`).
pub fn outer_wire(graph: &BRepGraph, face: FaceId) -> WireId {
    let storage = graph.storage();
    let mut result = WireId::invalid();
    let mut u_min = 0.0;
    let mut u_max = 0.0;
    let mut v_min = 0.0;
    let mut v_max = 0.0;

    for &wire_ref_id in &storage.face_relations(face).wire_ref_ids {
        if !wire_ref_id.is_valid_in(storage.nb_wire_refs())
            || storage.is_ref_removed(wire_ref_id.to_ref_id())
        {
            continue;
        }
        let wire_id = storage.wire_ref(wire_ref_id).child_wire_id;
        let Some((cur_u_min, cur_v_min, cur_u_max, cur_v_max)) = wire_uv_bounds(graph, wire_id)
        else {
            continue;
        };

        if !result.is_valid() {
            result = wire_id;
            u_min = cur_u_min;
            u_max = cur_u_max;
            v_min = cur_v_min;
            v_max = cur_v_max;
            continue;
        }

        if (cur_u_min - u_min) <= PCONFUSION
            && (cur_u_max - u_max) >= -PCONFUSION
            && (cur_v_min - v_min) <= PCONFUSION
            && (cur_v_max - v_max) >= -PCONFUSION
        {
            result = wire_id;
            u_min = cur_u_min;
            u_max = cur_u_max;
            v_min = cur_v_min;
            v_max = cur_v_max;
        }
    }
    result
}

/// `BRepGraph_Tool::Face::OuterWire(FaceRefId)` (`cxx:924-929`).
pub fn outer_wire_ref(graph: &BRepGraph, face_ref: FaceRefId) -> WireId {
    let face = face_of(graph, face_ref);
    if face.is_valid() {
        outer_wire(graph, face)
    } else {
        WireId::invalid()
    }
}

fn surface_adaptor_from(
    surf: Arc<dyn Surface>,
    trsf: GpTrsf,
    uv: Option<(f64, f64, f64, f64)>,
) -> TransformedSurfaceQuery {
    match uv {
        Some((u_first, u_last, v_first, v_last)) => TransformedSurfaceQuery {
            surface: Some(surf),
            trsf,
            u_first,
            u_last,
            v_first,
            v_last,
            has_uv_bounds: true,
        },
        None => {
            let (u_first, u_last) = surf.u_range();
            let (v_first, v_last) = surf.v_range();
            TransformedSurfaceQuery {
                surface: Some(surf),
                trsf,
                u_first,
                u_last,
                v_first,
                v_last,
                has_uv_bounds: false,
            }
        }
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor(FaceId)` (`cxx:959-968`).
pub fn surface_adaptor(graph: &BRepGraph, face: FaceId) -> TransformedSurfaceQuery {
    match surface(graph, face) {
        Some(surf) => surface_adaptor_from(surf, GpTrsf::identity(), None),
        None => TransformedSurfaceQuery::default(),
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor(FaceUsage)` (`cxx:972-983`).
pub fn surface_adaptor_usage(graph: &BRepGraph, the_ref: &FaceUsage) -> TransformedSurfaceQuery {
    match surface(graph, the_ref.def_id) {
        Some(surf) => {
            let trsf = if the_ref.location.is_identity() {
                GpTrsf::identity()
            } else {
                the_ref.location.transformation()
            };
            surface_adaptor_from(surf, trsf, None)
        }
        None => TransformedSurfaceQuery::default(),
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor(FaceRefId)` (`cxx:987-993`).
pub fn surface_adaptor_ref(graph: &BRepGraph, face_ref: FaceRefId) -> TransformedSurfaceQuery {
    let a_usage = usage(graph, face_ref);
    if a_usage.is_valid() {
        surface_adaptor_usage(graph, &a_usage)
    } else {
        TransformedSurfaceQuery::default()
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor` with UV (`cxx:997-1010`).
pub fn surface_adaptor_uv(
    graph: &BRepGraph,
    face: FaceId,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
) -> TransformedSurfaceQuery {
    match surface(graph, face) {
        Some(surf) => {
            surface_adaptor_from(surf, GpTrsf::identity(), Some((u_first, u_last, v_first, v_last)))
        }
        None => TransformedSurfaceQuery::default(),
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor(FaceUsage, UV)` (`cxx:1014-1033`).
pub fn surface_adaptor_usage_uv(
    graph: &BRepGraph,
    the_ref: &FaceUsage,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
) -> TransformedSurfaceQuery {
    match surface(graph, the_ref.def_id) {
        Some(surf) => {
            let trsf = if the_ref.location.is_identity() {
                GpTrsf::identity()
            } else {
                the_ref.location.transformation()
            };
            surface_adaptor_from(surf, trsf, Some((u_first, u_last, v_first, v_last)))
        }
        None => TransformedSurfaceQuery::default(),
    }
}

/// `BRepGraph_Tool::Face::SurfaceAdaptor(FaceRefId, UV)` (`cxx:1037-1049`).
pub fn surface_adaptor_ref_uv(
    graph: &BRepGraph,
    face_ref: FaceRefId,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
) -> TransformedSurfaceQuery {
    let a_usage = usage(graph, face_ref);
    if a_usage.is_valid() {
        surface_adaptor_usage_uv(graph, &a_usage, u_first, u_last, v_first, v_last)
    } else {
        TransformedSurfaceQuery::default()
    }
}
