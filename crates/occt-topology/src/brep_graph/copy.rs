//! `BRepGraph_Copy` — graph-to-graph deep copy.
//!
//! Source: `BRepGraph_Copy.hxx` / `.cxx`. Non-empty ensure* append lives in
//! `copy_ensure.rs`. GeomPolicy::Copy deep-clones via `clone_dyn`
//! (`Geom_Geometry::Copy` stand-in).

use super::copy_remap::{CopyMode, CopyRemap};
use super::graph::BRepGraph;
use super::node_id::NodeId;
use super::rep_id::RepKind;

/// `BRepGraph_Copy::GeomPolicy` (`hxx:52-57`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GeomPolicy {
    #[default]
    Copy,
    Share,
    Drop,
}

/// `BRepGraph_Copy::MeshPolicy` (`hxx:61-66`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MeshPolicy {
    #[default]
    Copy,
    Share,
    Drop,
}

/// `BRepGraph_Copy::CachePolicy` (`hxx:69-73`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CachePolicy {
    #[default]
    Drop,
    CopyFresh,
}

/// `BRepGraph_Copy::Perform` (`cxx:1283-1401`) — external copy subset.
///
/// Self-copy (same graph object) is not expressible with simultaneous
/// `&` / `&mut` borrows; callers must skip when source is the target.
pub fn perform(
    source: &BRepGraph,
    target: &mut BRepGraph,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
    cache_policy: CachePolicy,
) -> bool {
    if source.is_empty() {
        return false;
    }
    if !target.is_empty() {
        return super::copy_ensure::perform_ensure_append(
            source,
            target,
            geom_policy,
            mesh_policy,
            cache_policy,
        );
    }

    // Empty target: identity fast path (`cxx:1394-1401`).
    copy_full_graph_identity(source, target, geom_policy, mesh_policy, cache_policy)
}

/// `CopyNode` (`cxx:1406-1469`) — topology ensure* subset.
pub fn copy_node(
    source: &BRepGraph,
    target: &mut BRepGraph,
    node: NodeId,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
    cache_policy: CachePolicy,
) -> NodeId {
    if source.is_empty() || !node.is_valid() {
        return NodeId::default();
    }
    let mut ctx =
        super::copy_ensure::GraphCopyContext::new(source, target, geom_policy, mesh_policy);
    super::copy_ensure::ensure_node(&mut ctx, node);
    let mapped = super::copy_ensure::mapped_node(&ctx, node);
    let remap_map = ctx.item_remap.clone();
    let caches = if cache_policy == CachePolicy::CopyFresh {
        Some((
            source.cache_mesh().clone(),
            source.cache_derived_state().clone(),
        ))
    } else {
        None
    };
    drop(ctx);
    if let Some((mesh, derived)) = caches {
        let mut remap = CopyRemap::with_map(source, target, &remap_map, CopyMode::Copy);
        mesh.copy_fresh_to(&mut remap);
        derived.copy_fresh_to(&mut remap);
    }
    mapped
}

/// Identity empty-target copy (`cxx:1244-1277`) subset.
fn copy_full_graph_identity(
    source: &BRepGraph,
    target: &mut BRepGraph,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
    cache_policy: CachePolicy,
) -> bool {
    target.clear();
    target.storage = source.storage().clone();
    apply_geom_mesh_policy(&mut target.storage, geom_policy, mesh_policy);
    target.set_root(source.root());
    target.append_flat_roots(source.flat_roots().to_vec());
    *target.layer_topo_supplement_mut() = source.layer_topo_supplement().clone();

    if cache_policy == CachePolicy::CopyFresh {
        let mesh = source.cache_mesh().clone();
        let derived = source.cache_derived_state().clone();
        let mut remap = CopyRemap::identity(source, target, CopyMode::Copy);
        mesh.copy_fresh_to(&mut remap);
        derived.copy_fresh_to(&mut remap);
    }
    true
}

/// Apply Drop / deep-Copy policies after identity table clone
/// (`copyRepresentationsIdentity` `cxx:1085-1148`).
fn apply_geom_mesh_policy(
    storage: &mut super::storage::Storage,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
) {
    use std::sync::Arc;

    use super::rep_id::{
        CoEdgeCurve2DRepId, CoEdgePolygon2DRepId, CoEdgePolygonOnTriRepId, EdgeCurve3DRepId,
        EdgePolygon3DRepId, FaceSurfaceRepId, FaceTriangulationRepId,
    };

    match geom_policy {
        GeomPolicy::Drop => {
            for i in 0..storage.nb_edge_curves3d() {
                storage.mark_rep_removed(RepKind::EdgeCurve3D, i);
            }
            for i in 0..storage.nb_face_surfaces() {
                storage.mark_rep_removed(RepKind::FaceSurface, i);
            }
            for i in 0..storage.nb_coedge_curves2d() {
                storage.mark_rep_removed(RepKind::CoEdgeCurve2D, i);
            }
        }
        GeomPolicy::Copy => {
            for i in 0..storage.nb_face_surfaces() {
                let id = FaceSurfaceRepId::new(i);
                if let Some(surf) = storage.face_surface_rep(id).surface.clone() {
                    storage.face_surface_rep_mut(id).surface = Some(Arc::from(surf.clone_dyn()));
                }
            }
            for i in 0..storage.nb_edge_curves3d() {
                let id = EdgeCurve3DRepId::new(i);
                if let Some(curve) = storage.edge_curve3d_rep(id).curve.clone() {
                    storage.edge_curve3d_rep_mut(id).curve = Some(Arc::from(curve.clone_dyn()));
                }
            }
            for i in 0..storage.nb_coedge_curves2d() {
                let id = CoEdgeCurve2DRepId::new(i);
                if let Some(curve) = storage.coedge_curve2d_rep(id).curve.clone() {
                    storage.coedge_curve2d_rep_mut(id).curve = Some(Arc::from(curve.clone_dyn()));
                }
            }
        }
        GeomPolicy::Share => {}
    }

    match mesh_policy {
        MeshPolicy::Drop => {
            for i in 0..storage.nb_edge_polygons3d() {
                storage.mark_rep_removed(RepKind::EdgePolygon3D, i);
            }
            for i in 0..storage.nb_face_triangulations() {
                storage.mark_rep_removed(RepKind::FaceTriangulation, i);
            }
            for i in 0..storage.nb_coedge_polygons2d() {
                storage.mark_rep_removed(RepKind::CoEdgePolygon2D, i);
            }
            for i in 0..storage.nb_coedge_polygons_on_tri() {
                storage.mark_rep_removed(RepKind::CoEdgePolygonOnTri, i);
            }
        }
        MeshPolicy::Copy => {
            for i in 0..storage.nb_face_triangulations() {
                let id = FaceTriangulationRepId::new(i);
                if let Some(tri) = storage.face_triangulation_rep(id).triangulation.clone() {
                    storage.face_triangulation_rep_mut(id).triangulation =
                        Some(Arc::new((*tri).clone()));
                }
            }
            for i in 0..storage.nb_edge_polygons3d() {
                let id = EdgePolygon3DRepId::new(i);
                if let Some(poly) = storage.edge_polygon3d_rep(id).polygon.clone() {
                    storage.edge_polygon3d_rep_mut(id).polygon = Some(Arc::new((*poly).clone()));
                }
            }
            for i in 0..storage.nb_coedge_polygons2d() {
                let id = CoEdgePolygon2DRepId::new(i);
                if let Some(poly) = storage.coedge_polygon2d_rep(id).polygon.clone() {
                    storage.coedge_polygon2d_rep_mut(id).polygon = Some(Arc::new((*poly).clone()));
                }
            }
            for i in 0..storage.nb_coedge_polygons_on_tri() {
                let id = CoEdgePolygonOnTriRepId::new(i);
                if let Some(poly) = storage.coedge_polygon_on_tri_rep(id).polygon.clone() {
                    storage.coedge_polygon_on_tri_rep_mut(id).polygon =
                        Some(Arc::new((*poly).clone()));
                }
            }
        }
        MeshPolicy::Share => {}
    }
}
