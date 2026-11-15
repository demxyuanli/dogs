//! `TopoDSToStep_FacetedTool` (`TopoDSToStep_FacetedTool.cxx`).

use occt_geom::surface_kind::is_plane_type;
use occt_topo::abs::ShapeType;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape};
use occt_topo::topo_tools::explorer_shapes;

use super::errors::FacetedToolError;

/// `TopoDSToStep_FacetedTool`.
pub struct FacetedTool;

impl FacetedTool {
    /// `CheckTopoDSShape` — all faces planar, all edges lines.
    pub fn check_topo_ds_shape(shape: &TopoShape) -> FacetedToolError {
        for fsh in explorer_shapes(shape, ShapeType::Face) {
            let Some(face) = Face::wrap(fsh) else {
                return FacetedToolError::SurfaceNotPlane;
            };
            let Some(surf) = BRepTool::face_surface(&face) else {
                return FacetedToolError::SurfaceNotPlane;
            };
            if !is_plane_type(surf.as_ref()) {
                return FacetedToolError::SurfaceNotPlane;
            }
        }
        for esh in explorer_shapes(shape, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(esh) else {
                return FacetedToolError::CurveNotLine;
            };
            let Some(curv) = BRepTool::edge_curve(&edge) else {
                return FacetedToolError::CurveNotLine;
            };
            if !curv.is_line() {
                return FacetedToolError::CurveNotLine;
            }
        }
        FacetedToolError::FacetedDone
    }
}
