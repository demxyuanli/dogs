//! `XCAFDoc` package (`TKXCAF/XCAFDoc`) — document tools and attributes.
//!
//! This module ports the XCAFDoc *tool* control flow onto a lightweight label
//! store ([`label::XcafDocument`]). Full OCAF `TDF_Attribute` Restore/Paste/
//! DumpJson plumbing is UNPORTED (no TDocStd document framework here).
//!
//! Existing lite helpers in `crate::xcaf` and shape-tree methods on
//! `crate::model::BRepModel` remain for mesh writers; new STEP/XCAF code should
//! prefer these tools.

pub mod assembly_item;
pub mod attribute_info;
pub mod attrs;
pub mod clipping_plane_tool;
pub mod color_tool;
pub mod color_type;
pub mod dim_tol_tool;
pub mod document_tool;
pub mod editor;
pub mod graph_node;
pub mod guids;
pub mod label;
pub mod layer_tool;
pub mod material_tool;
pub mod notes;
pub mod shape_tool;
pub mod view_tool;
pub mod vis_material_tool;

pub use assembly_item::{AssemblyGraph, AssemblyItemId, AssemblyItemRef, AssemblyIterator};
pub use attribute_info::attribute_info;
pub use clipping_plane_tool::{ClippingPlane, ClippingPlaneTool};
pub use color_tool::ColorTool;
pub use color_type::ColorType;
pub use dim_tol_tool::DimTolTool;
pub use document_tool::DocumentTool;
pub use editor::Editor;
pub use label::{DocSection, LabelData, LabelId, XcafDocument};
pub use layer_tool::LayerTool;
pub use material_tool::MaterialTool;
pub use notes::NotesTool;
pub use shape_tool::ShapeTool;
pub use view_tool::{ViewData, ViewTool};
pub use vis_material_tool::VisMaterialTool;

/// Convenience: create a document and attach all standard tools
/// (`XCAFDoc_DocumentTool::Set` side effects).
pub fn init_xcaf_document() -> (XcafDocument, DocumentTool, ShapeTool, ColorTool, LayerTool) {
    let mut doc = XcafDocument::new();
    let root = doc.root;
    let dt = DocumentTool::set(&mut doc, root, true);
    let shape = ShapeTool::set(&mut doc, root);
    let color = ColorTool::set(&mut doc, root);
    let layer = LayerTool::set(&mut doc, root);
    let _ = DimTolTool::set(&mut doc, root);
    let _ = MaterialTool::set(&mut doc, root);
    let _ = NotesTool::set(&mut doc, root);
    let _ = ViewTool::set(&mut doc, root);
    let _ = ClippingPlaneTool::set(&mut doc, root);
    (doc, dt, shape, color, layer)
}
