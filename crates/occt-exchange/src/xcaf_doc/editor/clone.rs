//! Editor CloneShapeLabel / CloneMetaData / Rescale (`XCAFDoc_Editor.cxx:247-600`, `:706+`).

use occt_core::toploc::TopLocLocation;

use super::super::color_tool::ColorTool;
use super::super::color_type::ColorType;
use super::super::label::{LabelId, XcafDocument};
use super::super::layer_tool::LayerTool;
use super::super::shape_tool::ShapeTool;
use super::expand_extract::Editor;

impl Editor {
    /// `CloneShapeLabel` (`cxx:247-310`).
    pub fn clone_shape_label(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        src: usize,
        dst_parent: usize,
    ) -> LabelId {
        let Some(shape) = shape_tool.get_shape(doc, src) else {
            return None;
        };
        if shape_tool.is_assembly(doc, src) {
            let new_l = shape_tool
                .add_shape(doc, shape, true, false)
                .unwrap_or_else(|| shape_tool.new_shape(doc));
            // Re-parent under dst when dst is an assembly.
            if shape_tool.is_assembly(doc, dst_parent) || shape_tool.is_simple_shape(doc, dst_parent)
            {
                let _ = shape_tool.add_component_label(
                    doc,
                    dst_parent,
                    new_l,
                    TopLocLocation::identity(),
                );
            }
            for comp in shape_tool.get_components(doc, src, false) {
                if let Some(ref_l) = shape_tool.get_referred_shape(doc, comp) {
                    let _ = Self::clone_shape_label(doc, shape_tool, ref_l, new_l);
                }
            }
            Self::clone_meta_data(doc, src, new_l);
            return Some(new_l);
        }
        let new_l = shape_tool.add_shape(doc, shape, false, false)?;
        if shape_tool.is_assembly(doc, dst_parent) || shape_tool.is_simple_shape(doc, dst_parent) {
            let loc = shape_tool.get_location(doc, src);
            let _ = shape_tool.add_component_label(doc, dst_parent, new_l, loc);
        }
        Self::clone_meta_data(doc, src, new_l);
        Some(new_l)
    }

    /// `CloneMetaData` (`cxx:313-600`) — colors, layers, names, visibility.
    pub fn clone_meta_data(doc: &mut XcafDocument, src: usize, dst: usize) {
        if let Some(name) = doc.name(src).map(|s| s.to_string()) {
            doc.set_name(dst, name);
        }
        // Colors
        for ty in ColorType::all() {
            if let Some(link) = doc.get(src).and_then(|l| l.color_link(ty)) {
                if let Some(l) = doc.get_mut(dst) {
                    l.set_color_link(ty, Some(link));
                }
            }
        }
        // Layers
        let layers = doc
            .get(src)
            .map(|l| l.layer_links.clone())
            .unwrap_or_default();
        if let Some(l) = doc.get_mut(dst) {
            l.layer_links = layers;
        }
        // Visibility / color-by-layer
        let (inv, cbl) = doc
            .get(src)
            .map(|l| (l.invisible, l.color_by_layer))
            .unwrap_or((false, false));
        if let Some(l) = doc.get_mut(dst) {
            l.invisible = inv;
            l.color_by_layer = cbl;
        }
        // Volume / area / centroid
        let (vol, area, cent) = doc
            .get(src)
            .map(|l| (l.volume, l.area, l.centroid))
            .unwrap_or((None, None, None));
        if let Some(l) = doc.get_mut(dst) {
            l.volume = vol;
            l.area = area;
            l.centroid = cent;
        }
        let _ = (ColorTool::get_id(), LayerTool::get_id());
    }

    /// `RescaleGeometry` (`cxx:706+`) — UNPORTED full transform of NamedShape
    /// geometry; records intent only when a shape is present.
    pub fn rescale_geometry(
        doc: &mut XcafDocument,
        shape_tool: &ShapeTool,
        lab: usize,
        scale: f64,
    ) -> bool {
        let Some(shape) = shape_tool.get_shape(doc, lab) else {
            return false;
        };
        // Without BRepTools GTrsf modification, keep the shape and scale the
        // location translation part when non-identity.
        if scale == 1.0 {
            return true;
        }
        let loc = shape.location().clone();
        if loc.is_identity() {
            return true;
        }
        let mut trsf = loc.transformation();
        // Scale the translation vector of the location transform.
        let loc_xyz = trsf.translation_part();
        trsf.set_translation_part(&occt_core::gp::GpVec::new(
            loc_xyz.x() * scale,
            loc_xyz.y() * scale,
            loc_xyz.z() * scale,
        ));
        let new_loc = TopLocLocation::composed(&trsf, TopLocLocation::identity());
        if let Some(l) = doc.get_mut(lab) {
            l.location = Some(new_loc);
        }
        true
    }
}
