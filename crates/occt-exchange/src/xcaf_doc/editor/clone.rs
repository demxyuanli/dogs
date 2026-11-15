//! Editor CloneShapeLabel / CloneMetaData / Rescale (`XCAFDoc_Editor.cxx:247-600`, `:706+`).

use occt_core::gp::{GpPnt, GpTrsf, GpVec};
use occt_core::toploc::TopLocLocation;
use occt_topo::shape_ops::transform_shape;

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
        for ty in ColorType::all() {
            if let Some(link) = doc.get(src).and_then(|l| l.color_link(ty)) {
                if let Some(l) = doc.get_mut(dst) {
                    l.set_color_link(ty, Some(link));
                }
            }
        }
        let layers = doc
            .get(src)
            .map(|l| l.layer_links.clone())
            .unwrap_or_default();
        if let Some(l) = doc.get_mut(dst) {
            l.layer_links = layers;
        }
        let (inv, cbl) = doc
            .get(src)
            .map(|l| (l.invisible, l.color_by_layer))
            .unwrap_or((false, false));
        if let Some(l) = doc.get_mut(dst) {
            l.invisible = inv;
            l.color_by_layer = cbl;
        }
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

    /// `RescaleGeometry` (`cxx:706-840`) — scale parts via BRep transform and
    /// occurrence location translation; update area/volume/centroid attributes.
    pub fn rescale_geometry(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        lab: usize,
        scale: f64,
        force_if_not_root: bool,
    ) -> bool {
        if scale.abs() <= f64::EPSILON {
            return false;
        }
        if !force_if_not_root {
            let free = shape_tool.get_free_shapes(doc);
            if !free.contains(&lab) && lab != shape_tool.base_label() {
                return false;
            }
        }

        let mut stack = vec![lab];
        let mut seen = std::collections::HashSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n) {
                continue;
            }
            if shape_tool.is_assembly(doc, n) {
                for comp in shape_tool.get_components(doc, n, false) {
                    // Occurrence: scale translation (`cxx:824-829`).
                    let loc = shape_tool.get_location(doc, comp);
                    if !loc.is_identity() {
                        let mut trsf = loc.transformation();
                        let tp = trsf.translation_part();
                        trsf.set_translation_part(&GpVec::new(
                            tp.x() * scale,
                            tp.y() * scale,
                            tp.z() * scale,
                        ));
                        let new_loc = TopLocLocation::composed(&trsf, TopLocLocation::identity());
                        if let Some(l) = doc.get_mut(comp) {
                            l.location = Some(new_loc);
                        }
                    }
                    if let Some(r) = shape_tool.get_referred_shape(doc, comp) {
                        stack.push(r);
                    }
                }
                continue;
            }
            // Part: transform NamedShape geometry (`cxx:777-822`).
            let Some(mut shape) = shape_tool.get_shape(doc, n) else {
                continue;
            };
            let mut trsf = GpTrsf::identity();
            let _ = trsf.set_scale(&GpPnt::new(0.0, 0.0, 0.0), scale);
            if transform_shape(&mut shape, &trsf).is_err() {
                continue;
            }
            shape_tool.set_shape(doc, n, shape);
            for sub in shape_tool.get_sub_shapes(doc, n) {
                if let Some(mut ss) = shape_tool.get_shape(doc, sub) {
                    let _ = transform_shape(&mut ss, &trsf);
                    shape_tool.set_shape(doc, sub, ss);
                }
            }
            if let Some(l) = doc.get_mut(n) {
                if let Some(a) = l.area.as_mut() {
                    *a *= scale * scale;
                }
                if let Some(v) = l.volume.as_mut() {
                    *v *= scale * scale * scale;
                }
                if let Some((x, y, z)) = l.centroid.as_mut() {
                    *x *= scale;
                    *y *= scale;
                    *z *= scale;
                }
            }
        }
        shape_tool.update_assemblies(doc);
        true
    }
}
