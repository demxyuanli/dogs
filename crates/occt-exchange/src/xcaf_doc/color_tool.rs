//! `XCAFDoc_ColorTool` (`XCAFDoc_ColorTool.cxx`).

use occt_core::quantity::{Color, ColorRGBA};
use occt_topo::shape::TopoShape;

use super::attrs::color::{self as color_attr};
use super::color_type::ColorType;
use super::document_tool::DocumentTool;
use super::guids::{COLOR_BY_LAYER_GUID, COLOR_TOOL_ID, INVISIBLE_GUID};
use super::label::{LabelId, XcafDocument};
use super::shape_tool::ShapeTool;

static mut AUTO_NAMING: bool = true;

/// Color table tool.
#[derive(Debug, Clone)]
pub struct ColorTool {
    pub base: usize,
}

impl ColorTool {
    pub fn get_id() -> &'static str {
        COLOR_TOOL_ID
    }

    pub fn set_auto_naming(v: bool) {
        unsafe {
            AUTO_NAMING = v;
        }
    }

    pub fn auto_naming() -> bool {
        unsafe { AUTO_NAMING }
    }

    /// `Set` (`cxx:416-426`).
    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::colors_label(doc, access);
        Self { base }
    }

    pub fn base_label(&self) -> usize {
        self.base
    }

    /// `IsColor` (`cxx:69-73`).
    pub fn is_color(&self, doc: &XcafDocument, lab: usize) -> bool {
        self.get_color_rgba_of(doc, lab).is_some()
    }

    /// `GetColor(lab, col)` RGB (`cxx:77-86`).
    pub fn get_color_of(&self, doc: &XcafDocument, lab: usize) -> Option<Color> {
        self.get_color_rgba_of(doc, lab).map(|c| Color {
            r: c.r,
            g: c.g,
            b: c.b,
        })
    }

    /// `GetColor(lab, rgba)` (`cxx:90-101`).
    pub fn get_color_rgba_of(&self, doc: &XcafDocument, lab: usize) -> Option<ColorRGBA> {
        color_attr::get_from_label(doc, lab)
    }

    /// `FindColor` (`cxx:114-131`).
    pub fn find_color(&self, doc: &XcafDocument, col: ColorRGBA) -> LabelId {
        color_attr::find_equal(doc, self.base, col)
    }

    /// `AddColor` (`cxx:163-186`).
    pub fn add_color(&self, doc: &mut XcafDocument, col: ColorRGBA) -> usize {
        if let Some(existing) = self.find_color(doc, col) {
            return existing;
        }
        let lab = doc.new_child(self.base);
        color_attr::set_on_label(doc, lab, col);
        if Self::auto_naming() {
            let name = format!("Color ({},{},{},{})", col.r, col.g, col.b, col.a);
            doc.set_name(lab, name);
        }
        lab
    }

    pub fn add_color_rgb(&self, doc: &mut XcafDocument, col: Color) -> usize {
        self.add_color(
            doc,
            ColorRGBA {
                r: col.r,
                g: col.g,
                b: col.b,
                a: 1.0,
            },
        )
    }

    /// `RemoveColor` (`cxx:190-193`).
    pub fn remove_color(&self, doc: &mut XcafDocument, lab: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.forget_all();
        }
    }

    /// `GetColors` (`cxx:197-210`).
    pub fn get_colors(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| self.is_color(doc, c))
            .collect()
    }

    /// `SetColor(L, colorL, type)` (`cxx:214-224`).
    pub fn set_color_label(
        &self,
        doc: &mut XcafDocument,
        lab: usize,
        color_l: usize,
        ty: ColorType,
    ) {
        // TreeNode: color_l is father, lab is child (`Prepend`).
        if let Some(l) = doc.get_mut(lab) {
            l.set_color_link(ty, Some(color_l));
            l.alive = true;
        }
        if let Some(c) = doc.get_mut(color_l) {
            let users = &mut c.color_users[ty.index()];
            if !users.contains(&lab) {
                users.insert(0, lab); // Prepend
            }
        }
    }

    pub fn set_color_value(
        &self,
        doc: &mut XcafDocument,
        lab: usize,
        color: ColorRGBA,
        ty: ColorType,
    ) {
        let color_l = self.add_color(doc, color);
        self.set_color_label(doc, lab, color_l, ty);
    }

    /// `UnSetColor` (`cxx:248-251`).
    pub fn unset_color(&self, doc: &mut XcafDocument, lab: usize, ty: ColorType) {
        let old = doc.get(lab).and_then(|l| l.color_link(ty));
        if let Some(l) = doc.get_mut(lab) {
            l.set_color_link(ty, None);
        }
        if let Some(c) = old {
            if let Some(cl) = doc.get_mut(c) {
                cl.color_users[ty.index()].retain(|&u| u != lab);
            }
        }
    }

    /// `IsSet` (`cxx:255-259`).
    pub fn is_set(&self, doc: &XcafDocument, lab: usize, ty: ColorType) -> bool {
        doc.get(lab).and_then(|l| l.color_link(ty)).is_some()
    }

    /// `GetColor(L, type, colorL)` (`cxx:263-274`).
    pub fn get_color_label(&self, doc: &XcafDocument, lab: usize, ty: ColorType) -> LabelId {
        doc.get(lab).and_then(|l| l.color_link(ty))
    }

    pub fn get_color(&self, doc: &XcafDocument, lab: usize, ty: ColorType) -> Option<Color> {
        let color_l = self.get_color_label(doc, lab, ty)?;
        self.get_color_of(doc, color_l)
    }

    pub fn get_color_rgba(&self, doc: &XcafDocument, lab: usize, ty: ColorType) -> Option<ColorRGBA> {
        let color_l = self.get_color_label(doc, lab, ty)?;
        self.get_color_rgba_of(doc, color_l)
    }

    /// Shape overloads (`cxx:306-404`).
    pub fn set_color_on_shape(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        shape: &TopoShape,
        color_l: usize,
        ty: ColorType,
    ) -> bool {
        let Some(lab) = shape_tool.search(doc, shape, true, true, true) else {
            return false;
        };
        self.set_color_label(doc, lab, color_l, ty);
        true
    }

    pub fn unset_color_on_shape(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        shape: &TopoShape,
        ty: ColorType,
    ) -> bool {
        let Some(lab) = shape_tool.search(doc, shape, true, true, true) else {
            return false;
        };
        self.unset_color(doc, lab, ty);
        true
    }

    pub fn is_set_on_shape(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        shape: &TopoShape,
        ty: ColorType,
    ) -> bool {
        let Some(lab) = shape_tool.search(doc, shape, true, true, true) else {
            return false;
        };
        self.is_set(doc, lab, ty)
    }

    /// `IsVisible` (`cxx:442-446`).
    pub fn is_visible(&self, doc: &XcafDocument, lab: usize) -> bool {
        !doc.get(lab).map(|l| l.invisible).unwrap_or(false)
    }

    /// `SetVisibility` (`cxx:450-468`).
    pub fn set_visibility(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &ShapeTool,
        lab: usize,
        is_visible: bool,
    ) {
        if !is_visible {
            if shape_tool.is_shape(doc, lab) || shape_tool.get_shuo(doc, lab) {
                if let Some(l) = doc.get_mut(lab) {
                    l.invisible = true;
                    let _ = INVISIBLE_GUID;
                }
            }
        } else if let Some(l) = doc.get_mut(lab) {
            l.invisible = false;
        }
    }

    /// `IsColorByLayer` (`cxx:472-476`).
    pub fn is_color_by_layer(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).map(|l| l.color_by_layer).unwrap_or(false)
    }

    /// `SetColorByLayer` (`cxx:480-498`).
    pub fn set_color_by_layer(
        &self,
        doc: &mut XcafDocument,
        shape_tool: &ShapeTool,
        lab: usize,
        by_layer: bool,
    ) {
        if by_layer {
            if shape_tool.is_shape(doc, lab) || shape_tool.get_shuo(doc, lab) {
                if let Some(l) = doc.get_mut(lab) {
                    l.color_by_layer = true;
                    let _ = COLOR_BY_LAYER_GUID;
                }
            }
        } else if let Some(l) = doc.get_mut(lab) {
            l.color_by_layer = false;
        }
    }

    /// `ReverseChainsOfTreeNodes` (`cxx:689-709`) + `ReverseTreeNodes` (`cxx:665-685`).
    ///
    /// Reverses each color label's `color_users` lists for Surf/Curv/Gen —
    /// the port's stand-in for OCAF TreeNode First/Next/Previous chains.
    pub fn reverse_chains_of_tree_nodes(&self, doc: &mut XcafDocument) -> bool {
        let color_labs: Vec<usize> = {
            let Some(base) = doc.get(self.base) else {
                return true;
            };
            base.children.clone()
        };
        for lab in color_labs {
            if let Some(l) = doc.get_mut(lab) {
                for ty in ColorType::all() {
                    l.color_users[ty.index()].reverse();
                }
            }
        }
        true
    }
}
