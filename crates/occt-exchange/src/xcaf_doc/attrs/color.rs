//! `XCAFDoc_Color` (`XCAFDoc_Color.cxx`).

use occt_core::quantity::{Color, ColorRGBA, NameOfColor};

use super::super::guids::COLOR_ATTR_ID;
use super::super::label::{LabelData, LabelId, XcafDocument};

/// Color attribute payload (`myColor`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColorAttr {
    pub rgba: ColorRGBA,
}

impl Default for ColorAttr {
    fn default() -> Self {
        Self {
            rgba: ColorRGBA {
                r: 0.0,
                g: 0.0,
                b: 0.0,
                a: 1.0,
            },
        }
    }
}

impl ColorAttr {
    pub fn get_id() -> &'static str {
        COLOR_ATTR_ID
    }

    pub fn from_color(c: Color) -> Self {
        Self {
            rgba: ColorRGBA {
                r: c.r,
                g: c.g,
                b: c.b,
                a: 1.0,
            },
        }
    }

    pub fn from_rgba(c: ColorRGBA) -> Self {
        Self { rgba: c }
    }

    pub fn from_name(n: NameOfColor) -> Self {
        Self::from_color(Color::from_name(n))
    }

    pub fn from_rgb(r: f64, g: f64, b: f64, alpha: f64) -> Self {
        Self {
            rgba: ColorRGBA {
                r: r as f32,
                g: g as f32,
                b: b as f32,
                a: alpha as f32,
            },
        }
    }

    pub fn get_color(&self) -> Color {
        Color {
            r: self.rgba.r,
            g: self.rgba.g,
            b: self.rgba.b,
        }
    }

    pub fn get_color_rgba(&self) -> ColorRGBA {
        self.rgba
    }

    pub fn get_alpha(&self) -> f32 {
        self.rgba.a
    }

    pub fn get_rgb(&self) -> (f64, f64, f64) {
        (self.rgba.r as f64, self.rgba.g as f64, self.rgba.b as f64)
    }
}

/// `XCAFDoc_Color::Set(L, C)` (`cxx:43-67`).
pub fn set_on_label(doc: &mut XcafDocument, lab: usize, rgba: ColorRGBA) {
    if let Some(l) = doc.get_mut(lab) {
        l.color_attr = Some(rgba);
        l.alive = true;
    }
}

pub fn get_from_label(doc: &XcafDocument, lab: usize) -> Option<ColorRGBA> {
    doc.get(lab).and_then(|l| l.color_attr)
}

pub fn is_color_label(lab: &LabelData) -> bool {
    lab.color_attr.is_some()
}

pub fn find_equal(doc: &XcafDocument, base: usize, col: ColorRGBA) -> LabelId {
    let Some(base_l) = doc.get(base) else {
        return None;
    };
    for &c in &base_l.children {
        if let Some(attr) = doc.get(c).and_then(|l| l.color_attr) {
            if colors_equal(attr, col) {
                return Some(c);
            }
        }
    }
    None
}

fn colors_equal(a: ColorRGBA, b: ColorRGBA) -> bool {
    (a.r - b.r).abs() < 1e-7
        && (a.g - b.g).abs() < 1e-7
        && (a.b - b.b).abs() < 1e-7
        && (a.a - b.a).abs() < 1e-7
}
