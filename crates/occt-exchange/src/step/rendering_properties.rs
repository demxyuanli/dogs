//! `STEPConstruct_RenderingProperties`. Source:
//! `STEPConstruct_RenderingProperties.cxx` / `.hxx`.
//!
//! Reader side only: `Init(SurfaceStyleRenderingWithProperties)`
//! (`STEPConstruct_RenderingProperties.cxx:356-442`) and the accessors
//! `IsDefined` / `GetRGBAColor` / `SurfaceColor` / `Transparency` the STEP color
//! reader and the OBJ material writer use.
//!
//! Writer side: `CreateRenderingProperties` (`cxx:194-282`),
//! `CreateXCAFMaterial` (`cxx:286-352`), `IsMaterialConvertible` (`cxx:652-656`).
//! Reflectance fields are carried because `Init` sets `myIsDefined` through
//! them: a `SURFACE_STYLE_RENDERING_WITH_PROPERTIES` whose only property is a
//! reflectance makes the style defined even without a color.

use std::collections::HashMap;

use occt_core::quantity::{Color, ColorRGBA};

use crate::xcaf_doc_vis_material::{LinearRgb, XcafDocVisMaterialCommon};

use super::construct_styles::decode_color;
use super::*;

/// `StepVisual_ShadingSurfaceMethod` (`StepVisual_ShadingSurfaceMethod.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShadingSurfaceMethod {
    ConstantShading,
    ColourShading,
    DotShading,
    NormalShading,
}

/// `STEPConstruct_RenderingProperties` (`STEPConstruct_RenderingProperties.hxx:83-224`).
#[derive(Debug, Clone)]
pub struct RenderingProperties {
    /// `mySurfaceColor` — a `Quantity_Color`, i.e. sRGB in this port.
    surface_color: Color,
    /// `myTransparency` (0.0 opaque - 1.0 fully transparent).
    transparency: f64,
    /// `myRenderingMethod`.
    rendering_method: ShadingSurfaceMethod,
    /// `myIsDefined`.
    is_defined: bool,
    /// `myAmbientReflectance` — `(value, is_set)`.
    ambient_reflectance: (f64, bool),
    /// `myDiffuseReflectance` — `(value, is_set)`.
    diffuse_reflectance: (f64, bool),
    /// `mySpecularReflectance` — `(value, is_set)`.
    specular_reflectance: (f64, bool),
    /// `mySpecularExponent` — `(value, is_set)`.
    specular_exponent: (f64, bool),
    /// `mySpecularColour` — `(value, is_set)`.
    specular_color: (Color, bool),
}

impl Default for RenderingProperties {
    /// `STEPConstruct_RenderingProperties::STEPConstruct_RenderingProperties`
    /// (`cxx:33-44`): `mySurfaceColor` is `Quantity_NOC_WHITE`.
    fn default() -> Self {
        Self {
            surface_color: Color::WHITE,
            transparency: 0.0,
            rendering_method: ShadingSurfaceMethod::NormalShading,
            is_defined: false,
            ambient_reflectance: (0.0, false),
            diffuse_reflectance: (0.0, false),
            specular_reflectance: (0.0, false),
            specular_exponent: (0.0, false),
            specular_color: (Color::WHITE, false),
        }
    }
}

impl RenderingProperties {
    /// `STEPConstruct_RenderingProperties::IsDefined` (`hxx:172`).
    pub fn is_defined(&self) -> bool {
        self.is_defined
    }

    /// `STEPConstruct_RenderingProperties::GetRGBAColor` (`hxx:146-149`).
    pub fn rgba_color(&self) -> ColorRGBA {
        ColorRGBA {
            r: self.surface_color.r,
            g: self.surface_color.g,
            b: self.surface_color.b,
            a: (1.0 - self.transparency) as f32,
        }
    }

    /// `STEPConstruct_RenderingProperties::SurfaceColor` (`hxx:153`).
    pub fn surface_color(&self) -> Color {
        self.surface_color
    }

    /// `STEPConstruct_RenderingProperties::Transparency` (`hxx:157`).
    pub fn transparency(&self) -> f64 {
        self.transparency
    }

    /// `STEPConstruct_RenderingProperties::RenderingMethod`
    /// (`STEPConstruct_RenderingProperties.hxx`).
    pub fn rendering_method(&self) -> ShadingSurfaceMethod {
        self.rendering_method
    }

    /// `STEPConstruct_RenderingProperties::Init(SurfaceStyleRenderingWithProperties)`
    /// (`cxx:356-442`).
    ///
    /// `rendering_properties` is the id of `@N =
    /// SURFACE_STYLE_RENDERING_WITH_PROPERTIES(rendering_method, surface_color,
    /// (properties))`
    /// (`RWStepVisual_RWSurfaceStyleRenderingWithProperties.cxx:35-108`).
    pub(in crate::step) fn init(&mut self, records: &HashMap<usize, Record>, rendering_properties: usize) {
        self.surface_color = Color::WHITE;
        self.transparency = 0.0;
        self.rendering_method = ShadingSurfaceMethod::NormalShading;
        self.is_defined = false;
        self.ambient_reflectance = (0.0, false);
        self.diffuse_reflectance = (0.0, false);
        self.specular_reflectance = (0.0, false);
        self.specular_exponent = (0.0, false);
        self.specular_color = (Color::WHITE, false);

        let Some(rec) = records.get(&rendering_properties) else {
            return;
        };
        if rec.type_name != "SURFACE_STYLE_RENDERING_WITH_PROPERTIES" {
            return;
        }
        // `myRenderingMethod = theRenderingProperties->RenderingMethod()`
        // (`cxx:376`).
        self.rendering_method = match rec.args.first().map(|s| s.trim()) {
            Some(".CONSTANT_SHADING.") => ShadingSurfaceMethod::ConstantShading,
            Some(".COLOUR_SHADING.") => ShadingSurfaceMethod::ColourShading,
            Some(".DOT_SHADING.") => ShadingSurfaceMethod::DotShading,
            _ => ShadingSurfaceMethod::NormalShading,
        };

        // `occ::handle<StepVisual_Colour> aColor =
        // theRenderingProperties->SurfaceColour(); if (!aColor.IsNull()) { ... }`
        // (`cxx:377-386`).
        if let Some(color) = rec.args.get(1).and_then(|a| parse_ref(a)) {
            if let Some(decoded) = decode_color(records, color) {
                self.surface_color = decoded;
                self.is_defined = true;
            }
        }

        // `aProperties = theRenderingProperties->Properties()` (`cxx:388-442`).
        let props = rec.args.get(2).map(String::as_str).unwrap_or("()");
        for prop in parse_ref_list(props) {
            let Some(prec) = records.get(&prop) else { continue };
            let args = &prec.args;
            match prec.type_name.as_str() {
                "SURFACE_STYLE_TRANSPARENT" => {
                    // `cxx:396-403`.
                    if let Ok(t) = parse_f64(args.first().map(String::as_str).unwrap_or("$")) {
                        self.transparency = t;
                        self.is_defined = true;
                    }
                }
                // The `RenderingPropertiesSelect` downcasts in `cxx:405-424` are
                // on the *handle*, so the most derived member of the
                // `SURFACE_STYLE_REFLECTANCE_AMBIENT(_DIFFUSE(_SPECULAR))`
                // family matches first, exactly as below.
                "SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE_SPECULAR" => {
                    // `RWStepVisual_RWSurfaceStyleReflectanceAmbientDiffuseSpecular.cxx:46-64`.
                    if let (Ok(amb), Ok(dif), Ok(spec), Ok(exp)) = (
                        parse_f64(args.first().map(String::as_str).unwrap_or("$")),
                        parse_f64(args.get(1).map(String::as_str).unwrap_or("$")),
                        parse_f64(args.get(2).map(String::as_str).unwrap_or("$")),
                        parse_f64(args.get(3).map(String::as_str).unwrap_or("$")),
                    ) {
                        self.is_defined = true;
                        self.ambient_reflectance = (amb, true);
                        self.diffuse_reflectance = (dif, true);
                        self.specular_reflectance = (spec, true);
                        self.specular_exponent = (exp, true);
                        self.specular_color = match args.get(4).and_then(|a| parse_ref(a)) {
                            Some(c) => match decode_color(records, c) {
                                Some(decoded) => (decoded, true),
                                None => (Color::WHITE, false),
                            },
                            None => (Color::WHITE, false),
                        };
                    }
                }
                "SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE" => {
                    // `cxx:426-434`; attribute layout
                    // `RWStepVisual_RWSurfaceStyleReflectanceAmbientDiffuse.cxx:46-49`.
                    if let (Ok(amb), Ok(dif)) = (
                        parse_f64(args.first().map(String::as_str).unwrap_or("$")),
                        parse_f64(args.get(1).map(String::as_str).unwrap_or("$")),
                    ) {
                        self.ambient_reflectance = (amb, true);
                        self.diffuse_reflectance = (dif, true);
                        self.is_defined = true;
                    }
                }
                "SURFACE_STYLE_REFLECTANCE_AMBIENT" => {
                    // `cxx:436-440`; layout
                    // `RWStepVisual_RWSurfaceStyleReflectanceAmbient.cxx:46-49`.
                    if let Ok(amb) = parse_f64(args.first().map(String::as_str).unwrap_or("$")) {
                        self.ambient_reflectance = (amb, true);
                        self.is_defined = true;
                    }
                }
                _ => {}
            }
        }
    }

    /// `CreateRenderingProperties()` (`cxx:194-197`) — draft property list.
    pub fn create_rendering_properties(&self) -> Option<RenderingPropertiesDraft> {
        self.create_rendering_properties_with_color(None)
    }

    /// `CreateRenderingProperties(Colour)` (`cxx:201-282`).
    pub fn create_rendering_properties_with_color(
        &self,
        render_color: Option<Color>,
    ) -> Option<RenderingPropertiesDraft> {
        if !self.is_defined {
            return None;
        }
        let surface = render_color.unwrap_or(self.surface_color);
        let has_full = self.specular_color.1
            && self.specular_exponent.1
            && self.specular_reflectance.1
            && self.diffuse_reflectance.1
            && self.ambient_reflectance.1;
        let has_diff_amb = self.diffuse_reflectance.1
            && self.ambient_reflectance.1
            && !self.specular_reflectance.1;
        let has_amb_only = self.ambient_reflectance.1
            && !self.diffuse_reflectance.1
            && !self.specular_reflectance.1;

        let mut props = Vec::new();
        props.push(RenderPropDraft::Transparent {
            value: self.transparency,
        });
        if has_amb_only {
            props.push(RenderPropDraft::Ambient {
                ambient: self.ambient_reflectance.0,
            });
        } else if has_diff_amb {
            props.push(RenderPropDraft::AmbientDiffuse {
                ambient: self.ambient_reflectance.0,
                diffuse: self.diffuse_reflectance.0,
            });
        } else if has_full {
            props.push(RenderPropDraft::AmbientDiffuseSpecular {
                ambient: self.ambient_reflectance.0,
                diffuse: self.diffuse_reflectance.0,
                specular: self.specular_reflectance.0,
                exponent: self.specular_exponent.0,
                color: self.specular_color.0,
            });
        }
        Some(RenderingPropertiesDraft {
            method: self.rendering_method,
            surface_color: surface,
            properties: props,
        })
    }

    /// `CreateXCAFMaterial` (`cxx:286-352`).
    pub fn create_xcaf_material(&self) -> XcafDocVisMaterialCommon {
        if !self.is_defined {
            return XcafDocVisMaterialCommon::undefined();
        }
        let mut mat = XcafDocVisMaterialCommon::default();
        mat.diffuse_color = LinearRgb::new(
            self.surface_color.r,
            self.surface_color.g,
            self.surface_color.b,
        );
        mat.transparency = self.transparency as f32;
        mat.is_defined = true;
        mat.ambient_color = LinearRgb::new(0.1, 0.1, 0.1);
        mat.specular_color = LinearRgb::new(0.2, 0.2, 0.2);
        mat.emissive_color = LinearRgb::new(0.0, 0.0, 0.0);
        mat.shininess = 1.0;

        if self.ambient_reflectance.1 {
            let f = self.ambient_reflectance.0.clamp(0.0, 1.0);
            mat.ambient_color = LinearRgb::new(
                (self.surface_color.r as f64 * f) as f32,
                (self.surface_color.g as f64 * f) as f32,
                (self.surface_color.b as f64 * f) as f32,
            );
        }
        if self.specular_color.1 {
            mat.specular_color = LinearRgb::new(
                self.specular_color.0.r,
                self.specular_color.0.g,
                self.specular_color.0.b,
            );
        } else if self.specular_reflectance.1 {
            let f = self.specular_reflectance.0.clamp(0.0, 1.0);
            mat.specular_color = LinearRgb::new(
                (self.surface_color.r as f64 * f) as f32,
                (self.surface_color.g as f64 * f) as f32,
                (self.surface_color.b as f64 * f) as f32,
            );
        }
        if self.specular_exponent.1 {
            const SCALE: f64 = 128.0;
            mat.shininess = (self.specular_exponent.0 / SCALE).min(1.0) as f32;
        }
        mat
    }

    /// `IsMaterialConvertible` (`cxx:652-656`).
    pub fn is_material_convertible(&self) -> bool {
        self.is_defined
            && self.ambient_reflectance.1
            && self.diffuse_reflectance.1
            && self.specular_reflectance.1
            && self.specular_exponent.1
    }

    /// Init from common material fields (`cxx:446+` VisMaterialCommon arm).
    pub fn init_from_common_material(&mut self, mat: &XcafDocVisMaterialCommon) {
        if !mat.is_defined {
            self.is_defined = false;
            return;
        }
        self.surface_color = Color {
            r: mat.diffuse_color.r,
            g: mat.diffuse_color.g,
            b: mat.diffuse_color.b,
        };
        self.transparency = mat.transparency as f64;
        self.ambient_reflectance = (1.0, true);
        self.diffuse_reflectance = (1.0, true);
        self.specular_reflectance = (1.0, true);
        self.specular_exponent = ((mat.shininess as f64) * 128.0, true);
        self.specular_color = (
            Color {
                r: mat.specular_color.r,
                g: mat.specular_color.g,
                b: mat.specular_color.b,
            },
            true,
        );
        self.is_defined = true;
    }
}

/// Draft for `SURFACE_STYLE_RENDERING_WITH_PROPERTIES` emission.
#[derive(Debug, Clone)]
pub struct RenderingPropertiesDraft {
    pub method: ShadingSurfaceMethod,
    pub surface_color: Color,
    pub properties: Vec<RenderPropDraft>,
}

/// One `RenderingPropertiesSelect` member.
#[derive(Debug, Clone)]
pub enum RenderPropDraft {
    Transparent { value: f64 },
    Ambient { ambient: f64 },
    AmbientDiffuse { ambient: f64, diffuse: f64 },
    AmbientDiffuseSpecular {
        ambient: f64,
        diffuse: f64,
        specular: f64,
        exponent: f64,
        color: Color,
    },
}
