//! `STEPConstruct_Styles` writing half (`STEPConstruct_Styles.cxx`).
//!
//! `EncodeColor` / `MakeColorPSA` / `GetColorPSA` / `AddStyle` / `CreateMDGPR`
//! / `ClearStyles` produce STEP record drafts for the writer. FinderProcess /
//! Model()->AddWithRefs stay outside this table.

use std::collections::HashMap;

use occt_core::quantity::Color;

use crate::step::rendering_properties::RenderingProperties;
use crate::step::step_real;

/// Draft STEP entity produced by the write helpers.
#[derive(Debug, Clone)]
pub struct StyleDraft {
    pub type_name: String,
    pub args: Vec<String>,
}

/// Colour entity id stand-in inside the write session (local draft index).
pub type ColourRef = usize;

/// `STEPConstruct_Styles` write-side state (`myStyles` / `myPSA` / `myMapOfStyles`).
#[derive(Debug, Clone, Default)]
pub struct StylesWrite {
    pub styles: Vec<usize>,
    pub psa: Vec<usize>,
    pub root_styles: Vec<usize>,
    /// Colour key -> PSA draft index.
    pub map_of_styles: HashMap<String, usize>,
    pub drafts: Vec<StyleDraft>,
    /// Predefined colour cache (DPDCs).
    pub dpdc: HashMap<String, ColourRef>,
    /// RGB colour cache keyed by "r,g,b".
    pub col_rgbs: HashMap<String, ColourRef>,
}

impl StylesWrite {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear_styles(&mut self) {
        self.styles.clear();
        self.psa.clear();
        self.root_styles.clear();
    }

    /// `AddStyle(StyledItem)` (`cxx:283-286`).
    pub fn add_style_id(&mut self, style: usize) {
        if !self.styles.contains(&style) {
            self.styles.push(style);
        }
    }

    /// `AddStyle(item, PSA, Override)` (`cxx:290-321`) — returns draft index.
    pub fn add_style(
        &mut self,
        item: Option<usize>,
        psa: usize,
        override_style: Option<usize>,
    ) -> usize {
        let item_arg = item.map(|i| format!("#{i}")).unwrap_or_else(|| "$".into());
        let psa_list = format!("(#{psa})");
        let (ty, name, extra) = if let Some(ovr) = override_style {
            (
                "OVER_RIDING_STYLED_ITEM",
                "'overriding color'",
                Some(format!("#{ovr}")),
            )
        } else {
            ("STYLED_ITEM", "'color'", None)
        };
        let mut args = vec![name.into(), psa_list, item_arg];
        if let Some(e) = extra {
            args.push(e);
        }
        let idx = self.push_draft(ty, args);
        self.styles.push(idx);
        self.psa.push(psa);
        idx
    }

    /// `CreateMDGPR` (`cxx:341-376`).
    pub fn create_mdgpr(&mut self, context: Option<usize>, write_schema: i32) -> Option<usize> {
        if self.styles.is_empty() {
            return None;
        }
        let elems = self
            .styles
            .iter()
            .map(|s| format!("#{s}"))
            .collect::<Vec<_>>()
            .join(",");
        let ctx = context.map(|c| format!("#{c}")).unwrap_or_else(|| "$".into());
        let idx = self.push_draft(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            vec!["''".into(), format!("({elems})"), ctx],
        );
        if write_schema == 3 {
            // AP203 subschema marker residual.
            self.push_draft(
                "APPLICATION_PROTOCOL_DEFINITION",
                vec![
                    "'SHAPE_APPEARANCE_LAYER_MIM'".into(),
                    "'international standard'".into(),
                    "0".into(),
                    "$".into(),
                ],
            );
        }
        Some(idx)
    }

    /// `CreateNAUOSRD` residual (`cxx:380-441`) — SDR + SR for NAUO style context.
    pub fn create_nauosrd(
        &mut self,
        context: Option<usize>,
        transform_item2: Option<usize>,
        pds: Option<usize>,
    ) -> Option<usize> {
        let Some(ti) = transform_item2 else {
            return None;
        };
        let ctx = context.map(|c| format!("#{c}")).unwrap_or_else(|| "$".into());
        let sr = self.push_draft(
            "SHAPE_REPRESENTATION",
            vec!["''".into(), format!("(#{ti})"), ctx],
        );
        // Register PSA style context for PresentationStyleByContext (`cxx:421-433`).
        for &psa in &self.psa {
            if let Some(d) = self.drafts.get_mut(psa.wrapping_sub(1)) {
                if d.type_name == "PRESENTATION_STYLE_BY_CONTEXT" {
                    // Style context select points at SR.
                    if d.args.len() < 2 {
                        d.args.push(format!("#{sr}"));
                    } else {
                        d.args[1] = format!("#{sr}");
                    }
                }
            }
        }
        let pds_arg = pds.map(|p| format!("#{p}")).unwrap_or_else(|| "$".into());
        Some(self.push_draft(
            "SHAPE_DEFINITION_REPRESENTATION",
            vec![pds_arg, format!("#{sr}")],
        ))
    }

    /// `MakeColorPSA` (`cxx:597-711`).
    pub fn make_color_psa(
        &mut self,
        surf_col: Option<ColourRef>,
        curve_col: Option<ColourRef>,
        rendering: &RenderingProperties,
        is_for_nauo: bool,
    ) -> Option<usize> {
        let mut items: Vec<usize> = Vec::new();
        if let Some(sc) = surf_col {
            let fasc = self.push_draft(
                "FILL_AREA_STYLE_COLOUR",
                vec!["''".into(), format!("#{sc}")],
            );
            let fas = self.push_draft(
                "FILL_AREA_STYLE",
                vec!["''".into(), format!("(#{fasc})")],
            );
            let ssfa = self.push_draft(
                "SURFACE_STYLE_FILL_AREA",
                vec![format!("#{fas}")],
            );
            let mut sses = vec![format!("#{ssfa}")];
            if rendering.is_defined() {
                // Rendering props draft residual — COLOUR_RGB surface style rendering.
                let ssr = self.push_draft(
                    "SURFACE_STYLE_RENDERING_WITH_PROPERTIES",
                    vec![
                        ".NORMAL_SHADING.".into(),
                        format!("#{sc}"),
                        "()".into(),
                    ],
                );
                sses.push(format!("#{ssr}"));
            }
            let sss = self.push_draft(
                "SURFACE_SIDE_STYLE",
                vec!["''".into(), format!("({})", sses.join(","))],
            );
            let ssu = self.push_draft(
                "SURFACE_STYLE_USAGE",
                vec![".BOTH.".into(), format!("#{sss}")],
            );
            items.push(ssu);
        }
        if let Some(cc) = curve_col {
            let font = self.push_draft(
                "DRAUGHTING_PRE_DEFINED_CURVE_FONT",
                vec!["'continuous'".into()],
            );
            let cs = self.push_draft(
                "CURVE_STYLE",
                vec![
                    "''".into(),
                    format!("#{font}"),
                    "POSITIVE_LENGTH_MEASURE(0.1)".into(),
                    format!("#{cc}"),
                ],
            );
            items.push(cs);
        }
        if items.is_empty() {
            return None;
        }
        let list = items
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        let ty = if is_for_nauo {
            "PRESENTATION_STYLE_BY_CONTEXT"
        } else {
            "PRESENTATION_STYLE_ASSIGNMENT"
        };
        Some(self.push_draft(ty, vec![format!("({list})")]))
    }

    /// `GetColorPSA` (`cxx:715-731`).
    pub fn get_color_psa(&mut self, col: ColourRef) -> Option<usize> {
        let key = format!("c{col}");
        if let Some(&psa) = self.map_of_styles.get(&key) {
            return Some(psa);
        }
        let psa = self.make_color_psa(Some(col), Some(col), &RenderingProperties::default(), false)?;
        self.map_of_styles.insert(key, psa);
        Some(psa)
    }

    /// `EncodeColor` without maps (`cxx:774-829`).
    pub fn encode_color(&mut self, c: Color) -> ColourRef {
        if let Some(name) = predefined_name(&c) {
            return self.push_draft(
                "DRAUGHTING_PRE_DEFINED_COLOUR",
                vec![format!("'{name}'")],
            );
        }
        self.push_draft(
            "COLOUR_RGB",
            vec![
                "''".into(),
                step_real(c.r as f64),
                step_real(c.g as f64),
                step_real(c.b as f64),
            ],
        )
    }

    /// `EncodeColor` with DPDC / ColRGB caches (`cxx:833-914`).
    pub fn encode_color_cached(&mut self, c: Color) -> ColourRef {
        if let Some(name) = predefined_name(&c) {
            if let Some(&id) = self.dpdc.get(name) {
                return id;
            }
            let id = self.push_draft(
                "DRAUGHTING_PRE_DEFINED_COLOUR",
                vec![format!("'{name}'")],
            );
            self.dpdc.insert(name.to_string(), id);
            return id;
        }
        let key = format!("{},{},{}", c.r, c.g, c.b);
        if let Some(&id) = self.col_rgbs.get(&key) {
            return id;
        }
        let id = self.push_draft(
            "COLOUR_RGB",
            vec![
                "''".into(),
                step_real(c.r as f64),
                step_real(c.g as f64),
                step_real(c.b as f64),
            ],
        );
        self.col_rgbs.insert(key, id);
        id
    }

    fn push_draft(&mut self, type_name: &str, args: Vec<String>) -> usize {
        self.drafts.push(StyleDraft {
            type_name: type_name.to_string(),
            args,
        });
        self.drafts.len()
    }
}

/// `MakeColorPSA(item, SurfCol, null, props, false)` (`cxx:601-660`) plus
/// `AddStyle` (`cxx:290-321`) as STEP text.
///
/// `STYLED_ITEM.styles` must hold `PRESENTATION_STYLE_ASSIGNMENT` selects:
/// `GetColors` (`cxx:735-770`) and `STEPCAFControl_Reader::SetStyle` skip any
/// other type, so a `SURFACE_STYLE_USAGE` placed directly in the set carries no
/// colour. Returns the `STYLED_ITEM` id.
pub fn push_surface_styled_item(
    output: &mut String,
    next_id: &mut usize,
    item: usize,
    colour: (f64, f64, f64),
) -> usize {
    let colour_id = push_entity(output, next_id, format!(
        "COLOUR_RGB('',{},{},{})",
        step_real(colour.0),
        step_real(colour.1),
        step_real(colour.2)
    ));
    let fill_colour = push_entity(
        output,
        next_id,
        format!("FILL_AREA_STYLE_COLOUR('',#{colour_id})"),
    );
    let fill = push_entity(output, next_id, format!("FILL_AREA_STYLE('',(#{fill_colour}))"));
    // `StepVisual_SurfaceStyleFillArea` has a single attribute, the fill area
    // style: `SURFACE_STYLE_FILL_AREA(#fill)` (`ATU01038.step#30605`), no name.
    let fill_area = push_entity(output, next_id, format!("SURFACE_STYLE_FILL_AREA(#{fill})"));
    let side = push_entity(output, next_id, format!("SURFACE_SIDE_STYLE('',(#{fill_area}))"));
    let usage = push_entity(output, next_id, format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
    let psa = push_entity(output, next_id, format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
    push_entity(output, next_id, format!("STYLED_ITEM('color',(#{psa}),#{item})"))
}

/// `MakeColorPSA(item, null, CurveCol, props, false)` (`cxx:663-711`) plus
/// `AddStyle` (`cxx:290-321`) as STEP text. Returns the `STYLED_ITEM` id.
pub fn push_curve_styled_item(
    output: &mut String,
    next_id: &mut usize,
    item: usize,
    colour: (f64, f64, f64),
) -> usize {
    let colour_id = push_entity(output, next_id, format!(
        "COLOUR_RGB('',{},{},{})",
        step_real(colour.0),
        step_real(colour.1),
        step_real(colour.2)
    ));
    let font = push_entity(
        output,
        next_id,
        "DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')".into(),
    );
    let curve = push_entity(
        output,
        next_id,
        format!("CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{colour_id})"),
    );
    let psa = push_entity(output, next_id, format!("PRESENTATION_STYLE_ASSIGNMENT((#{curve}))"));
    push_entity(output, next_id, format!("STYLED_ITEM('color',(#{psa}),#{item})"))
}

fn push_entity(output: &mut String, next_id: &mut usize, body: String) -> usize {
    let id = *next_id;
    *next_id += 1;
    output.push_str(&format!("#{id}={body};\n"));
    id
}

fn predefined_name(c: &Color) -> Option<&'static str> {    let eps = 1.0e-5_f32;
    let near = |a: f32, b: f32| (a - b).abs() <= eps;
    if near(c.r, 0.0) && near(c.g, 1.0) && near(c.b, 0.0) {
        Some("green")
    } else if near(c.r, 1.0) && near(c.g, 0.0) && near(c.b, 0.0) {
        Some("red")
    } else if near(c.r, 0.0) && near(c.g, 0.0) && near(c.b, 1.0) {
        Some("blue")
    } else if near(c.r, 1.0) && near(c.g, 1.0) && near(c.b, 0.0) {
        Some("yellow")
    } else if near(c.r, 1.0) && near(c.g, 0.0) && near(c.b, 1.0) {
        Some("magenta")
    } else if near(c.r, 0.0) && near(c.g, 1.0) && near(c.b, 1.0) {
        Some("cyan")
    } else if near(c.r, 0.0) && near(c.g, 0.0) && near(c.b, 0.0) {
        Some("black")
    } else if near(c.r, 1.0) && near(c.g, 1.0) && near(c.b, 1.0) {
        Some("white")
    } else {
        None
    }
}
