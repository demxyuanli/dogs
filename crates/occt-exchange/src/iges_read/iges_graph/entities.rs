//! IGESGraph entity records. Field layout mirrors each class `Init`.

#![allow(dead_code)]

/// Protocol case numbers (`IGESGraph_Protocol::TypeNumber`).
pub const CN_COLOR: i32 = 1;
pub const CN_DEFINITION_LEVEL: i32 = 2;
pub const CN_DRAWING_SIZE: i32 = 3;
pub const CN_DRAWING_UNITS: i32 = 4;
pub const CN_HIGH_LIGHT: i32 = 5;
pub const CN_INTERCHARACTER_SPACING: i32 = 6;
pub const CN_LINE_FONT_DEF_PATTERN: i32 = 7;
pub const CN_LINE_FONT_PREDEFINED: i32 = 8;
pub const CN_LINE_FONT_DEF_TEMPLATE: i32 = 9;
pub const CN_NOMINAL_SIZE: i32 = 10;
pub const CN_PICK: i32 = 11;
pub const CN_TEXT_DISPLAY_TEMPLATE: i32 = 12;
pub const CN_TEXT_FONT_DEF: i32 = 13;
pub const CN_UNIFORM_RECT_GRID: i32 = 14;

#[derive(Clone, Debug)]
pub enum GraphEntity {
    Color(Color),
    DefinitionLevel(DefinitionLevel),
    DrawingSize(DrawingSize),
    DrawingUnits(DrawingUnits),
    HighLight(HighLight),
    IntercharacterSpacing(IntercharacterSpacing),
    LineFontDefPattern(LineFontDefPattern),
    LineFontPredefined(LineFontPredefined),
    LineFontDefTemplate(LineFontDefTemplate),
    NominalSize(NominalSize),
    Pick(Pick),
    TextDisplayTemplate(TextDisplayTemplate),
    TextFontDef(TextFontDef),
    UniformRectGrid(UniformRectGrid),
}

impl GraphEntity {
    pub fn case_number(&self) -> i32 {
        match self {
            Self::Color(_) => CN_COLOR,
            Self::DefinitionLevel(_) => CN_DEFINITION_LEVEL,
            Self::DrawingSize(_) => CN_DRAWING_SIZE,
            Self::DrawingUnits(_) => CN_DRAWING_UNITS,
            Self::HighLight(_) => CN_HIGH_LIGHT,
            Self::IntercharacterSpacing(_) => CN_INTERCHARACTER_SPACING,
            Self::LineFontDefPattern(_) => CN_LINE_FONT_DEF_PATTERN,
            Self::LineFontPredefined(_) => CN_LINE_FONT_PREDEFINED,
            Self::LineFontDefTemplate(_) => CN_LINE_FONT_DEF_TEMPLATE,
            Self::NominalSize(_) => CN_NOMINAL_SIZE,
            Self::Pick(_) => CN_PICK,
            Self::TextDisplayTemplate(_) => CN_TEXT_DISPLAY_TEMPLATE,
            Self::TextFontDef(_) => CN_TEXT_FONT_DEF,
            Self::UniformRectGrid(_) => CN_UNIFORM_RECT_GRID,
        }
    }
}

/// Type 314 form 0.
#[derive(Clone, Debug)]
pub struct Color {
    pub red: f64,
    pub green: f64,
    pub blue: f64,
    pub color_name: Option<String>,
}

/// Type 406 form 1.
#[derive(Clone, Debug)]
pub struct DefinitionLevel {
    pub level_numbers: Vec<i32>,
}

/// Type 406 form 16.
#[derive(Clone, Debug)]
pub struct DrawingSize {
    pub nb_property_values: i32,
    pub x_size: f64,
    pub y_size: f64,
}

/// Type 406 form 17.
#[derive(Clone, Debug)]
pub struct DrawingUnits {
    pub nb_property_values: i32,
    pub flag: i32,
    pub unit: String,
}

/// Type 406 form 20.
#[derive(Clone, Debug)]
pub struct HighLight {
    pub nb_property_values: i32,
    pub high_light_status: i32,
}

/// Type 406 form 18.
#[derive(Clone, Debug)]
pub struct IntercharacterSpacing {
    pub nb_property_values: i32,
    pub i_space: f64,
}

/// Type 304 form 2.
#[derive(Clone, Debug)]
pub struct LineFontDefPattern {
    pub segment_lengths: Vec<f64>,
    pub display_pattern: String,
}

/// Type 406 form 19.
#[derive(Clone, Debug)]
pub struct LineFontPredefined {
    pub nb_property_values: i32,
    pub line_font_pattern_code: i32,
}

/// Type 304 form 1.
#[derive(Clone, Debug)]
pub struct LineFontDefTemplate {
    pub orientation: i32,
    pub template_entity: Option<usize>,
    pub distance: f64,
    pub scale: f64,
}

/// Type 406 form 13.
#[derive(Clone, Debug)]
pub struct NominalSize {
    pub nb_property_values: i32,
    pub nominal_size_value: f64,
    pub nominal_size_name: String,
    pub standard_name: Option<String>,
}

/// Type 406 form 21.
#[derive(Clone, Debug)]
pub struct Pick {
    pub nb_property_values: i32,
    pub pick_status: i32,
}

/// Type 312.
#[derive(Clone, Debug)]
pub struct TextDisplayTemplate {
    pub box_width: f64,
    pub box_height: f64,
    pub font_code: i32,
    pub font_entity: Option<usize>,
    pub slant_angle: f64,
    pub rotation_angle: f64,
    pub mirror_flag: i32,
    pub rotate_flag: i32,
    pub corner: [f64; 3],
}

/// One character stroke set inside Type 310.
#[derive(Clone, Debug)]
pub struct TextFontChar {
    pub ascii_code: i32,
    pub next_char_x: i32,
    pub next_char_y: i32,
    pub pen_flags: Vec<i32>,
    pub move_pen_x: Vec<i32>,
    pub move_pen_y: Vec<i32>,
}

/// Type 310.
#[derive(Clone, Debug)]
pub struct TextFontDef {
    pub font_code: i32,
    pub font_name: String,
    pub superseded_font: i32,
    pub superseded_entity: Option<usize>,
    pub scale: i32,
    pub characters: Vec<TextFontChar>,
}

/// Type 406 form 22.
#[derive(Clone, Debug)]
pub struct UniformRectGrid {
    pub nb_property_values: i32,
    pub finite: i32,
    pub line: i32,
    pub weighted: i32,
    pub grid_point: [f64; 2],
    pub grid_spacing: [f64; 2],
    pub nb_points_x: i32,
    pub nb_points_y: i32,
}
