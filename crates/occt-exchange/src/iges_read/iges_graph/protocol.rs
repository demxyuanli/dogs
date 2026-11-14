//! `IGESGraph_Protocol` (`IGESGraph_Protocol.cxx`).
#![allow(dead_code)]

use super::entities::{
    CN_COLOR, CN_DEFINITION_LEVEL, CN_DRAWING_SIZE, CN_DRAWING_UNITS, CN_HIGH_LIGHT,
    CN_INTERCHARACTER_SPACING, CN_LINE_FONT_DEF_PATTERN, CN_LINE_FONT_DEF_TEMPLATE,
    CN_LINE_FONT_PREDEFINED, CN_NOMINAL_SIZE, CN_PICK, CN_TEXT_DISPLAY_TEMPLATE, CN_TEXT_FONT_DEF,
    CN_UNIFORM_RECT_GRID,
};

/// `IGESGraph_Protocol::NbResources` — resource is IGESBasic (`cxx:39-47`).
pub fn nb_resources() -> i32 {
    1
}

/// Resource protocol is IGESBasic. Returns a tag only.
pub fn resource_protocol_name() -> &'static str {
    "IGESBasic"
}

/// `IGESGraph_Protocol::TypeNumber` (`cxx:50-108`).
pub fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESGraph_Color" => CN_COLOR,
        "IGESGraph_DefinitionLevel" => CN_DEFINITION_LEVEL,
        "IGESGraph_DrawingSize" => CN_DRAWING_SIZE,
        "IGESGraph_DrawingUnits" => CN_DRAWING_UNITS,
        "IGESGraph_HighLight" => CN_HIGH_LIGHT,
        "IGESGraph_IntercharacterSpacing" => CN_INTERCHARACTER_SPACING,
        "IGESGraph_LineFontDefPattern" => CN_LINE_FONT_DEF_PATTERN,
        "IGESGraph_LineFontPredefined" => CN_LINE_FONT_PREDEFINED,
        "IGESGraph_LineFontDefTemplate" => CN_LINE_FONT_DEF_TEMPLATE,
        "IGESGraph_NominalSize" => CN_NOMINAL_SIZE,
        "IGESGraph_Pick" => CN_PICK,
        "IGESGraph_TextDisplayTemplate" => CN_TEXT_DISPLAY_TEMPLATE,
        "IGESGraph_TextFontDef" => CN_TEXT_FONT_DEF,
        "IGESGraph_UniformRectGrid" => CN_UNIFORM_RECT_GRID,
        _ => 0,
    }
}
