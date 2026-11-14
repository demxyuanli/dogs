//! `IGESDraw_Protocol` (`IGESDraw_Protocol.cxx`).
#![allow(dead_code)]

use super::entities::{
    CN_CIRC_ARRAY_SUBFIGURE, CN_CONNECT_POINT, CN_DRAWING, CN_DRAWING_WITH_ROTATION,
    CN_LABEL_DISPLAY, CN_NETWORK_SUBFIGURE, CN_NETWORK_SUBFIGURE_DEF, CN_PERSPECTIVE_VIEW,
    CN_PLANAR, CN_RECT_ARRAY_SUBFIGURE, CN_SEGMENTED_VIEWS_VISIBLE, CN_VIEW, CN_VIEWS_VISIBLE,
    CN_VIEWS_VISIBLE_WITH_ATTR,
};

/// `IGESDraw_Protocol::NbResources` — resource is IGESDimen (`cxx:38-47`).
pub fn nb_resources() -> i32 {
    1
}

/// Resource protocol is IGESDimen (Part A). Returns a tag only.
pub fn resource_protocol_name() -> &'static str {
    "IGESDimen"
}

/// `IGESDraw_Protocol::TypeNumber` (`cxx:49-108`).
pub fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESDraw_CircArraySubfigure" => CN_CIRC_ARRAY_SUBFIGURE,
        "IGESDraw_ConnectPoint" => CN_CONNECT_POINT,
        "IGESDraw_Drawing" => CN_DRAWING,
        "IGESDraw_DrawingWithRotation" => CN_DRAWING_WITH_ROTATION,
        "IGESDraw_LabelDisplay" => CN_LABEL_DISPLAY,
        "IGESDraw_NetworkSubfigure" => CN_NETWORK_SUBFIGURE,
        "IGESDraw_NetworkSubfigureDef" => CN_NETWORK_SUBFIGURE_DEF,
        "IGESDraw_PerspectiveView" => CN_PERSPECTIVE_VIEW,
        "IGESDraw_Planar" => CN_PLANAR,
        "IGESDraw_RectArraySubfigure" => CN_RECT_ARRAY_SUBFIGURE,
        "IGESDraw_SegmentedViewsVisible" => CN_SEGMENTED_VIEWS_VISIBLE,
        "IGESDraw_View" => CN_VIEW,
        "IGESDraw_ViewsVisible" => CN_VIEWS_VISIBLE,
        "IGESDraw_ViewsVisibleWithAttr" => CN_VIEWS_VISIBLE_WITH_ATTR,
        _ => 0,
    }
}
