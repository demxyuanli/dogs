//! IGESDraw entity records. Field layout mirrors each class `Init`.

#![allow(dead_code)]

/// Protocol case numbers (`IGESDraw_Protocol::TypeNumber`).
pub const CN_CIRC_ARRAY_SUBFIGURE: i32 = 1;
pub const CN_CONNECT_POINT: i32 = 2;
pub const CN_DRAWING: i32 = 3;
pub const CN_DRAWING_WITH_ROTATION: i32 = 4;
pub const CN_LABEL_DISPLAY: i32 = 5;
pub const CN_NETWORK_SUBFIGURE: i32 = 6;
pub const CN_NETWORK_SUBFIGURE_DEF: i32 = 7;
pub const CN_PERSPECTIVE_VIEW: i32 = 8;
pub const CN_PLANAR: i32 = 9;
pub const CN_RECT_ARRAY_SUBFIGURE: i32 = 10;
pub const CN_SEGMENTED_VIEWS_VISIBLE: i32 = 11;
pub const CN_VIEW: i32 = 12;
pub const CN_VIEWS_VISIBLE: i32 = 13;
pub const CN_VIEWS_VISIBLE_WITH_ATTR: i32 = 14;

#[derive(Clone, Debug)]
pub enum DrawEntity {
    CircArraySubfigure(CircArraySubfigure),
    ConnectPoint(ConnectPoint),
    Drawing(Drawing),
    DrawingWithRotation(DrawingWithRotation),
    LabelDisplay(LabelDisplay),
    NetworkSubfigure(NetworkSubfigure),
    NetworkSubfigureDef(NetworkSubfigureDef),
    PerspectiveView(PerspectiveView),
    Planar(Planar),
    RectArraySubfigure(RectArraySubfigure),
    SegmentedViewsVisible(SegmentedViewsVisible),
    View(View),
    ViewsVisible(ViewsVisible),
    ViewsVisibleWithAttr(ViewsVisibleWithAttr),
}

impl DrawEntity {
    pub fn case_number(&self) -> i32 {
        match self {
            Self::CircArraySubfigure(_) => CN_CIRC_ARRAY_SUBFIGURE,
            Self::ConnectPoint(_) => CN_CONNECT_POINT,
            Self::Drawing(_) => CN_DRAWING,
            Self::DrawingWithRotation(_) => CN_DRAWING_WITH_ROTATION,
            Self::LabelDisplay(_) => CN_LABEL_DISPLAY,
            Self::NetworkSubfigure(_) => CN_NETWORK_SUBFIGURE,
            Self::NetworkSubfigureDef(_) => CN_NETWORK_SUBFIGURE_DEF,
            Self::PerspectiveView(_) => CN_PERSPECTIVE_VIEW,
            Self::Planar(_) => CN_PLANAR,
            Self::RectArraySubfigure(_) => CN_RECT_ARRAY_SUBFIGURE,
            Self::SegmentedViewsVisible(_) => CN_SEGMENTED_VIEWS_VISIBLE,
            Self::View(_) => CN_VIEW,
            Self::ViewsVisible(_) => CN_VIEWS_VISIBLE,
            Self::ViewsVisibleWithAttr(_) => CN_VIEWS_VISIBLE_WITH_ATTR,
        }
    }
}

/// Type 414 form 0.
#[derive(Clone, Debug)]
pub struct CircArraySubfigure {
    pub base: Option<usize>,
    pub nb_locations: i32,
    pub center: [f64; 3],
    pub radius: f64,
    pub start_angle: f64,
    pub delta_angle: f64,
    pub do_dont_flag: bool,
    pub positions: Vec<i32>,
}

/// Type 132 form 0.
#[derive(Clone, Debug)]
pub struct ConnectPoint {
    pub point: [f64; 3],
    pub display_symbol: Option<usize>,
    pub type_flag: i32,
    pub function_flag: i32,
    pub function_identifier: String,
    pub identifier_template: Option<usize>,
    pub function_name: String,
    pub function_template: Option<usize>,
    pub point_identifier: i32,
    pub function_code: i32,
    pub swap_flag: bool,
    pub owner_subfigure: Option<usize>,
}

/// Type 404 form 0.
#[derive(Clone, Debug)]
pub struct Drawing {
    pub views: Vec<Option<usize>>,
    pub view_origins: Vec<[f64; 2]>,
    pub annotations: Vec<Option<usize>>,
}

/// Type 404 form 1.
#[derive(Clone, Debug)]
pub struct DrawingWithRotation {
    pub views: Vec<Option<usize>>,
    pub view_origins: Vec<[f64; 2]>,
    pub orientation_angles: Vec<f64>,
    pub annotations: Vec<Option<usize>>,
}

/// Type 402 form 5. Leader arrows are IGESDimen pointers (Part A).
#[derive(Clone, Debug)]
pub struct LabelDisplay {
    pub views: Vec<Option<usize>>,
    pub text_locations: Vec<[f64; 3]>,
    pub leaders: Vec<Option<usize>>,
    pub label_levels: Vec<i32>,
    pub displayed: Vec<Option<usize>>,
}

/// Type 420 form 0.
#[derive(Clone, Debug)]
pub struct NetworkSubfigure {
    pub definition: Option<usize>,
    pub translation: [f64; 3],
    pub scale_factor: [f64; 3],
    pub type_flag: i32,
    pub designator: String,
    pub designator_template: Option<usize>,
    pub connect_points: Vec<Option<usize>>,
}

/// Type 320 form 0.
#[derive(Clone, Debug)]
pub struct NetworkSubfigureDef {
    pub depth: i32,
    pub name: String,
    pub entities: Vec<Option<usize>>,
    pub type_flag: i32,
    pub designator: String,
    pub designator_template: Option<usize>,
    pub connect_points: Vec<Option<usize>>,
}

/// Type 410 form 1.
#[derive(Clone, Debug)]
pub struct PerspectiveView {
    pub view_number: i32,
    pub scale_factor: f64,
    pub view_normal: [f64; 3],
    pub view_reference: [f64; 3],
    pub center_of_projection: [f64; 3],
    pub view_up: [f64; 3],
    pub view_plane_distance: f64,
    pub top_left: [f64; 2],
    pub bottom_right: [f64; 2],
    pub depth_clip: i32,
    pub back_plane_distance: f64,
    pub front_plane_distance: f64,
}

/// Type 402 form 16.
#[derive(Clone, Debug)]
pub struct Planar {
    pub nb_matrices: i32,
    pub transform_matrix: Option<usize>,
    pub entities: Vec<Option<usize>>,
}

/// Type 412 form 0.
#[derive(Clone, Debug)]
pub struct RectArraySubfigure {
    pub base: Option<usize>,
    pub scale_factor: f64,
    pub lower_left: [f64; 3],
    pub nb_columns: i32,
    pub nb_rows: i32,
    pub column_separation: f64,
    pub row_separation: f64,
    pub rotation_angle: f64,
    pub do_dont_flag: bool,
    pub positions: Vec<i32>,
}

/// Type 402 form 19.
#[derive(Clone, Debug)]
pub struct SegmentedViewsVisible {
    pub views: Vec<Option<usize>>,
    pub breakpoint_parameters: Vec<f64>,
    pub display_flags: Vec<i32>,
    pub color_values: Vec<i32>,
    pub color_definitions: Vec<Option<usize>>,
    pub line_font_values: Vec<i32>,
    pub line_font_definitions: Vec<Option<usize>>,
    pub line_weights: Vec<i32>,
}

/// Type 410 form 0.
#[derive(Clone, Debug)]
pub struct View {
    pub view_number: i32,
    pub scale_factor: f64,
    pub left_plane: Option<usize>,
    pub top_plane: Option<usize>,
    pub right_plane: Option<usize>,
    pub bottom_plane: Option<usize>,
    pub back_plane: Option<usize>,
    pub front_plane: Option<usize>,
}

/// Type 402 form 3. Displayed entities are Implied (not OwnShared).
#[derive(Clone, Debug)]
pub struct ViewsVisible {
    pub views: Vec<Option<usize>>,
    pub displayed: Vec<Option<usize>>,
}

/// Type 402 form 4.
#[derive(Clone, Debug)]
pub struct ViewsVisibleWithAttr {
    pub views: Vec<Option<usize>>,
    pub line_fonts: Vec<i32>,
    pub line_definitions: Vec<Option<usize>>,
    pub color_values: Vec<i32>,
    pub color_definitions: Vec<Option<usize>>,
    pub line_weights: Vec<i32>,
    pub displayed: Vec<Option<usize>>,
}
