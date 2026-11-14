//! IGESAppli entity records. Field layout mirrors each class `Init`.

#![allow(dead_code)]

/// Protocol case numbers (`IGESAppli_Protocol::TypeNumber`).
pub const CN_DRILLED_HOLE: i32 = 1;
pub const CN_ELEMENT_RESULTS: i32 = 2;
pub const CN_FINITE_ELEMENT: i32 = 3;
pub const CN_FLOW: i32 = 4;
pub const CN_FLOW_LINE_SPEC: i32 = 5;
pub const CN_LEVEL_FUNCTION: i32 = 6;
pub const CN_LEVEL_TO_PWB_LAYER_MAP: i32 = 7;
pub const CN_LINE_WIDENING: i32 = 8;
pub const CN_NODAL_CONSTRAINT: i32 = 9;
pub const CN_NODAL_DISPL_AND_ROT: i32 = 10;
pub const CN_NODAL_RESULTS: i32 = 11;
pub const CN_NODE: i32 = 12;
pub const CN_PWB_ARTWORK_STACKUP: i32 = 13;
pub const CN_PWB_DRILLED_HOLE: i32 = 14;
pub const CN_PART_NUMBER: i32 = 15;
pub const CN_PIN_NUMBER: i32 = 16;
pub const CN_PIPING_FLOW: i32 = 17;
pub const CN_REFERENCE_DESIGNATOR: i32 = 18;
pub const CN_REGION_RESTRICTION: i32 = 19;

#[derive(Clone, Debug)]
pub enum AppliEntity {
    DrilledHole(DrilledHole),
    ElementResults(ElementResults),
    FiniteElement(FiniteElement),
    Flow(Flow),
    FlowLineSpec(FlowLineSpec),
    LevelFunction(LevelFunction),
    LevelToPwbLayerMap(LevelToPwbLayerMap),
    LineWidening(LineWidening),
    NodalConstraint(NodalConstraint),
    NodalDisplAndRot(NodalDisplAndRot),
    NodalResults(NodalResults),
    Node(Node),
    PwbArtworkStackup(PwbArtworkStackup),
    PwbDrilledHole(PwbDrilledHole),
    PartNumber(PartNumber),
    PinNumber(PinNumber),
    PipingFlow(PipingFlow),
    ReferenceDesignator(ReferenceDesignator),
    RegionRestriction(RegionRestriction),
}

impl AppliEntity {
    pub fn case_number(&self) -> i32 {
        match self {
            Self::DrilledHole(_) => CN_DRILLED_HOLE,
            Self::ElementResults(_) => CN_ELEMENT_RESULTS,
            Self::FiniteElement(_) => CN_FINITE_ELEMENT,
            Self::Flow(_) => CN_FLOW,
            Self::FlowLineSpec(_) => CN_FLOW_LINE_SPEC,
            Self::LevelFunction(_) => CN_LEVEL_FUNCTION,
            Self::LevelToPwbLayerMap(_) => CN_LEVEL_TO_PWB_LAYER_MAP,
            Self::LineWidening(_) => CN_LINE_WIDENING,
            Self::NodalConstraint(_) => CN_NODAL_CONSTRAINT,
            Self::NodalDisplAndRot(_) => CN_NODAL_DISPL_AND_ROT,
            Self::NodalResults(_) => CN_NODAL_RESULTS,
            Self::Node(_) => CN_NODE,
            Self::PwbArtworkStackup(_) => CN_PWB_ARTWORK_STACKUP,
            Self::PwbDrilledHole(_) => CN_PWB_DRILLED_HOLE,
            Self::PartNumber(_) => CN_PART_NUMBER,
            Self::PinNumber(_) => CN_PIN_NUMBER,
            Self::PipingFlow(_) => CN_PIPING_FLOW,
            Self::ReferenceDesignator(_) => CN_REFERENCE_DESIGNATOR,
            Self::RegionRestriction(_) => CN_REGION_RESTRICTION,
        }
    }
}

/// Type 406 form 6.
#[derive(Clone, Debug)]
pub struct DrilledHole {
    pub nb_property_values: i32,
    pub drill_dia_size: f64,
    pub finish_dia_size: f64,
    pub plating_flag: i32,
    pub nb_lower_layer: i32,
    pub nb_higher_layer: i32,
}

/// One finite-element result block inside type 148.
#[derive(Clone, Debug)]
pub struct ElementResultItem {
    pub element_identifier: i32,
    pub element: Option<usize>,
    pub topology_type: i32,
    pub nb_layers: i32,
    pub data_layer_flag: i32,
    pub result_data_locs: Vec<i32>,
    pub result_data: Vec<f64>,
}

/// Type 148 form 0..34.
#[derive(Clone, Debug)]
pub struct ElementResults {
    pub note: Option<usize>,
    pub subcase_number: i32,
    pub time: f64,
    pub nb_result_values: i32,
    pub result_report_flag: i32,
    pub elements: Vec<ElementResultItem>,
}

/// Type 136 form 0..14.
#[derive(Clone, Debug)]
pub struct FiniteElement {
    pub topology: i32,
    pub nodes: Vec<Option<usize>>,
    pub name: String,
}

/// Type 402 form 18.
#[derive(Clone, Debug)]
pub struct Flow {
    pub nb_context_flags: i32,
    pub type_of_flow: i32,
    pub function_flag: i32,
    pub flow_assocs: Vec<Option<usize>>,
    pub connect_points: Vec<Option<usize>>,
    pub joins: Vec<Option<usize>>,
    pub flow_names: Vec<String>,
    pub text_display_templates: Vec<Option<usize>>,
    pub cont_flow_assocs: Vec<Option<usize>>,
}

/// Type 406 form 14.
#[derive(Clone, Debug)]
pub struct FlowLineSpec {
    pub name_and_modifiers: Vec<String>,
}

/// Type 406 form 3.
#[derive(Clone, Debug)]
pub struct LevelFunction {
    pub nb_property_values: i32,
    pub func_descrip_code: i32,
    pub func_descrip: String,
}

/// One definition row of type 406 form 24.
#[derive(Clone, Debug)]
pub struct LevelToPwbLayerDef {
    pub exchange_file_level_number: i32,
    pub native_level: String,
    pub physical_layer_number: i32,
    pub exchange_file_level_ident: String,
}

/// Type 406 form 24.
#[derive(Clone, Debug)]
pub struct LevelToPwbLayerMap {
    pub nb_property_values: i32,
    pub definitions: Vec<LevelToPwbLayerDef>,
}

/// Type 406 form 5.
#[derive(Clone, Debug)]
pub struct LineWidening {
    pub nb_property_values: i32,
    pub width: f64,
    pub cornering_code: i32,
    pub extension_flag: i32,
    pub justification_flag: i32,
    pub extension_value: f64,
}

/// Type 418 form 0.
#[derive(Clone, Debug)]
pub struct NodalConstraint {
    pub constraint_type: i32,
    pub node: Option<usize>,
    pub tabular_data: Vec<Option<usize>>,
}

/// Per-node translation/rotation samples for type 138.
#[derive(Clone, Debug)]
pub struct NodalDisplNode {
    pub node_identifier: i32,
    pub node: Option<usize>,
    pub translations: Vec<[f64; 3]>,
    pub rotations: Vec<[f64; 3]>,
}

/// Type 138 form 0.
#[derive(Clone, Debug)]
pub struct NodalDisplAndRot {
    pub notes: Vec<Option<usize>>,
    pub nodes: Vec<NodalDisplNode>,
}

/// Type 146 form 0..34.
#[derive(Clone, Debug)]
pub struct NodalResults {
    pub note: Option<usize>,
    pub subcase_number: i32,
    pub time: f64,
    pub node_identifiers: Vec<i32>,
    pub nodes: Vec<Option<usize>>,
    /// Row-major `nb_nodes * nb_values`.
    pub data: Vec<f64>,
    pub nb_values: i32,
}

/// Type 134 form 0.
#[derive(Clone, Debug)]
pub struct Node {
    pub coordinates: [f64; 3],
    pub system: Option<usize>,
}

/// Type 406 form 25.
#[derive(Clone, Debug)]
pub struct PwbArtworkStackup {
    pub nb_property_values: i32,
    pub artwork_stackup_ident: String,
    pub level_numbers: Vec<i32>,
}

/// Type 406 form 26.
#[derive(Clone, Debug)]
pub struct PwbDrilledHole {
    pub nb_property_values: i32,
    pub drill_diameter: f64,
    pub finish_diameter: f64,
    pub function_code: i32,
}

/// Type 406 form 9.
#[derive(Clone, Debug)]
pub struct PartNumber {
    pub nb_property_values: i32,
    pub generic_number: String,
    pub military_number: String,
    pub vendor_number: String,
    pub internal_number: String,
}

/// Type 406 form 8.
#[derive(Clone, Debug)]
pub struct PinNumber {
    pub nb_property_values: i32,
    pub pin_number: String,
}

/// Type 402 form 20.
#[derive(Clone, Debug)]
pub struct PipingFlow {
    pub nb_context_flags: i32,
    pub type_of_flow: i32,
    pub flow_assocs: Vec<Option<usize>>,
    pub connect_points: Vec<Option<usize>>,
    pub joins: Vec<Option<usize>>,
    pub flow_names: Vec<String>,
    pub text_display_templates: Vec<Option<usize>>,
    pub cont_flow_assocs: Vec<Option<usize>>,
}

/// Type 406 form 7.
#[derive(Clone, Debug)]
pub struct ReferenceDesignator {
    pub nb_property_values: i32,
    pub reference_designator: String,
}

/// Type 406 form 2.
#[derive(Clone, Debug)]
pub struct RegionRestriction {
    pub nb_property_values: i32,
    pub elect_vias_restrict: i32,
    pub elect_comp_restrict: i32,
    pub elect_ckt_restrict: i32,
}
