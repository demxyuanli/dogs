//! `IGESAppli_Protocol` (`IGESAppli_Protocol.cxx`).
#![allow(dead_code)]

use super::entities::{
    CN_DRILLED_HOLE, CN_ELEMENT_RESULTS, CN_FINITE_ELEMENT, CN_FLOW, CN_FLOW_LINE_SPEC,
    CN_LEVEL_FUNCTION, CN_LEVEL_TO_PWB_LAYER_MAP, CN_LINE_WIDENING, CN_NODAL_CONSTRAINT,
    CN_NODAL_DISPL_AND_ROT, CN_NODAL_RESULTS, CN_NODE, CN_PART_NUMBER, CN_PIN_NUMBER,
    CN_PIPING_FLOW, CN_PWB_ARTWORK_STACKUP, CN_PWB_DRILLED_HOLE, CN_REFERENCE_DESIGNATOR,
    CN_REGION_RESTRICTION,
};

/// `IGESAppli_Protocol::NbResources` — resources are IGESDefs + IGESDraw (`cxx:46-63`).
pub fn nb_resources() -> i32 {
    2
}

/// Resource protocol tags (`cxx:51-62`).
pub fn resource_protocol_name(num: i32) -> &'static str {
    match num {
        1 => "IGESDefs",
        2 => "IGESDraw",
        _ => "",
    }
}

/// `IGESAppli_Protocol::TypeNumber` (`cxx:65-143`).
pub fn type_number(type_name: &str) -> i32 {
    match type_name {
        "IGESAppli_DrilledHole" => CN_DRILLED_HOLE,
        "IGESAppli_ElementResults" => CN_ELEMENT_RESULTS,
        "IGESAppli_FiniteElement" => CN_FINITE_ELEMENT,
        "IGESAppli_Flow" => CN_FLOW,
        "IGESAppli_FlowLineSpec" => CN_FLOW_LINE_SPEC,
        "IGESAppli_LevelFunction" => CN_LEVEL_FUNCTION,
        "IGESAppli_LevelToPWBLayerMap" => CN_LEVEL_TO_PWB_LAYER_MAP,
        "IGESAppli_LineWidening" => CN_LINE_WIDENING,
        "IGESAppli_NodalConstraint" => CN_NODAL_CONSTRAINT,
        "IGESAppli_NodalDisplAndRot" => CN_NODAL_DISPL_AND_ROT,
        "IGESAppli_NodalResults" => CN_NODAL_RESULTS,
        "IGESAppli_Node" => CN_NODE,
        "IGESAppli_PWBArtworkStackup" => CN_PWB_ARTWORK_STACKUP,
        "IGESAppli_PWBDrilledHole" => CN_PWB_DRILLED_HOLE,
        "IGESAppli_PartNumber" => CN_PART_NUMBER,
        "IGESAppli_PinNumber" => CN_PIN_NUMBER,
        "IGESAppli_PipingFlow" => CN_PIPING_FLOW,
        "IGESAppli_ReferenceDesignator" => CN_REFERENCE_DESIGNATOR,
        "IGESAppli_RegionRestriction" => CN_REGION_RESTRICTION,
        _ => 0,
    }
}
