//! `IGESAppli_Tool*` — ReadOwnParams / WriteOwnParams / OwnShared / OwnDump.
//!
//! Write/Dump are ported for module fidelity; the current IGES writer does
//! not yet emit Appli entities.
#![allow(dead_code)]

mod fea;
mod flow;
mod properties;

pub use fea::*;
pub use flow::*;
pub use properties::*;

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::AppliEntity;

/// Dispatch `ReadOwnParams` by protocol case number
/// (`IGESAppli_ReadWriteModule::ReadOwnParams`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    match cn {
        1 => read_drilled_hole(pr),
        2 => read_element_results(pr),
        3 => read_finite_element(pr),
        4 => read_flow(pr),
        5 => read_flow_line_spec(pr),
        6 => read_level_function(pr),
        7 => read_level_to_pwb_layer_map(pr),
        8 => read_line_widening(pr),
        9 => read_nodal_constraint(pr),
        10 => read_nodal_displ_and_rot(pr),
        11 => read_nodal_results(pr),
        12 => read_node(pr),
        13 => read_pwb_artwork_stackup(pr),
        14 => read_pwb_drilled_hole(pr),
        15 => read_part_number(pr),
        16 => read_pin_number(pr),
        17 => read_piping_flow(pr),
        18 => read_reference_designator(pr),
        19 => read_region_restriction(pr),
        _ => Err(format!("IGESAppli unknown case number {cn}")),
    }
}

/// `OwnShared` pointer list for shared-graph marking.
pub fn own_shared(ent: &AppliEntity) -> Vec<usize> {
    match ent {
        AppliEntity::DrilledHole(e) => own_shared_drilled_hole(e),
        AppliEntity::ElementResults(e) => own_shared_element_results(e),
        AppliEntity::FiniteElement(e) => own_shared_finite_element(e),
        AppliEntity::Flow(e) => own_shared_flow(e),
        AppliEntity::FlowLineSpec(e) => own_shared_flow_line_spec(e),
        AppliEntity::LevelFunction(e) => own_shared_level_function(e),
        AppliEntity::LevelToPwbLayerMap(e) => own_shared_level_to_pwb_layer_map(e),
        AppliEntity::LineWidening(e) => own_shared_line_widening(e),
        AppliEntity::NodalConstraint(e) => own_shared_nodal_constraint(e),
        AppliEntity::NodalDisplAndRot(e) => own_shared_nodal_displ_and_rot(e),
        AppliEntity::NodalResults(e) => own_shared_nodal_results(e),
        AppliEntity::Node(e) => own_shared_node(e),
        AppliEntity::PwbArtworkStackup(e) => own_shared_pwb_artwork_stackup(e),
        AppliEntity::PwbDrilledHole(e) => own_shared_pwb_drilled_hole(e),
        AppliEntity::PartNumber(e) => own_shared_part_number(e),
        AppliEntity::PinNumber(e) => own_shared_pin_number(e),
        AppliEntity::PipingFlow(e) => own_shared_piping_flow(e),
        AppliEntity::ReferenceDesignator(e) => own_shared_reference_designator(e),
        AppliEntity::RegionRestriction(e) => own_shared_region_restriction(e),
    }
}

pub fn write_own_params(ent: &AppliEntity) -> (String, Vec<usize>) {
    match ent {
        AppliEntity::DrilledHole(e) => write_drilled_hole(e),
        AppliEntity::ElementResults(e) => write_element_results(e),
        AppliEntity::FiniteElement(e) => write_finite_element(e),
        AppliEntity::Flow(e) => write_flow(e),
        AppliEntity::FlowLineSpec(e) => write_flow_line_spec(e),
        AppliEntity::LevelFunction(e) => write_level_function(e),
        AppliEntity::LevelToPwbLayerMap(e) => write_level_to_pwb_layer_map(e),
        AppliEntity::LineWidening(e) => write_line_widening(e),
        AppliEntity::NodalConstraint(e) => write_nodal_constraint(e),
        AppliEntity::NodalDisplAndRot(e) => write_nodal_displ_and_rot(e),
        AppliEntity::NodalResults(e) => write_nodal_results(e),
        AppliEntity::Node(e) => write_node(e),
        AppliEntity::PwbArtworkStackup(e) => write_pwb_artwork_stackup(e),
        AppliEntity::PwbDrilledHole(e) => write_pwb_drilled_hole(e),
        AppliEntity::PartNumber(e) => write_part_number(e),
        AppliEntity::PinNumber(e) => write_pin_number(e),
        AppliEntity::PipingFlow(e) => write_piping_flow(e),
        AppliEntity::ReferenceDesignator(e) => write_reference_designator(e),
        AppliEntity::RegionRestriction(e) => write_region_restriction(e),
    }
}

pub fn own_dump(ent: &AppliEntity) -> String {
    match ent {
        AppliEntity::DrilledHole(e) => format!(
            "IGESAppli_DrilledHole drill={} finish={}",
            e.drill_dia_size, e.finish_dia_size
        ),
        AppliEntity::ElementResults(e) => {
            format!("IGESAppli_ElementResults elements={}", e.elements.len())
        }
        AppliEntity::FiniteElement(e) => {
            format!("IGESAppli_FiniteElement topology={} name={}", e.topology, e.name)
        }
        AppliEntity::Flow(e) => format!(
            "IGESAppli_Flow type={} function={}",
            e.type_of_flow, e.function_flag
        ),
        AppliEntity::FlowLineSpec(e) => {
            format!("IGESAppli_FlowLineSpec props={}", e.name_and_modifiers.len())
        }
        AppliEntity::LevelFunction(e) => {
            format!("IGESAppli_LevelFunction code={}", e.func_descrip_code)
        }
        AppliEntity::LevelToPwbLayerMap(e) => {
            format!("IGESAppli_LevelToPWBLayerMap defs={}", e.definitions.len())
        }
        AppliEntity::LineWidening(e) => format!("IGESAppli_LineWidening width={}", e.width),
        AppliEntity::NodalConstraint(e) => {
            format!("IGESAppli_NodalConstraint type={}", e.constraint_type)
        }
        AppliEntity::NodalDisplAndRot(e) => format!(
            "IGESAppli_NodalDisplAndRot cases={} nodes={}",
            e.notes.len(),
            e.nodes.len()
        ),
        AppliEntity::NodalResults(e) => {
            format!("IGESAppli_NodalResults nodes={}", e.nodes.len())
        }
        AppliEntity::Node(e) => format!(
            "IGESAppli_Node coords=({}, {}, {})",
            e.coordinates[0], e.coordinates[1], e.coordinates[2]
        ),
        AppliEntity::PwbArtworkStackup(e) => format!(
            "IGESAppli_PWBArtworkStackup levels={}",
            e.level_numbers.len()
        ),
        AppliEntity::PwbDrilledHole(e) => {
            format!("IGESAppli_PWBDrilledHole code={}", e.function_code)
        }
        AppliEntity::PartNumber(e) => {
            format!("IGESAppli_PartNumber generic={}", e.generic_number)
        }
        AppliEntity::PinNumber(e) => format!("IGESAppli_PinNumber {}", e.pin_number),
        AppliEntity::PipingFlow(e) => {
            format!("IGESAppli_PipingFlow type={}", e.type_of_flow)
        }
        AppliEntity::ReferenceDesignator(e) => {
            format!("IGESAppli_ReferenceDesignator {}", e.reference_designator)
        }
        AppliEntity::RegionRestriction(e) => format!(
            "IGESAppli_RegionRestriction vias={} comp={} ckt={}",
            e.elect_vias_restrict, e.elect_comp_restrict, e.elect_ckt_restrict
        ),
    }
}

pub(super) fn push_opt(v: &mut Vec<usize>, p: Option<usize>) {
    if let Some(i) = p {
        v.push(i);
    }
}

pub(super) fn push_opts(v: &mut Vec<usize>, items: &[Option<usize>]) {
    for p in items.iter().flatten() {
        v.push(*p);
    }
}

pub(super) fn emit_ptr(refs: &mut Vec<usize>, params: &mut String, p: Option<usize>) {
    match p {
        Some(i) => {
            let k = refs.len();
            refs.push(i);
            if !params.is_empty() {
                params.push(',');
            }
            params.push_str(&format!("#{k}"));
        }
        None => {
            if !params.is_empty() {
                params.push(',');
            }
            params.push('0');
        }
    }
}

pub(super) fn emit_int(params: &mut String, n: i32) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&n.to_string());
}

pub(super) fn emit_real(params: &mut String, r: f64) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{r}"));
}

pub(super) fn emit_xyz(params: &mut String, p: [f64; 3]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
    emit_real(params, p[2]);
}

pub(super) fn emit_text(params: &mut String, s: &str) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{}H{s}", s.len()));
}
