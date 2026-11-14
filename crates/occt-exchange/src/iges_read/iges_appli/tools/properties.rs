//! Property-style IGESAppli Tools (406 forms and related).

use super::super::entities::{
    AppliEntity, DrilledHole, FlowLineSpec, LevelFunction, LevelToPwbLayerDef, LevelToPwbLayerMap,
    LineWidening, PartNumber, PinNumber, PwbArtworkStackup, PwbDrilledHole, ReferenceDesignator,
    RegionRestriction,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_real, emit_text};

/// CN 1. `IGESAppli_ToolDrilledHole::ReadOwnParams` (`cxx:34-61`).
pub fn read_drilled_hole(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let drill_dia_size = pr.read_real()?;
    let finish_dia_size = pr.read_real()?;
    let plating_flag = pr.read_integer()?;
    let nb_lower_layer = pr.read_integer()?;
    let nb_higher_layer = pr.read_integer()?;
    Ok(AppliEntity::DrilledHole(DrilledHole {
        nb_property_values,
        drill_dia_size,
        finish_dia_size,
        plating_flag,
        nb_lower_layer,
        nb_higher_layer,
    }))
}

pub fn own_shared_drilled_hole(_e: &DrilledHole) -> Vec<usize> {
    Vec::new()
}

pub fn write_drilled_hole(e: &DrilledHole) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.drill_dia_size);
    emit_real(&mut params, e.finish_dia_size);
    emit_int(&mut params, e.plating_flag);
    emit_int(&mut params, e.nb_lower_layer);
    emit_int(&mut params, e.nb_higher_layer);
    (params, Vec::new())
}

/// CN 5. `IGESAppli_ToolFlowLineSpec::ReadOwnParams` (`cxx:34-`).
pub fn read_flow_line_spec(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let num = pr.read_integer().unwrap_or(0);
    let mut name_and_modifiers = Vec::new();
    if num > 0 {
        name_and_modifiers.reserve(num as usize);
        for _ in 0..num {
            name_and_modifiers.push(pr.read_text().unwrap_or_default());
        }
    }
    Ok(AppliEntity::FlowLineSpec(FlowLineSpec {
        name_and_modifiers,
    }))
}

pub fn own_shared_flow_line_spec(_e: &FlowLineSpec) -> Vec<usize> {
    Vec::new()
}

pub fn write_flow_line_spec(e: &FlowLineSpec) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.name_and_modifiers.len() as i32);
    for s in &e.name_and_modifiers {
        emit_text(&mut params, s);
    }
    (params, Vec::new())
}

/// CN 6. `IGESAppli_ToolLevelFunction::ReadOwnParams` (`cxx:34-`).
pub fn read_level_function(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let func_descrip_code = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    let func_descrip = if pr.defined_else_skip() {
        pr.read_text().unwrap_or_default()
    } else {
        String::new()
    };
    Ok(AppliEntity::LevelFunction(LevelFunction {
        nb_property_values,
        func_descrip_code,
        func_descrip,
    }))
}

pub fn own_shared_level_function(_e: &LevelFunction) -> Vec<usize> {
    Vec::new()
}

pub fn write_level_function(e: &LevelFunction) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.func_descrip_code);
    emit_text(&mut params, &e.func_descrip);
    (params, Vec::new())
}

/// CN 7. `IGESAppli_ToolLevelToPWBLayerMap::ReadOwnParams` (`cxx:34-`).
pub fn read_level_to_pwb_layer_map(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let num = pr.read_integer().unwrap_or(0);
    let mut definitions = Vec::new();
    if num > 0 {
        definitions.reserve(num as usize);
        for _ in 0..num {
            let exchange_file_level_number = pr.read_integer().unwrap_or(0);
            let native_level = pr.read_text().unwrap_or_default();
            let physical_layer_number = pr.read_integer().unwrap_or(0);
            let exchange_file_level_ident = pr.read_text().unwrap_or_default();
            definitions.push(LevelToPwbLayerDef {
                exchange_file_level_number,
                native_level,
                physical_layer_number,
                exchange_file_level_ident,
            });
        }
    }
    Ok(AppliEntity::LevelToPwbLayerMap(LevelToPwbLayerMap {
        nb_property_values,
        definitions,
    }))
}

pub fn own_shared_level_to_pwb_layer_map(_e: &LevelToPwbLayerMap) -> Vec<usize> {
    Vec::new()
}

pub fn write_level_to_pwb_layer_map(e: &LevelToPwbLayerMap) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.definitions.len() as i32);
    for d in &e.definitions {
        emit_int(&mut params, d.exchange_file_level_number);
        emit_text(&mut params, &d.native_level);
        emit_int(&mut params, d.physical_layer_number);
        emit_text(&mut params, &d.exchange_file_level_ident);
    }
    (params, Vec::new())
}

/// CN 8. `IGESAppli_ToolLineWidening::ReadOwnParams` (`cxx:34-`).
pub fn read_line_widening(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let width = pr.read_real()?;
    let cornering_code = pr.read_integer()?;
    let extension_flag = pr.read_integer()?;
    let justification_flag = pr.read_integer()?;
    let extension_value = if pr.is_defined() {
        pr.read_real()?
    } else {
        0.0
    };
    Ok(AppliEntity::LineWidening(LineWidening {
        nb_property_values,
        width,
        cornering_code,
        extension_flag,
        justification_flag,
        extension_value,
    }))
}

pub fn own_shared_line_widening(_e: &LineWidening) -> Vec<usize> {
    Vec::new()
}

pub fn write_line_widening(e: &LineWidening) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.width);
    emit_int(&mut params, e.cornering_code);
    emit_int(&mut params, e.extension_flag);
    emit_int(&mut params, e.justification_flag);
    emit_real(&mut params, e.extension_value);
    (params, Vec::new())
}

/// CN 13. `IGESAppli_ToolPWBArtworkStackup::ReadOwnParams` (`cxx:34-`).
pub fn read_pwb_artwork_stackup(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let artwork_stackup_ident = pr.read_text().unwrap_or_default();
    let num = pr.read_integer().unwrap_or(0);
    let mut level_numbers = Vec::new();
    if num > 0 {
        level_numbers.reserve(num as usize);
        for _ in 0..num {
            level_numbers.push(pr.read_integer().unwrap_or(0));
        }
    }
    Ok(AppliEntity::PwbArtworkStackup(PwbArtworkStackup {
        nb_property_values,
        artwork_stackup_ident,
        level_numbers,
    }))
}

pub fn own_shared_pwb_artwork_stackup(_e: &PwbArtworkStackup) -> Vec<usize> {
    Vec::new()
}

pub fn write_pwb_artwork_stackup(e: &PwbArtworkStackup) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.artwork_stackup_ident);
    emit_int(&mut params, e.level_numbers.len() as i32);
    for n in &e.level_numbers {
        emit_int(&mut params, *n);
    }
    (params, Vec::new())
}

/// CN 14. `IGESAppli_ToolPWBDrilledHole::ReadOwnParams` (`cxx:34-`).
pub fn read_pwb_drilled_hole(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        3
    };
    let drill_diameter = pr.read_real()?;
    let finish_diameter = pr.read_real()?;
    let function_code = pr.read_integer()?;
    Ok(AppliEntity::PwbDrilledHole(PwbDrilledHole {
        nb_property_values,
        drill_diameter,
        finish_diameter,
        function_code,
    }))
}

pub fn own_shared_pwb_drilled_hole(_e: &PwbDrilledHole) -> Vec<usize> {
    Vec::new()
}

pub fn write_pwb_drilled_hole(e: &PwbDrilledHole) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.drill_diameter);
    emit_real(&mut params, e.finish_diameter);
    emit_int(&mut params, e.function_code);
    (params, Vec::new())
}

/// CN 15. `IGESAppli_ToolPartNumber::ReadOwnParams` (`cxx:34-`).
pub fn read_part_number(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        4
    };
    let generic_number = pr.read_text().unwrap_or_default();
    let military_number = pr.read_text().unwrap_or_default();
    let vendor_number = pr.read_text().unwrap_or_default();
    let internal_number = pr.read_text().unwrap_or_default();
    Ok(AppliEntity::PartNumber(PartNumber {
        nb_property_values,
        generic_number,
        military_number,
        vendor_number,
        internal_number,
    }))
}

pub fn own_shared_part_number(_e: &PartNumber) -> Vec<usize> {
    Vec::new()
}

pub fn write_part_number(e: &PartNumber) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.generic_number);
    emit_text(&mut params, &e.military_number);
    emit_text(&mut params, &e.vendor_number);
    emit_text(&mut params, &e.internal_number);
    (params, Vec::new())
}

/// CN 16. `IGESAppli_ToolPinNumber::ReadOwnParams` (`cxx:34-`).
pub fn read_pin_number(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let pin_number = pr.read_text().unwrap_or_default();
    Ok(AppliEntity::PinNumber(PinNumber {
        nb_property_values,
        pin_number,
    }))
}

pub fn own_shared_pin_number(_e: &PinNumber) -> Vec<usize> {
    Vec::new()
}

pub fn write_pin_number(e: &PinNumber) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.pin_number);
    (params, Vec::new())
}

/// CN 18. `IGESAppli_ToolReferenceDesignator::ReadOwnParams` (`cxx:34-`).
pub fn read_reference_designator(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let reference_designator = pr.read_text().unwrap_or_default();
    Ok(AppliEntity::ReferenceDesignator(ReferenceDesignator {
        nb_property_values,
        reference_designator,
    }))
}

pub fn own_shared_reference_designator(_e: &ReferenceDesignator) -> Vec<usize> {
    Vec::new()
}

pub fn write_reference_designator(e: &ReferenceDesignator) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_text(&mut params, &e.reference_designator);
    (params, Vec::new())
}

/// CN 19. `IGESAppli_ToolRegionRestriction::ReadOwnParams` (`cxx:34-`).
pub fn read_region_restriction(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nb_property_values = pr.read_integer()?;
    let elect_vias_restrict = pr.read_integer()?;
    let elect_comp_restrict = pr.read_integer()?;
    let elect_ckt_restrict = pr.read_integer()?;
    Ok(AppliEntity::RegionRestriction(RegionRestriction {
        nb_property_values,
        elect_vias_restrict,
        elect_comp_restrict,
        elect_ckt_restrict,
    }))
}

pub fn own_shared_region_restriction(_e: &RegionRestriction) -> Vec<usize> {
    Vec::new()
}

pub fn write_region_restriction(e: &RegionRestriction) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.elect_vias_restrict);
    emit_int(&mut params, e.elect_comp_restrict);
    emit_int(&mut params, e.elect_ckt_restrict);
    (params, Vec::new())
}
