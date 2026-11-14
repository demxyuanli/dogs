//! Property-style IGESGraph tools (406 forms and related).

use super::super::entities::{
    DefinitionLevel, DrawingSize, DrawingUnits, HighLight, IntercharacterSpacing, NominalSize,
    Pick, UniformRectGrid,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_real, emit_text, emit_xy};

/// `IGESGraph_ToolDefinitionLevel::ReadOwnParams` (`cxx:41-`).
pub fn read_definition_level(pr: &mut ParamReader<'_>) -> Result<DefinitionLevel, String> {
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("No. of Property Values : Not Positive".into());
    }
    let mut level_numbers = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        level_numbers.push(pr.read_integer()?);
    }
    Ok(DefinitionLevel { level_numbers })
}

pub fn write_definition_level(e: &DefinitionLevel) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.level_numbers.len() as i32);
    for n in &e.level_numbers {
        emit_int(&mut params, *n);
    }
    (params, Vec::new())
}

/// `IGESGraph_ToolDrawingSize::ReadOwnParams` (`cxx:41-`).
pub fn read_drawing_size(pr: &mut ParamReader<'_>) -> Result<DrawingSize, String> {
    let nb_property_values = pr.read_integer()?;
    let x_size = pr.read_real()?;
    let y_size = pr.read_real()?;
    Ok(DrawingSize {
        nb_property_values,
        x_size,
        y_size,
    })
}

pub fn write_drawing_size(e: &DrawingSize) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.x_size);
    emit_real(&mut params, e.y_size);
    (params, Vec::new())
}

pub fn own_check_drawing_size(e: &DrawingSize) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 2 {
        msgs.push("No. of Property values : Value != 2");
    }
    msgs
}

/// `IGESGraph_ToolDrawingUnits::ReadOwnParams` (`cxx:41-`).
pub fn read_drawing_units(pr: &mut ParamReader<'_>) -> Result<DrawingUnits, String> {
    let nb_property_values = pr.read_integer()?;
    let flag = pr.read_integer()?;
    let unit = pr.read_text().unwrap_or_default();
    Ok(DrawingUnits {
        nb_property_values,
        flag,
        unit,
    })
}

pub fn write_drawing_units(e: &DrawingUnits) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.flag);
    emit_text(&mut params, &e.unit);
    (params, Vec::new())
}

pub fn own_check_drawing_units(e: &DrawingUnits) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 2 {
        msgs.push("No. of Property values : Value != 2");
    }
    let unf = e.flag;
    if e.unit.is_empty() {
        if unf == 3 {
            msgs.push("Unit Flag = 3 (user def.) and Unit Name undefined");
        }
    } else {
        let unm = e.unit.as_str();
        let unok = match unf {
            1 => unm == "IN" || unm == "INCH",
            2 => unm == "MM",
            3 => true,
            4 => unm == "FT",
            5 => unm == "MI",
            6 => unm == "M",
            7 => unm == "KM",
            8 => unm == "MIL",
            9 => unm == "UM",
            10 => unm == "CM",
            11 => unm == "UIN",
            _ => {
                msgs.push("Unit Flag not in range 1 - 11");
                true
            }
        };
        if !unok {
            msgs.push("Unit Flag & Name not accorded");
        }
    }
    msgs
}

/// `IGESGraph_ToolHighLight::ReadOwnParams` (`cxx:41-`).
pub fn read_high_light(pr: &mut ParamReader<'_>) -> Result<HighLight, String> {
    let nb_property_values = pr.read_integer()?;
    let high_light_status = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    Ok(HighLight {
        nb_property_values,
        high_light_status,
    })
}

pub fn write_high_light(e: &HighLight) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.high_light_status);
    (params, Vec::new())
}

pub fn own_check_high_light(e: &HighLight) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 1 {
        msgs.push("No. of Property values : Value != 1");
    }
    msgs
}

/// `IGESGraph_ToolIntercharacterSpacing::ReadOwnParams` (`cxx:41-`).
pub fn read_intercharacter_spacing(
    pr: &mut ParamReader<'_>,
) -> Result<IntercharacterSpacing, String> {
    let nb_property_values = pr.read_integer()?;
    let i_space = pr.read_real()?;
    Ok(IntercharacterSpacing {
        nb_property_values,
        i_space,
    })
}

pub fn write_intercharacter_spacing(e: &IntercharacterSpacing) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.i_space);
    (params, Vec::new())
}

pub fn own_check_intercharacter_spacing(e: &IntercharacterSpacing) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.i_space < 0.0 || e.i_space > 100.0 {
        msgs.push("Intercharacter Space : Value not in the range [0-100]");
    }
    if e.nb_property_values != 1 {
        msgs.push("No. of Property values : Value != 1");
    }
    msgs
}

/// `IGESGraph_ToolNominalSize::ReadOwnParams` (`cxx:41-`).
pub fn read_nominal_size(pr: &mut ParamReader<'_>) -> Result<NominalSize, String> {
    let nb_property_values = pr.read_integer()?;
    let nominal_size_value = pr.read_real()?;
    let nominal_size_name = pr.read_text().unwrap_or_default();
    let standard_name = if pr.remaining() > 0 && pr.is_param_text() {
        Some(pr.read_text()?)
    } else {
        None
    };
    Ok(NominalSize {
        nb_property_values,
        nominal_size_value,
        nominal_size_name,
        standard_name,
    })
}

pub fn write_nominal_size(e: &NominalSize) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_real(&mut params, e.nominal_size_value);
    emit_text(&mut params, &e.nominal_size_name);
    if let Some(name) = &e.standard_name {
        emit_text(&mut params, name);
    }
    (params, Vec::new())
}

pub fn own_check_nominal_size(e: &NominalSize) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    let nbp = if e.standard_name.is_some() { 3 } else { 2 };
    if e.nb_property_values != nbp {
        msgs.push(
            "No. of Property values : Value != 2/3 according Standard Name Status",
        );
    }
    msgs
}

/// `IGESGraph_ToolPick::ReadOwnParams` (`cxx:41-`).
pub fn read_pick(pr: &mut ParamReader<'_>) -> Result<Pick, String> {
    let nb_property_values = pr.read_integer()?;
    let pick_status = if pr.defined_else_skip() {
        pr.read_integer()?
    } else {
        0
    };
    Ok(Pick {
        nb_property_values,
        pick_status,
    })
}

pub fn write_pick(e: &Pick) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.pick_status);
    (params, Vec::new())
}

pub fn own_check_pick(e: &Pick) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.nb_property_values != 1 {
        msgs.push("No. of Property values : Value != 1");
    }
    if e.pick_status != 0 && e.pick_status != 1 {
        msgs.push("Pick Flag : Value != 0/1");
    }
    msgs
}

/// `IGESGraph_ToolUniformRectGrid::ReadOwnParams` (`cxx:41-`).
pub fn read_uniform_rect_grid(pr: &mut ParamReader<'_>) -> Result<UniformRectGrid, String> {
    let nb_property_values = pr.read_integer()?;
    let finite = pr.read_integer()?;
    let line = pr.read_integer()?;
    let weighted = pr.read_integer()?;
    let grid_point = pr.read_xy()?;
    let grid_spacing = pr.read_xy()?;
    let mut nb_points_x = 0;
    let mut nb_points_y = 0;
    if finite != 0 || pr.defined_else_skip() {
        nb_points_x = pr.read_integer()?;
    }
    if finite != 0 || pr.defined_else_skip() {
        nb_points_y = pr.read_integer()?;
    }
    Ok(UniformRectGrid {
        nb_property_values,
        finite,
        line,
        weighted,
        grid_point,
        grid_spacing,
        nb_points_x,
        nb_points_y,
    })
}

pub fn write_uniform_rect_grid(e: &UniformRectGrid) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.finite);
    emit_int(&mut params, e.line);
    emit_int(&mut params, e.weighted);
    emit_xy(&mut params, e.grid_point);
    emit_xy(&mut params, e.grid_spacing);
    emit_int(&mut params, e.nb_points_x);
    emit_int(&mut params, e.nb_points_y);
    (params, Vec::new())
}

pub fn own_check_uniform_rect_grid(e: &UniformRectGrid) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.finite != 0 && e.finite != 1 {
        msgs.push("Finite/infinite grid flag : Value != 0/1");
    }
    if e.line != 0 && e.line != 1 {
        msgs.push("Line/point grid flag : Value != 0/1");
    }
    if e.weighted != 0 && e.weighted != 1 {
        msgs.push("Weighted/unweighted grid flag : Value != 0/1");
    }
    if e.nb_property_values != 9 {
        msgs.push("No. of Property values : Value != 9");
    }
    msgs
}
