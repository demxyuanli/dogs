//! `IGESDefs_ToolTabularData` / `ToolUnitsData`.

use super::super::entities::{TabularData, UnitsData, UnitsDataRow};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_real, emit_text};

/// `IGESDefs_ToolTabularData::ReadOwnParams` (`cxx:42-152`).
pub fn read_tabular_data(pr: &mut ParamReader<'_>) -> Result<TabularData, String> {
    let mut nb_property_values = pr.read_integer()?;
    let property_type = pr.read_integer()?;
    let nb_deps = pr.read_integer().unwrap_or(0);
    let nb_indeps = pr.read_integer().unwrap_or(0);

    let mut indep_types = Vec::with_capacity(nb_indeps.max(0) as usize);
    for _ in 0..nb_indeps.max(0) {
        indep_types.push(pr.read_integer().unwrap_or(0));
    }
    let mut indep_nb_values = Vec::with_capacity(nb_indeps.max(0) as usize);
    for _ in 0..nb_indeps.max(0) {
        indep_nb_values.push(pr.read_integer().unwrap_or(0));
    }
    let mut indep_values = Vec::with_capacity(nb_indeps.max(0) as usize);
    for i in 0..nb_indeps.max(0) as usize {
        let nb = indep_nb_values.get(i).copied().unwrap_or(0).max(0) as usize;
        let mut row = Vec::with_capacity(nb);
        for _ in 0..nb {
            row.push(pr.read_real().unwrap_or(0.0));
        }
        indep_values.push(row);
    }

    // Dependent values: accumulate remaining reals (`cxx:108-135`).
    let mut dep_values = Vec::new();
    while pr.is_param_real() {
        dep_values.push(pr.read_real()?);
    }
    // `cxx:141`: nbProps = CurrentNumber - 2 (1-based OCCT). Approximate with
    // consumed own-param count.
    nb_property_values = (pr.current_number().saturating_sub(1)) as i32;

    let _ = nb_deps;
    Ok(TabularData {
        nb_property_values,
        property_type,
        nb_dependents: nb_deps,
        indep_types,
        indep_nb_values,
        indep_values,
        dep_values,
    })
}

pub fn write_tabular_data(e: &TabularData) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.nb_property_values);
    emit_int(&mut params, e.property_type);
    emit_int(&mut params, e.nb_dependents);
    emit_int(&mut params, e.indep_types.len() as i32);
    for t in &e.indep_types {
        emit_int(&mut params, *t);
    }
    for n in &e.indep_nb_values {
        emit_int(&mut params, *n);
    }
    for row in &e.indep_values {
        for v in row {
            emit_real(&mut params, *v);
        }
    }
    if e.nb_dependents > 0 {
        for v in &e.dep_values {
            emit_real(&mut params, *v);
        }
    }
    (params, Vec::new())
}

/// `IGESDefs_ToolUnitsData::ReadOwnParams` (`cxx:37-92`).
pub fn read_units_data(pr: &mut ParamReader<'_>) -> Result<UnitsData, String> {
    let nbval = pr.read_integer()?;
    if nbval <= 0 {
        return Err("Number of Units: Less than or Equal or zero".into());
    }
    let mut units = Vec::with_capacity(nbval as usize);
    for _ in 0..nbval {
        let unit_type = pr.read_text().unwrap_or_default();
        let unit_value = pr.read_text().unwrap_or_default();
        let scale = pr.read_real().unwrap_or(0.0);
        units.push(UnitsDataRow {
            unit_type,
            unit_value,
            scale,
        });
    }
    Ok(UnitsData { units })
}

pub fn write_units_data(e: &UnitsData) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.units.len() as i32);
    for u in &e.units {
        emit_text(&mut params, &u.unit_type);
        emit_text(&mut params, &u.unit_value);
        emit_real(&mut params, u.scale);
    }
    (params, Vec::new())
}
