//! `IGESDefs_ReadWriteModule` (`IGESDefs_ReadWriteModule.cxx`).
#![allow(dead_code)]

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::DefsEntity;
use super::tools;

/// `IGESDefs_ReadWriteModule::CaseIGES` (`cxx:42-71`).
pub fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        302 => 1,
        306 => 5,
        316 => 7,
        322 => 2,
        406 => match formnum {
            11 => 6,
            27 => 4,
            _ => 0,
        },
        422 => 3,
        _ => 0,
    }
}

/// `ReadOwnParams` (`cxx:73-153`).
pub fn read_own_params(
    cn: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<DefsEntity>, String> {
    if cn <= 0 {
        return Ok(None);
    }
    // Standalone CaseIGES path has no Structure AttributeDef; table cells need
    // `parse_defs_own` / `build_model` which pass the Definition.
    Ok(Some(tools::read_own_params(
        cn,
        form_number,
        pr,
        None,
    )?))
}

/// `WriteOwnParams` (`cxx:155-234`).
pub fn write_own_params(ent: &DefsEntity) -> (String, Vec<usize>) {
    tools::write_own_params(ent)
}
