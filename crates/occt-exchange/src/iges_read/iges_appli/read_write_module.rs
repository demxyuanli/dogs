//! `IGESAppli_ReadWriteModule` (`IGESAppli_ReadWriteModule.cxx`).
#![allow(dead_code)]

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::AppliEntity;
use super::tools;

/// `IGESAppli_ReadWriteModule::CaseIGES` (`cxx:67-127`).
pub fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        134 => 12,
        136 => 3,
        138 => 10,
        146 => 11,
        148 => 2,
        402 => match formnum {
            18 => 4,
            20 => 17,
            _ => 0,
        },
        406 => match formnum {
            2 => 19,
            3 => 6,
            5 => 8,
            6 => 1,
            7 => 18,
            8 => 16,
            9 => 15,
            14 => 5,
            24 => 7,
            25 => 13,
            26 => 14,
            _ => 0,
        },
        418 => 9,
        _ => 0,
    }
}

/// `ReadOwnParams` (`cxx:129+`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<Option<AppliEntity>, String> {
    if cn <= 0 {
        return Ok(None);
    }
    Ok(Some(tools::read_own_params(cn, pr)?))
}

/// `WriteOwnParams` (`cxx` WriteOwnParams arms).
pub fn write_own_params(ent: &AppliEntity) -> (String, Vec<usize>) {
    tools::write_own_params(ent)
}
