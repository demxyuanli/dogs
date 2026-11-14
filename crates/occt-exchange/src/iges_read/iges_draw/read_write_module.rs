//! `IGESDraw_ReadWriteModule` (`IGESDraw_ReadWriteModule.cxx`).
#![allow(dead_code)]

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::DrawEntity;
use super::tools;

/// `IGESDraw_ReadWriteModule::CaseIGES` (`cxx:55-102`).
pub fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        132 => 2,
        320 => 7,
        402 => match formnum {
            3 => 13,
            4 => 14,
            5 => 5,
            16 => 9,
            19 => 11,
            _ => 0,
        },
        404 => formnum + 3, // 0->3, 1->4
        410 => {
            if formnum == 0 {
                12
            } else if formnum == 1 {
                8
            } else {
                0
            }
        }
        412 => 10,
        414 => 1,
        420 => 6,
        _ => 0,
    }
}

/// `ReadOwnParams` (`cxx:104-254`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<Option<DrawEntity>, String> {
    if cn <= 0 {
        return Ok(None);
    }
    Ok(Some(tools::read_own_params(cn, pr)?))
}

/// `WriteOwnParams` (`cxx:256-405`).
pub fn write_own_params(ent: &DrawEntity) -> (String, Vec<usize>) {
    tools::write_own_params(ent)
}
