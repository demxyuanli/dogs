//! `IGESGraph_ReadWriteModule` (`IGESGraph_ReadWriteModule.cxx`).
#![allow(dead_code)]

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::GraphEntity;
use super::tools;

/// `IGESGraph_ReadWriteModule::CaseIGES` (`cxx:56-105`).
pub fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        304 => {
            if formnum == 1 {
                9
            } else if formnum == 2 {
                7
            } else {
                0
            }
        }
        310 => 13,
        312 => 12,
        314 => 1,
        406 => match formnum {
            1 => 2,
            13 => 10,
            16 => 3,
            17 => 4,
            18 => 6,
            19 => 8,
            20 => 5,
            21 => 11,
            22 => 14,
            _ => 0,
        },
        _ => 0,
    }
}

/// `ReadOwnParams` (`cxx:107-257`).
pub fn read_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<Option<GraphEntity>, String> {
    if cn <= 0 {
        return Ok(None);
    }
    Ok(Some(tools::read_own_params(cn, pr)?))
}

/// `WriteOwnParams` (`cxx:259-408`).
pub fn write_own_params(ent: &GraphEntity) -> (String, Vec<usize>) {
    tools::write_own_params(ent)
}
