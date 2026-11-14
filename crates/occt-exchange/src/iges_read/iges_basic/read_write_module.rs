//! `IGESBasic_ReadWriteModule` (`IGESBasic_ReadWriteModule.cxx`).
#![allow(dead_code)]

use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::BasicEntity;
use super::tools;

/// `IGESBasic_ReadWriteModule::CaseIGES` (`cxx:60-123`).
pub fn case_iges(typenum: i32, formnum: i32) -> i32 {
    match typenum {
        308 => 16,
        402 => match formnum {
            1 => 8,
            7 => 9,
            9 => 14,
            12 => 3,
            14 => 12,
            15 => 13,
            _ => 0,
        },
        406 => match formnum {
            10 => 10,
            12 => 7,
            15 => 11,
            23 => 1,
            _ => 0,
        },
        408 => 15,
        416 => match formnum {
            0 => 4,
            1 => 2,
            2 => 4,
            3 => 6,
            4 => 5,
            _ => 0,
        },
        _ => 0,
    }
}

/// `ReadOwnParams` for non-HIT Basic entities (`cxx:125-295`).
pub fn read_own_params(
    cn: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<BasicEntity>, String> {
    if cn <= 0 {
        return Ok(None);
    }
    Ok(Some(tools::read_own_params(cn, form_number, pr)?))
}

/// `WriteOwnParams` (`cxx:297-465`).
pub fn write_own_params(ent: &BasicEntity) -> (String, Vec<usize>) {
    tools::write_own_params(ent)
}
