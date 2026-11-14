//! `IGESDraw` package — Tools + General / ReadWrite / Specific modules + Protocol.
//!
//! Source: `TKDEIGES/IGESDraw/*.cxx`. Registration mirrors `IGESDraw::Init`
//! (`IGESDraw.cxx:30-41`). The resource protocol is IGESDimen (Part A).

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
pub(in crate::iges_read) mod tools;

pub(in crate::iges_read) use entities::DrawEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static DRAW_INIT: Once = Once::new();

/// `IGESDraw::Init` (`IGESDraw.cxx:30-41`).
///
/// Calls `IGESDimen::Init` first (`cxx:32`), then registers modules once.
pub(in crate::iges_read) fn init() {
    DRAW_INIT.call_once(|| {
        super::iges_dimen::init();
        let _ = (
            protocol::nb_resources(),
            general_module::category_number(1),
            specific_module::own_dump_supported(),
            protocol::resource_protocol_name(),
        );
    });
}

/// `IGESDraw_ReadWriteModule::CaseIGES` + `ReadOwnParams`.
pub(in crate::iges_read) fn parse_draw_own(
    type_number: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<EntityData>, String> {
    init();
    let cn = case_iges(type_number, form_number);
    if cn == 0 {
        return Ok(None);
    }
    let data = tools::read_own_params(cn, pr)?;
    Ok(Some(EntityData::Draw(Box::new(data))))
}
