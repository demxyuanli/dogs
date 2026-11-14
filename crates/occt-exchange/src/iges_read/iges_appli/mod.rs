//! `IGESAppli` package — Tools + General / ReadWrite / Specific modules + Protocol.
//!
//! Source: `TKDEIGES/IGESAppli/*.cxx`. Registration mirrors `IGESAppli::Init`
//! (`IGESAppli.cxx:30-42`). Resources are IGESDefs + IGESDraw; Defs Init is not
//! ported yet (gap), Draw Init is called here.

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
pub(in crate::iges_read) mod tools;

pub(in crate::iges_read) use entities::AppliEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static APPLI_INIT: Once = Once::new();

/// `IGESAppli::Init` (`IGESAppli.cxx:30-42`).
///
/// Calls `IGESDraw::Init` (`cxx:33`). `IGESDefs::Init` (`cxx:32`) is not yet
/// ported — marked unported (`IGESAppli.cxx:32`).
pub(in crate::iges_read) fn init() {
    APPLI_INIT.call_once(|| {
        // Unported: `IGESDefs::Init()` (`IGESAppli.cxx:32`).
        super::iges_draw::init();
        let _ = (
            protocol::nb_resources(),
            general_module::category_number(1),
            specific_module::own_dump_supported(),
            protocol::resource_protocol_name(1),
            protocol::resource_protocol_name(2),
        );
    });
}

/// `IGESAppli_ReadWriteModule::CaseIGES` + `ReadOwnParams`.
pub(in crate::iges_read) fn parse_appli_own(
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
    Ok(Some(EntityData::Appli(Box::new(data))))
}
