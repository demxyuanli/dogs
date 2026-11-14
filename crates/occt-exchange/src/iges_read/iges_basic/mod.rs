//! `IGESBasic` package — Tools + General / ReadWrite / Specific modules + Protocol.
//!
//! Source: `TKDEIGES/IGESBasic/*.cxx`. Registration mirrors `IGESBasic::Init`
//! (`IGESBasic.cxx:30-41`). The resource protocol is IGESData.
//!
//! HIT transfer types (`Group` / `SingleParent` / `SubfigureDef` /
//! `SingularSubfigure`) keep their existing `EntityData` variants; tools for
//! those CNs live here and feed the same variants. New entities use
//! `EntityData::Basic`.

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
pub(in crate::iges_read) mod tools;

pub(in crate::iges_read) use entities::BasicEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static BASIC_INIT: Once = Once::new();

/// `IGESBasic::Init` (`IGESBasic.cxx:30-41`).
pub(in crate::iges_read) fn init() {
    BASIC_INIT.call_once(|| {
        let _ = (
            protocol::nb_resources(),
            general_module::category_number(1),
            specific_module::own_dump_supported(),
            protocol::resource_protocol_name(),
        );
    });
}

/// `IGESBasic_ReadWriteModule::CaseIGES` + `ReadOwnParams`.
pub(in crate::iges_read) fn parse_basic_own(
    type_number: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<EntityData>, String> {
    init();
    let cn = case_iges(type_number, form_number);
    if cn == 0 {
        return Ok(None);
    }
    if tools::is_hit_case(cn) {
        return Ok(Some(tools::read_hit_own_params(cn, pr)?));
    }
    let data = tools::read_own_params(cn, form_number, pr)?;
    Ok(Some(EntityData::Basic(Box::new(data))))
}
