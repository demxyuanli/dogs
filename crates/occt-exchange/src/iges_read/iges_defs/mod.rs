//! `IGESDefs` package — Tools + General / ReadWrite / Specific modules + Protocol.
//!
//! Source: `TKDEIGES/IGESDefs/*.cxx`. Registration mirrors `IGESDefs::Init`
//! (`IGESDefs.cxx:30-41`). The resource protocol is IGESGraph.

pub(in crate::iges_read) mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
pub(in crate::iges_read) mod tools;

pub(in crate::iges_read) use entities::{AttributeDef, DefsEntity};
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static DEFS_INIT: Once = Once::new();

/// `IGESDefs::Init` (`IGESDefs.cxx:30-41`).
///
/// Calls `IGESGraph::Init` first (`cxx:32`), then registers modules once.
pub(in crate::iges_read) fn init() {
    DEFS_INIT.call_once(|| {
        super::iges_graph::init();
        let _ = (
            protocol::nb_resources(),
            general_module::category_number(1),
            specific_module::own_dump_supported(),
            protocol::resource_protocol_name(),
        );
    });
}

/// `IGESDefs_ReadWriteModule::CaseIGES` + `ReadOwnParams`.
pub(in crate::iges_read) fn parse_defs_own(
    type_number: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
    attribute_def: Option<&AttributeDef>,
) -> Result<Option<EntityData>, String> {
    init();
    let cn = case_iges(type_number, form_number);
    if cn == 0 {
        return Ok(None);
    }
    let data = tools::read_own_params(cn, form_number, pr, attribute_def)?;
    Ok(Some(EntityData::Defs(Box::new(data))))
}
