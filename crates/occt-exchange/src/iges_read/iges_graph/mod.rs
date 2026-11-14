//! `IGESGraph` package — Tools + General / ReadWrite / Specific modules + Protocol.
//!
//! Source: `TKDEIGES/IGESGraph/*.cxx`. Registration mirrors `IGESGraph::Init`
//! (`IGESGraph.cxx:30-41`). The resource protocol is IGESBasic.

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
pub(in crate::iges_read) mod tools;

pub(in crate::iges_read) use entities::GraphEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static GRAPH_INIT: Once = Once::new();

/// `IGESGraph::Init` (`IGESGraph.cxx:30-41`).
///
/// Calls `IGESBasic::Init` first (`cxx:32`); Basic Init is already live via
/// existing Geom/Basic parse paths. Registers Graph modules once.
pub(in crate::iges_read) fn init() {
    GRAPH_INIT.call_once(|| {
        let _ = (
            protocol::nb_resources(),
            general_module::category_number(1),
            specific_module::own_dump_supported(),
            protocol::resource_protocol_name(),
        );
    });
}

/// `IGESGraph_ReadWriteModule::CaseIGES` + `ReadOwnParams`.
pub(in crate::iges_read) fn parse_graph_own(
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
    Ok(Some(EntityData::Graph(Box::new(data))))
}
