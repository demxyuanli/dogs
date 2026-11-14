//! `IGESDimen` package: draughting dimension entities, Tools, and modules.
//!
//! Mirrors `IGESDimen::Init` (`IGESDimen.cxx:32-48`): Protocol + GeneralModule
//! + ReadWriteModule + SpecificModule. The read path enters through
//! [`parse_dimen_own`], which is `CaseIGES` then `ReadOwnParams`.

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
mod tools_dimensions;
mod tools_lines;
mod tools_notes;
mod tools_properties;

pub(in crate::iges_read) use entities::DimenEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

/// Package registration flag (`IGESDimen::Init` once-guard).
static DIMEN_INIT: Once = Once::new();

/// `IGESDimen::Init` (`IGESDimen.cxx:32-48`).
///
/// Sibling Geom/Graph `Init` calls are no-ops until those packages grow their
/// own module tables; the ReadWrite CN table is live via [`parse_dimen_own`].
pub(in crate::iges_read) fn init() {
    DIMEN_INIT.call_once(|| {
        let _ = (
            protocol::NB_RESOURCES,
            general_module::category_number(1),
            specific_module::own_dump_supported(1),
        );
    });
}

/// `IGESDimen_ReadWriteModule::CaseIGES` + `ReadOwnParams` for a directory
/// type/form pair. Returns `None` when this package does not claim the type.
pub(in crate::iges_read) fn parse_dimen_own(
    type_number: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<EntityData>, String> {
    init();
    let cn = case_iges(type_number, form_number);
    if cn == 0 {
        return Ok(None);
    }
    let data = read_write_module::read_own_params(cn, form_number, pr)?;
    Ok(Some(EntityData::Dimen(data)))
}
