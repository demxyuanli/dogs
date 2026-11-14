//! `IGESSolid` CSG package subset: constructive solid Tools + modules.
//!
//! Mirrors `IGESSolid::Init` (`IGESSolid.cxx:30-41`) for the CSG type numbers
//! only. Analytic surfaces (190-198) and B-rep (186, 502-514) stay on the
//! existing `iges_surface_params` / `igessolid` parse arms.

mod entities;
mod general_module;
mod protocol;
mod read_write_module;
mod specific_module;
mod tools_assembly;
mod tools_boolean;
mod tools_primitives;
mod tools_swept;

pub(in crate::iges_read) use entities::SolidCsgEntity;
pub(in crate::iges_read) use general_module::own_shared_case;
pub(in crate::iges_read) use read_write_module::case_iges;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use std::sync::Once;

static SOLID_CSG_INIT: Once = Once::new();

/// `IGESSolid::Init` once-guard for the CSG module tables (`cxx:30-41`).
///
/// `IGESGeom::Init` is a no-op until that package grows its own module tables;
/// the ReadWrite CN table is live via [`parse_solid_csg_own`].
pub(in crate::iges_read) fn init() {
    SOLID_CSG_INIT.call_once(|| {
        let _ = (
            protocol::NB_RESOURCES,
            protocol::resource_protocol_name(),
            protocol::type_number("IGESSolid_Block"),
            general_module::category_number(1),
            specific_module::own_dump_supported(1),
        );
    });
}

/// `IGESSolid_ReadWriteModule::CaseIGES` + `ReadOwnParams` for CSG types.
/// Returns `None` when this package subset does not claim the type.
pub(in crate::iges_read) fn parse_solid_csg_own(
    type_number: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<Option<EntityData>, String> {
    init();
    let cn = case_iges(type_number, form_number);
    if cn == 0 {
        return Ok(None);
    }
    let data = read_write_module::read_own_params(cn, pr)?;
    Ok(Some(EntityData::SolidCsg(Box::new(data))))
}
