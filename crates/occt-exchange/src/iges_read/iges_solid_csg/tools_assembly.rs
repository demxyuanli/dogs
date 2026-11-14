//! Assembly Tools: SolidAssembly / SolidInstance.

use super::entities::SolidCsgEntity;
use crate::iges_read::iges_data_param_reader::ParamReader;

/// CN 16. `IGESSolid_ToolSolidAssembly::ReadOwnParams` (`cxx:36-89`).
pub(super) fn read_solid_assembly(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let nbitems = pr.read_integer()?;
    if nbitems <= 0 {
        return Err("XSTEP: IGESSolid_ToolSolidAssembly.cxx:82-85 Number of Items not positive".into());
    }
    let n = nbitems as usize;
    let mut items = Vec::with_capacity(n);
    for _ in 0..n {
        // Failed ReadEntity leaves the slot null (`cxx:59-62`).
        items.push(pr.read_entity(true).unwrap_or(None));
    }
    let mut matrices = Vec::with_capacity(n);
    for _ in 0..n {
        // `ReadEntity(..., TransformationMatrix, true)` (`cxx:71-79`).
        matrices.push(pr.read_entity(true).unwrap_or(None));
    }
    Ok(SolidCsgEntity::SolidAssembly { items, matrices })
}

/// CN 17. `IGESSolid_ToolSolidInstance::ReadOwnParams` (`cxx:34-47`).
pub(super) fn read_solid_instance(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let entity = pr.read_entity(true)?;
    Ok(SolidCsgEntity::SolidInstance { entity })
}
