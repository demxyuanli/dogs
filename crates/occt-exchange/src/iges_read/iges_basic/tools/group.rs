//! HIT Group-family + SingleParent tools.
//!
//! `GroupWithoutBackP` / `OrderedGroup` / `OrderedGroupWithoutBackP` inherit
//! `IGESBasic_Group` (`IGESToBRep_CurveAndSurface.cxx:369`); ReadOwnParams is
//! the same entity-list layout, so they map to `EntityData::Group`.

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr};

/// `IGESBasic_ToolGroup::ReadOwnParams` (`cxx:41-75`) and the same layout for
/// forms 7 / 14 / 15 (`ToolGroupWithoutBackP` / `ToolOrderedGroup` /
/// `ToolOrderedGroupWithoutBackP`).
///
/// HIT store is `Vec<usize>`: null pointers fail like the prior inline parse
/// (`read_entity(false)`), matching transfer's non-optional child indexes.
pub fn read_group(pr: &mut ParamReader<'_>) -> Result<EntityData, String> {
    let nb = pr.read_integer().map_err(|_| {
        // `XSTEP_202` when the count field is missing (`ToolGroup.cxx:66-71`).
        "XSTEP_202: IGESBasic_ToolGroup.cxx:66".to_string()
    })?;
    if nb < 0 {
        return Err("IGES 402 entity count is negative".into());
    }
    let mut entities = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        let ix = pr.read_entity(false)?;
        entities.push(ix.ok_or_else(|| "IGES 402 null entity".to_string())?);
    }
    Ok(EntityData::Group { entities })
}

pub fn write_group_entities(entities: &[usize]) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, entities.len() as i32);
    for &e in entities {
        emit_ptr(&mut refs, &mut params, Some(e));
    }
    (params, refs)
}

/// `IGESBasic_ToolSingleParent::ReadOwnParams` (`cxx:42-105`).
pub fn read_single_parent(pr: &mut ParamReader<'_>) -> Result<EntityData, String> {
    let _nb_parents = pr.read_integer()?;
    let nb = pr.read_integer()?;
    let parent = pr.read_entity(true)?;
    let mut children = Vec::new();
    if nb > 0 {
        children.reserve(nb as usize);
        for _ in 0..nb {
            children.push(pr.read_entity(true)?);
        }
    }
    Ok(EntityData::SingleParent { parent, children })
}

pub fn write_single_parent(
    parent: Option<usize>,
    children: &[Option<usize>],
) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    // `NbParentEntities` is written as 1 (`ToolSingleParent.cxx:117-127`).
    emit_int(&mut params, 1);
    emit_int(&mut params, children.len() as i32);
    emit_ptr(&mut refs, &mut params, parent);
    for c in children {
        emit_ptr(&mut refs, &mut params, *c);
    }
    (params, refs)
}
