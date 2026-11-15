//! Build an `InterfaceModel` table from STEP physical file text.
//!
//! Used by `StepSelect_WorkLibrary::ReadFile` so ActorRead can Recognize by
//! type name without duplicating the BRep geometry reader.

use std::sync::Arc;

use crate::if_select::interface::{EntityHandle, ModelEntity, ModelTable};
use crate::if_select::model::InterfaceModel;

use super::read_geometry::data_section;
use super::transfer::parse_records;

/// Parse STEP content into a [`ModelTable`] implementing [`InterfaceModel`].
pub fn load_step_interface_model(content: &str) -> Result<Arc<dyn InterfaceModel>, String> {
    let data = data_section(content)?;
    let records = parse_records(data)?;
    let mut table = ModelTable::new();
    let mut ids: Vec<usize> = records.keys().copied().collect();
    ids.sort_unstable();
    // Dense 1-based numbering: map file id -> sequential slots for Graph.
    let mut id_map = std::collections::HashMap::new();
    for (slot, fid) in ids.iter().enumerate() {
        id_map.insert(*fid, (slot + 1) as i32);
    }
    for fid in &ids {
        let rec = &records[fid];
        let ty = if rec.type_name.is_empty() {
            "COMPLEX_ENTITY".to_string()
        } else {
            rec.type_name.clone()
        };
        let handle: EntityHandle = Arc::new(*fid);
        let mut ent = ModelEntity::new(ty, handle);
        // Shared refs from `#N` args — best-effort for Graph::Shareds.
        let mut shared = Vec::new();
        for a in &rec.args {
            collect_refs(a, &id_map, &mut shared);
        }
        for (_, margs) in &rec.members {
            for a in margs {
                collect_refs(a, &id_map, &mut shared);
            }
        }
        ent.shared = shared;
        table.add_entity(ent);
    }
    Ok(Arc::new(table) as Arc<dyn InterfaceModel>)
}

fn collect_refs(arg: &str, id_map: &std::collections::HashMap<usize, i32>, out: &mut Vec<i32>) {
    let t = arg.trim();
    if let Some(rest) = t.strip_prefix('#') {
        if let Ok(id) = rest.parse::<usize>() {
            if let Some(&slot) = id_map.get(&id) {
                out.push(slot);
            }
        }
    }
}
