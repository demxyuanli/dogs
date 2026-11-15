//! STEP `Interface_InterfaceModel` with typed geom payloads + record table.
//!
//! Built by [`crate::step::interface_load`] so ActorRead can:
//! - downcast handles to [`crate::step::step_geom::StepGeomHandle`]
//! - run `Resolver` / StepToTopoDS against the original file ids

use std::any::Any;
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;

use crate::if_select::interface::{EntityHandle, ModelEntity, ModelTable};
use crate::if_select::model::InterfaceModel;
use crate::step::step_geom::{decode_step_geom_handles, StepGeomHandle};
use crate::step::transfer::Record;

/// Interface model holding typed STEP geom handles and the raw record map.
pub struct StepInterfaceModel {
    table: ModelTable,
    /// Original STEP file entity id -> record.
    pub records: HashMap<usize, Record>,
    /// Model slot (1-based) -> file entity id.
    pub slot_to_file: HashMap<i32, usize>,
    /// File entity id -> model slot (1-based).
    pub file_to_slot: HashMap<usize, i32>,
    /// `HeaderSection_FileName::PreprocessorVersion` from the physical HEADER
    /// (`STEPControl_ActorRead.cxx:386`).
    pub preprocessor_version: Option<String>,
    /// `myLocalLengthUnit` (`StepData_StepModel.hxx:135`); millimetres.
    local_length_unit: AtomicU64,
    /// `myReadUnitIsInitialized` (`StepData_StepModel.hxx:136`).
    read_unit_initialized: AtomicBool,
}

impl Clone for StepInterfaceModel {
    fn clone(&self) -> Self {
        Self {
            table: self.table.clone(),
            records: self.records.clone(),
            slot_to_file: self.slot_to_file.clone(),
            file_to_slot: self.file_to_slot.clone(),
            preprocessor_version: self.preprocessor_version.clone(),
            local_length_unit: AtomicU64::new(self.local_length_unit.load(Ordering::Relaxed)),
            read_unit_initialized: AtomicBool::new(
                self.read_unit_initialized.load(Ordering::Relaxed),
            ),
        }
    }
}

impl std::fmt::Debug for StepInterfaceModel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("StepInterfaceModel")
            .field("nb_entities", &self.table.nb_entities())
            .field("nb_records", &self.records.len())
            .finish()
    }
}

impl StepInterfaceModel {
    pub fn from_records(records: HashMap<usize, Record>) -> Self {
        Self::from_records_with_header(records, None)
    }

    pub fn from_records_with_header(
        records: HashMap<usize, Record>,
        preprocessor_version: Option<String>,
    ) -> Self {
        let typed = decode_step_geom_handles(&records);
        let mut table = ModelTable::new();
        let mut ids: Vec<usize> = records.keys().copied().collect();
        ids.sort_unstable();
        let mut file_to_slot = HashMap::new();
        let mut slot_to_file = HashMap::new();
        for (slot, fid) in ids.iter().enumerate() {
            let slot_i = (slot + 1) as i32;
            file_to_slot.insert(*fid, slot_i);
            slot_to_file.insert(slot_i, *fid);
        }
        for fid in &ids {
            let rec = &records[fid];
            let ty = if rec.type_name.is_empty() {
                "COMPLEX_ENTITY".to_string()
            } else {
                rec.type_name.clone()
            };
            let handle: EntityHandle = typed
                .get(fid)
                .cloned()
                .map(|h| h as EntityHandle)
                .unwrap_or_else(|| Arc::new(*fid) as EntityHandle);
            let mut ent = ModelEntity::new(ty, handle);
            let mut shared = Vec::new();
            for a in &rec.args {
                collect_refs(a, &file_to_slot, &mut shared);
            }
            for (_, margs) in &rec.members {
                for a in margs {
                    collect_refs(a, &file_to_slot, &mut shared);
                }
            }
            ent.shared = shared;
            table.add_entity(ent);
        }
        Self {
            table,
            records,
            slot_to_file,
            file_to_slot,
            preprocessor_version,
            local_length_unit: AtomicU64::new(1.0f64.to_bits()),
            read_unit_initialized: AtomicBool::new(false),
        }
    }

    pub fn file_id(&self, slot: i32) -> Option<usize> {
        self.slot_to_file.get(&slot).copied()
    }

    pub fn slot_of(&self, file_id: usize) -> Option<i32> {
        self.file_to_slot.get(&file_id).copied()
    }

    pub fn geom_handle(&self, slot: i32) -> Option<&StepGeomHandle> {
        let ent = self.table.value(slot)?;
        ent.handle.downcast_ref::<StepGeomHandle>()
    }

    pub fn table(&self) -> &ModelTable {
        &self.table
    }

    /// `IsInitializedUnit` (`StepData_StepModel.hxx:124`).
    pub fn is_initialized_unit(&self) -> bool {
        self.read_unit_initialized.load(Ordering::Relaxed)
    }

    /// `SetLocalLengthUnit` (`StepData_StepModel.cxx:250-254`).
    pub fn set_local_length_unit(&self, unit: f64) {
        self.local_length_unit
            .store(unit.to_bits(), Ordering::Relaxed);
        self.read_unit_initialized.store(true, Ordering::Relaxed);
    }

    /// `LocalLengthUnit` (`StepData_StepModel.cxx:258-261`).
    pub fn local_length_unit(&self) -> f64 {
        f64::from_bits(self.local_length_unit.load(Ordering::Relaxed))
    }
}

impl InterfaceModel for StepInterfaceModel {
    fn nb_entities(&self) -> i32 {
        self.table.nb_entities()
    }

    fn type_name(&self, num: i32) -> &str {
        self.table
            .value(num)
            .map(|e| e.type_name.as_str())
            .unwrap_or("")
    }

    fn is_error_entity(&self, num: i32) -> bool {
        self.table.is_error_entity(num)
    }

    fn is_unknown_entity(&self, num: i32) -> bool {
        self.table.is_unknown_entity(num)
    }

    fn is_redefined_content(&self, num: i32) -> bool {
        self.table.is_redefined_content(num)
    }

    fn fill_shared(&self, num: i32) -> Vec<i32> {
        self.table
            .value(num)
            .map(|e| e.shared.clone())
            .unwrap_or_default()
    }

    fn category_number(&self, num: i32) -> i32 {
        self.table.category_number(num)
    }

    fn load_fail_count(&self, num: i32) -> i32 {
        self.table.load_fail_count(num)
    }

    fn load_warn_count(&self, num: i32) -> i32 {
        self.table.load_warn_count(num)
    }

    fn data_fail_count(&self, num: i32) -> i32 {
        self.table.data_fail_count(num)
    }

    fn data_warn_count(&self, num: i32) -> i32 {
        self.table.data_warn_count(num)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

fn collect_refs(arg: &str, id_map: &HashMap<usize, i32>, out: &mut Vec<i32>) {
    let t = arg.trim();
    if let Some(rest) = t.strip_prefix('#') {
        if let Ok(id) = rest.parse::<usize>() {
            if let Some(&slot) = id_map.get(&id) {
                out.push(slot);
            }
        }
    }
}
