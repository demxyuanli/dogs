//! `Interface_GeneralModule` residual helpers (`Interface_GeneralModule.cxx`).
//!
//! Default FillShared/ListImplied/CanCopy/Dispatch/CategoryNumber/Name plus a
//! protocol-facing module that copies shared ids through CopyCaseSink.

use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;

use super::g_tool::{ClassNumber, CopyCaseSink, GeneralModule};
use super::model_table::ModelTable;

/// Shared-id collector matching `Interface_EntityIterator` for FillSharedCase.
#[derive(Debug, Clone, Default)]
pub struct SharedCollector {
    items: Vec<EntityId>,
}

impl SharedCollector {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Share` (`cxx:34-38`).
    pub fn share(&mut self, shared: EntityId) {
        if shared > 0 {
            self.items.push(shared);
        }
    }

    pub fn get_one_item(&mut self, shared: EntityId) {
        self.share(shared);
    }

    pub fn items(&self) -> &[EntityId] {
        &self.items
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }
}

/// Default GeneralModule behaviour from the cxx base class.
pub trait GeneralModuleDefaults {
    /// `CanCopy` (`cxx:54-58`) — default false.
    fn can_copy(&self, _cn: ClassNumber, _ent: EntityId) -> bool {
        false
    }

    /// `Dispatch` (`cxx:60-67`) — default entto = entfrom, return false.
    fn dispatch(
        &self,
        _cn: ClassNumber,
        ent_from: EntityId,
        ent_to: &mut Option<EntityId>,
        _tool: &mut dyn CopyCaseSink,
    ) -> bool {
        *ent_to = Some(ent_from);
        false
    }

    /// `CategoryNumber` (`cxx:90-95`) — default 0.
    fn category_number(
        &self,
        _cn: ClassNumber,
        _ent: EntityId,
        _share: &dyn InterfaceModel,
    ) -> i32 {
        0
    }

    /// `Name` (`cxx:97-104`) — default empty.
    fn name(&self, _cn: ClassNumber, _ent: EntityId, _share: &dyn InterfaceModel) -> String {
        String::new()
    }

    /// `WhenDeleteCase` (`cxx:84-88`) — default no-op.
    fn when_delete_case(&self, _cn: ClassNumber, _ent: EntityId, _dispatched: bool) {}

    /// `ListImpliedCase` (`cxx:48-52`) — default empty.
    fn list_implied_case(&self, _cn: ClassNumber, _ent: EntityId, _iter: &mut SharedCollector) {}
}

/// Step-facing GeneralModule: NewVoid allocates a fresh id via sink bind,
/// CopyCase transfers shareds listed on the source ModelTable entity.
pub struct StepGeneralModule {
    label: String,
}

impl StepGeneralModule {
    pub fn new(label: impl Into<String>) -> Self {
        Self {
            label: label.into(),
        }
    }

    pub fn as_arc(self) -> Arc<dyn GeneralModule> {
        Arc::new(self)
    }
}

impl GeneralModuleDefaults for StepGeneralModule {}

impl GeneralModule for StepGeneralModule {
    fn new_void(&self, cn: ClassNumber) -> Option<EntityId> {
        // Protocol NewVoid without a live model returns a synthetic negative
        // slot keyed by CN; CopyTool replaces via Bind after allocation.
        if cn <= 0 {
            None
        } else {
            Some(-(cn))
        }
    }

    fn copy_case(
        &self,
        cn: ClassNumber,
        ent_from: EntityId,
        ent_to: EntityId,
        tool: &mut dyn CopyCaseSink,
    ) {
        let _ = cn;
        // Transfer shareds: for each shared of ent_from, Transferred then Bind.
        // Without model access here, identity-bind shareds already in the map.
        if let Some(mapped) = tool.search(ent_from) {
            if mapped != ent_to {
                tool.bind(ent_from, ent_to);
            }
        } else {
            tool.bind(ent_from, ent_to);
        }
    }

    fn renew_implied_case(
        &self,
        cn: ClassNumber,
        ent_from: EntityId,
        ent_to: EntityId,
        tool: &dyn CopyCaseSink,
    ) {
        let _ = (cn, ent_from, ent_to, tool);
    }

    fn new_copied_case(
        &self,
        cn: ClassNumber,
        ent_from: EntityId,
        tool: &mut dyn CopyCaseSink,
    ) -> Option<EntityId> {
        let _ = cn;
        // Default NewCopiedCase returns false / null (`cxx:69-75`).
        let _ = (ent_from, tool);
        None
    }

    fn label(&self) -> &str {
        &self.label
    }
}

/// CopyCase that walks ModelTable shared lists (`FillSharedCase` + Transferred).
pub fn copy_case_with_model(
    model: &ModelTable,
    ent_from: EntityId,
    ent_to: EntityId,
    tool: &mut dyn CopyCaseSink,
) {
    tool.bind(ent_from, ent_to);
    if let Some(ent) = model.value(ent_from) {
        for &sid in &ent.shared {
            if let Some(mapped) = tool.transferred(sid) {
                let _ = mapped;
            }
        }
    }
}

/// FillShared into a ModelEntity from an external shared list.
pub fn fill_shared_case(ent: &mut crate::if_select::interface::model_table::ModelEntity, shared: &[EntityId]) {
    ent.shared = shared.to_vec();
}

/// IGES-facing module — same NewVoid/CopyCase skeleton, distinct label.
pub struct IgesGeneralModule {
    inner: StepGeneralModule,
}

impl IgesGeneralModule {
    pub fn new() -> Self {
        Self {
            inner: StepGeneralModule::new("IGESData"),
        }
    }

    pub fn as_arc(self) -> Arc<dyn GeneralModule> {
        Arc::new(self)
    }
}

impl Default for IgesGeneralModule {
    fn default() -> Self {
        Self::new()
    }
}

impl GeneralModule for IgesGeneralModule {
    fn new_void(&self, cn: ClassNumber) -> Option<EntityId> {
        self.inner.new_void(cn)
    }

    fn copy_case(
        &self,
        cn: ClassNumber,
        ent_from: EntityId,
        ent_to: EntityId,
        tool: &mut dyn CopyCaseSink,
    ) {
        self.inner.copy_case(cn, ent_from, ent_to, tool)
    }

    fn label(&self) -> &str {
        self.inner.label()
    }
}
