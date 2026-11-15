//! `Interface_GTool` (`Interface_GTool.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::model::{InterfaceModel, Protocol};

/// Module class number returned by [`GTool::select`].
pub type ClassNumber = i32;

/// Minimal `Interface_GeneralModule` surface for GTool Select / CopyTool.
pub trait GeneralModule: Send + Sync {
    fn new_void(&self, cn: ClassNumber) -> Option<EntityId>;
    fn copy_case(
        &self,
        cn: ClassNumber,
        ent_from: EntityId,
        ent_to: EntityId,
        tool: &mut dyn CopyCaseSink,
    );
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
        let _ = (cn, ent_from, tool);
        None
    }
    fn label(&self) -> &str {
        "GeneralModule"
    }
}

/// Sink CopyTool exposes to GeneralModule::CopyCase.
pub trait CopyCaseSink: Send {
    fn transferred(&mut self, ent: EntityId) -> Option<EntityId>;
    fn bind(&mut self, from: EntityId, to: EntityId);
    fn search(&self, from: EntityId) -> Option<EntityId>;
}

/// `Interface_GeneralLib` stand-in — ordered protocol modules.
#[derive(Default, Clone)]
pub struct GeneralLib {
    modules: Vec<(Arc<dyn GeneralModule>, String)>,
}

impl GeneralLib {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.modules.clear();
    }

    pub fn add_protocol(&mut self, protocol_name: &str, module: Arc<dyn GeneralModule>) {
        self.modules.push((module, protocol_name.to_string()));
    }

    pub fn from_protocol(protocol: &dyn Protocol) -> Self {
        let mut lib = Self::new();
        // Protocol itself is not a GeneralModule; reserve a slot by type name.
        let _ = protocol;
        lib
    }

    /// `Select(ent, module, CN)` — first registered module wins; CN = 1-based index.
    pub fn select(&self, type_name: &str) -> Option<(Arc<dyn GeneralModule>, ClassNumber)> {
        if self.modules.is_empty() {
            return None;
        }
        // Prefer module whose label matches type prefix; else first.
        for (i, (m, name)) in self.modules.iter().enumerate() {
            if type_name.starts_with(name) || name.is_empty() {
                return Some((m.clone(), (i + 1) as ClassNumber));
            }
            if type_name.contains(m.label()) {
                return Some((m.clone(), (i + 1) as ClassNumber));
            }
        }
        Some((self.modules[0].0.clone(), 1))
    }

    pub fn nb_modules(&self) -> usize {
        self.modules.len()
    }
}

/// `Interface_GTool` — protocol + GeneralLib + per-type module cache.
#[derive(Clone)]
pub struct GTool {
    protocol_name: Option<String>,
    lib: GeneralLib,
    /// Dynamic type name -> (module index CN, module).
    ent_mod: HashMap<String, (ClassNumber, Arc<dyn GeneralModule>)>,
    sign_name: String,
}

impl Default for GTool {
    fn default() -> Self {
        Self::new()
    }
}

impl GTool {
    pub fn new() -> Self {
        Self {
            protocol_name: None,
            lib: GeneralLib::new(),
            ent_mod: HashMap::new(),
            sign_name: "Class Name".into(),
        }
    }

    pub fn with_protocol(protocol: &dyn Protocol, nb: i32) -> Self {
        let mut g = Self::new();
        g.set_protocol(protocol, true);
        g.reservate(nb, true);
        g
    }

    pub fn set_sign_name(&mut self, name: &str) {
        self.sign_name = name.to_string();
    }

    pub fn sign_name(&self) -> &str {
        &self.sign_name
    }

    /// `SignValue` (`cxx:48-59`) — class name when no SignType.
    pub fn sign_value(&self, type_name: &str) -> String {
        if type_name.is_empty() {
            String::new()
        } else {
            type_name.to_string()
        }
    }

    pub fn set_protocol(&mut self, protocol: &dyn Protocol, enforce: bool) {
        let name = protocol.type_name().to_string();
        if !enforce && self.protocol_name.as_deref() == Some(name.as_str()) {
            return;
        }
        self.protocol_name = Some(name.clone());
        self.lib.clear();
        self.lib.add_protocol(&name, Arc::new(NullGeneralModule));
    }

    pub fn protocol_name(&self) -> Option<&str> {
        self.protocol_name.as_deref()
    }

    pub fn lib(&self) -> &GeneralLib {
        &self.lib
    }

    pub fn lib_mut(&mut self) -> &mut GeneralLib {
        &mut self.lib
    }

    pub fn reservate(&mut self, _nb: i32, _enforce: bool) {
        // HashMap grows on demand; capacity hint omitted.
    }

    pub fn clear_entities(&mut self) {
        self.ent_mod.clear();
    }

    /// `Select` (`cxx:111-130`).
    pub fn select(
        &mut self,
        type_name: &str,
        enforce: bool,
    ) -> Option<(Arc<dyn GeneralModule>, ClassNumber)> {
        if !enforce {
            if let Some((cn, m)) = self.ent_mod.get(type_name) {
                return Some((m.clone(), *cn));
            }
        }
        let selected = self.lib.select(type_name)?;
        self.ent_mod
            .insert(type_name.to_string(), (selected.1, selected.0.clone()));
        Some(selected)
    }

    /// Convenience: select by model entity number.
    pub fn select_entity(
        &mut self,
        model: &dyn InterfaceModel,
        ent: EntityId,
        enforce: bool,
    ) -> Option<(Arc<dyn GeneralModule>, ClassNumber)> {
        if ent <= 0 {
            return None;
        }
        let ty = model.type_name(ent);
        self.select(ty, enforce)
    }
}

/// Placeholder module when only a protocol name is known.
struct NullGeneralModule;

impl GeneralModule for NullGeneralModule {
    fn new_void(&self, _cn: ClassNumber) -> Option<EntityId> {
        None
    }
    fn copy_case(
        &self,
        _cn: ClassNumber,
        _ent_from: EntityId,
        _ent_to: EntityId,
        _tool: &mut dyn CopyCaseSink,
    ) {
    }
    fn label(&self) -> &str {
        "Null"
    }
}
