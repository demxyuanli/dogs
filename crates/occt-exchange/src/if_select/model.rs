//! `Interface_InterfaceModel` / `Interface_Protocol` faces used by IFSelect.
//!
//! Kept minimal so WorkSession / Selection / Signature can compile without the
//! full Interface package.

use std::any::Any;
use std::sync::Arc;

/// `Interface_Protocol` — tag + dynamic type name service.
pub trait Protocol: Send + Sync {
    fn type_name(&self) -> &str;
    fn as_any(&self) -> &dyn Any;
}

/// Minimal model table for selection / signature / I/O.
pub trait InterfaceModel: Send + Sync {
    /// `NbEntities`.
    fn nb_entities(&self) -> i32;

    /// Dynamic / class type name for entity `num` (1-based).
    fn type_name(&self, num: i32) -> &str;

    /// `IsErrorEntity`.
    fn is_error_entity(&self, num: i32) -> bool {
        let _ = num;
        false
    }

    /// `IsUnknownEntity`.
    fn is_unknown_entity(&self, num: i32) -> bool {
        let _ = num;
        false
    }

    /// `IsRedefinedContent` (unloaded).
    fn is_redefined_content(&self, num: i32) -> bool {
        let _ = num;
        false
    }

    /// `GeneralModule::FillShared` stand-in — shared entity numbers (1-based).
    ///
    /// Default empty; STEP/IGES models override when GeneralModule is wired.
    /// Used by `Interface_Graph::Shareds` / `Evaluate` (`Interface_Graph.cxx:205-228`).
    fn fill_shared(&self, num: i32) -> Vec<i32> {
        let _ = num;
        Vec::new()
    }

    /// `CategoryNumber`; 0 unknown.
    fn category_number(&self, num: i32) -> i32 {
        let _ = num;
        0
    }

    /// Load-time fail count for entity (`Check(num, true)->NbFails`).
    fn load_fail_count(&self, num: i32) -> i32 {
        let _ = num;
        0
    }

    /// Load-time warning count.
    fn load_warn_count(&self, num: i32) -> i32 {
        let _ = num;
        0
    }

    /// Data-time fail count (`Check(num, false)`).
    fn data_fail_count(&self, num: i32) -> i32 {
        let _ = num;
        0
    }

    /// Data-time warning count.
    fn data_warn_count(&self, num: i32) -> i32 {
        let _ = num;
        0
    }

    fn as_any(&self) -> &dyn Any;
}

/// Empty model placeholder.
#[derive(Debug, Default, Clone)]
pub struct EmptyModel;

impl InterfaceModel for EmptyModel {
    fn nb_entities(&self) -> i32 {
        0
    }

    fn type_name(&self, _num: i32) -> &str {
        ""
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// Named protocol tag.
#[derive(Debug, Clone)]
pub struct NamedProtocol {
    name: String,
}

impl NamedProtocol {
    pub fn new(name: impl Into<String>) -> Self {
        Self { name: name.into() }
    }
}

impl Protocol for NamedProtocol {
    fn type_name(&self) -> &str {
        &self.name
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

pub type ModelHandle = Arc<dyn InterfaceModel>;
pub type ProtocolHandle = Arc<dyn Protocol>;
