//! `STEPCAFControl_ExternFile` (`STEPCAFControl_ExternFile.hxx` / `.cxx`).

use std::sync::{Arc, Mutex};

use crate::if_select::enums::ReturnStatus;
use crate::xs_control::XsWorkSession;

/// Auxiliary container for data from translating an external STEP file.
#[derive(Clone)]
pub struct ExternFile {
    pub ws: Option<Arc<Mutex<XsWorkSession>>>,
    pub load_status: ReturnStatus,
    pub transfer_status: bool,
    pub write_status: ReturnStatus,
    pub name: String,
    /// XCAF label index produced by transfer (`TDF_Label`); `None` = null.
    pub label: Option<usize>,
}

impl std::fmt::Debug for ExternFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ExternFile")
            .field("load_status", &self.load_status)
            .field("transfer_status", &self.transfer_status)
            .field("write_status", &self.write_status)
            .field("name", &self.name)
            .field("label", &self.label)
            .field("ws", &self.ws.as_ref().map(|_| "<XsWorkSession>"))
            .finish()
    }
}

impl ExternFile {
    /// `STEPCAFControl_ExternFile()` (`cxx` empty ctor).
    pub fn new() -> Self {
        Self {
            ws: None,
            load_status: ReturnStatus::RetVoid,
            transfer_status: false,
            write_status: ReturnStatus::RetVoid,
            name: String::new(),
            label: None,
        }
    }

    pub fn set_ws(&mut self, ws: Option<Arc<Mutex<XsWorkSession>>>) {
        self.ws = ws;
    }

    pub fn get_ws(&self) -> Option<Arc<Mutex<XsWorkSession>>> {
        self.ws.clone()
    }

    pub fn set_load_status(&mut self, stat: ReturnStatus) {
        self.load_status = stat;
    }

    pub fn get_load_status(&self) -> ReturnStatus {
        self.load_status
    }

    pub fn set_transfer_status(&mut self, is_ok: bool) {
        self.transfer_status = is_ok;
    }

    pub fn get_transfer_status(&self) -> bool {
        self.transfer_status
    }

    pub fn set_write_status(&mut self, stat: ReturnStatus) {
        self.write_status = stat;
    }

    pub fn get_write_status(&self) -> ReturnStatus {
        self.write_status
    }

    pub fn set_name(&mut self, name: impl Into<String>) {
        self.name = name.into();
    }

    pub fn get_name(&self) -> &str {
        &self.name
    }

    pub fn set_label(&mut self, label: Option<usize>) {
        self.label = label;
    }

    pub fn get_label(&self) -> Option<usize> {
        self.label
    }
}

impl Default for ExternFile {
    fn default() -> Self {
        Self::new()
    }
}
