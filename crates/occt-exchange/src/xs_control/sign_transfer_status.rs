//! `XSControl_SignTransferStatus` (`XSControl_SignTransferStatus.cxx`).

use std::sync::{Arc, Mutex};

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;
use crate::if_select::signature::Signature;
use crate::transfer::binder::Binder;
use crate::transfer::process::TransientProcess;
use crate::transfer::status::{CheckStatus, StatusExec};

use super::transfer_reader::TransferReader;

static THEMES: Mutex<String> = Mutex::new(String::new());

/// `XSControl_SignTransferStatus`.
pub struct SignTransferStatus {
    name: String,
    reader: Option<Arc<TransferReader>>,
    map: Option<Arc<TransientProcess>>,
}

impl SignTransferStatus {
    /// `XSControl_SignTransferStatus()` (`cxx:34-37`).
    pub fn new() -> Self {
        Self {
            name: "Transfer Status".into(),
            reader: None,
            map: None,
        }
    }

    /// `XSControl_SignTransferStatus(TR)` (`cxx:39-44`).
    pub fn with_reader(tr: Arc<TransferReader>) -> Self {
        let mut s = Self::new();
        s.reader = Some(tr);
        s
    }

    pub fn set_reader(&mut self, tr: Option<Arc<TransferReader>>) {
        self.reader = tr;
    }

    pub fn set_map(&mut self, tp: Option<Arc<TransientProcess>>) {
        self.map = tp;
    }

    pub fn map(&self) -> Option<Arc<TransientProcess>> {
        self.map.clone()
    }

    pub fn reader(&self) -> Option<Arc<TransferReader>> {
        self.reader.clone()
    }
}

impl Default for SignTransferStatus {
    fn default() -> Self {
        Self::new()
    }
}

/// `BinderStatus` (`cxx:71-99`).
fn binder_status(binder: Option<&dyn Binder>) -> i32 {
    let Some(binder) = binder else {
        return 0;
    };
    let cst = binder.check_status();
    let est = binder.status_exec();
    let res = binder.has_result();
    if matches!(est, StatusExec::Run | StatusExec::Loop) {
        return 20;
    }
    match cst {
        CheckStatus::CheckOK => {
            if res {
                11
            } else {
                1
            }
        }
        CheckStatus::CheckWarning => {
            if res {
                12
            } else {
                2
            }
        }
        CheckStatus::CheckFail => {
            if res {
                13
            } else {
                3
            }
        }
        _ => 0,
    }
}

impl Signature for SignTransferStatus {
    fn name(&self) -> &str {
        &self.name
    }

    /// `Value` (`cxx:101-174`).
    fn value(&self, ent: EntityId, _model: &dyn InterfaceModel) -> String {
        if ent <= 0 {
            return String::new();
        }
        let tp = if let Some(m) = &self.map {
            Some(m.clone())
        } else if let Some(tr) = &self.reader {
            tr.transient_process()
        } else {
            None
        };
        let Some(tp) = tp else {
            return String::new();
        };
        let binder = tp.find(ent);
        let stat = binder_status(binder.as_deref());
        if stat <= 1 {
            return String::new();
        }
        if stat == 2 {
            return "Warning".into();
        }
        if stat == 3 {
            return "Fail".into();
        }
        if stat == 20 {
            return "Fail on run".into();
        }
        let mut themes = THEMES.lock().unwrap_or_else(|e| e.into_inner());
        themes.clear();
        if stat > 10 {
            let mut bnd = binder;
            let mut hasres = false;
            while let Some(b) = bnd {
                if !matches!(b.status(), crate::transfer::status::StatusResult::Void) {
                    if !hasres {
                        themes.push_str("Result:");
                    } else {
                        themes.push(',');
                    }
                    themes.push_str(b.result_type_name());
                    hasres = true;
                }
                bnd = b.next_result();
            }
            if stat == 12 {
                themes.push_str("/Warning");
            }
            if stat == 13 {
                themes.push_str("/Fail");
            }
        }
        themes.clone()
    }
}
