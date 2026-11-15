//! `IFSelect_ModelCopier` (`IFSelect_ModelCopier.cxx`).

use std::sync::Arc;

use crate::if_select::io::{ContextWrite, ShareOut, WorkLibrary};
use crate::if_select::model::{InterfaceModel, Protocol};

/// Check list stand-in (`Interface_CheckIterator`).
#[derive(Debug, Default, Clone)]
pub struct CheckIterator {
    pub name: String,
    pub fails: Vec<String>,
}

impl CheckIterator {
    pub fn set_name(&mut self, name: &str) {
        self.name = name.to_string();
    }
}

/// Applied file modifiers handle (`IFSelect_AppliedModifiers` stand-in).
pub type AppliedModifiers = ();

/// `IFSelect_ModelCopier`.
pub struct ModelCopier {
    file_models: Vec<Option<Arc<dyn InterfaceModel>>>,
    file_names: Vec<String>,
    applieds: Vec<Option<AppliedModifiers>>,
    share_out: Option<ShareOut>,
    remain: Vec<i32>,
    sent_files: Option<Vec<String>>,
}

impl Default for ModelCopier {
    fn default() -> Self {
        Self::new()
    }
}

impl ModelCopier {
    pub fn new() -> Self {
        Self {
            file_models: Vec::new(),
            file_names: Vec::new(),
            applieds: Vec::new(),
            share_out: None,
            remain: Vec::new(),
            sent_files: None,
        }
    }

    pub fn set_share_out(&mut self, sho: ShareOut) {
        self.share_out = Some(sho);
    }

    pub fn clear_result(&mut self) {
        self.file_models.clear();
        self.file_names.clear();
        self.applieds.clear();
        self.remain.clear();
    }

    pub fn add_file(&mut self, filename: &str, content: Arc<dyn InterfaceModel>) -> bool {
        if !filename.is_empty() && self.file_names.iter().any(|n| n == filename) {
            return false;
        }
        self.file_names.push(filename.to_string());
        self.file_models.push(Some(content));
        self.applieds.push(None);
        true
    }

    pub fn name_file(&mut self, num: i32, filename: &str) -> bool {
        let nb = self.file_names.len() as i32;
        if num <= 0 || num > nb {
            return false;
        }
        if !filename.is_empty() && self.file_names.iter().any(|n| n == filename) {
            return false;
        }
        self.file_names[(num - 1) as usize] = filename.to_string();
        true
    }

    pub fn clear_file(&mut self, num: i32) -> bool {
        let nb = self.file_names.len() as i32;
        if num <= 0 || num > nb {
            return false;
        }
        self.file_names[(num - 1) as usize].clear();
        true
    }

    pub fn set_applied_modifiers(&mut self, num: i32, applied: AppliedModifiers) -> bool {
        let nb = self.applieds.len() as i32;
        if num <= 0 || num > nb {
            return false;
        }
        self.applieds[(num - 1) as usize] = Some(applied);
        true
    }

    pub fn clear_applied_modifiers(&mut self, num: i32) -> bool {
        let nb = self.applieds.len() as i32;
        if num <= 0 || num > nb {
            return false;
        }
        self.applieds[(num - 1) as usize] = None;
        true
    }

    pub fn nb_files(&self) -> i32 {
        self.file_names.len() as i32
    }

    pub fn file_name(&self, num: i32) -> &str {
        self.file_names
            .get((num as usize).wrapping_sub(1))
            .map(|s| s.as_str())
            .unwrap_or("")
    }

    pub fn file_model(&self, num: i32) -> Option<Arc<dyn InterfaceModel>> {
        self.file_models
            .get((num as usize).wrapping_sub(1))
            .and_then(|m| m.clone())
    }

    pub fn begin_sent_files(&mut self, record: bool) {
        if let Some(ref mut sho) = self.share_out {
            sho.clear_result(true);
        }
        if record {
            self.sent_files = Some(Vec::new());
        } else {
            self.sent_files = None;
        }
    }

    pub fn add_sent_file(&mut self, filename: &str) {
        if let Some(ref mut list) = self.sent_files {
            list.push(filename.to_string());
        }
    }

    pub fn sent_files(&self) -> Option<&[String]> {
        self.sent_files.as_deref()
    }

    /// `Copy` — ShareOutResult evaluation UNPORTED without CopyTool.
    pub fn copy(&mut self, _wl: &dyn WorkLibrary, _protocol: &dyn Protocol) -> CheckIterator {
        let mut checks = CheckIterator::default();
        checks.set_name("X-STEP WorkSession : Split Copy (no Write)");
        // UNPORTED: ShareOutResult Evaluate + CopiedModel (ModelCopier.cxx:141-188)
        checks
    }

    /// `SendCopied` (`cxx:193+`) — write memorized models.
    pub fn send_copied(
        &mut self,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
    ) -> CheckIterator {
        let mut checks = CheckIterator::default();
        let nb = self.nb_files();
        for i in 1..=nb {
            let name = self.file_name(i).to_string();
            if name.is_empty() {
                continue;
            }
            if let Some(model) = self.file_model(i) {
                let mut ctx = ContextWrite::new(model, protocol.clone(), &name, Vec::new());
                let ok = wl.write_file(&mut ctx);
                if !ok {
                    checks.fails.push(format!("write failed: {name}"));
                }
                self.add_sent_file(&name);
            }
        }
        self.clear_result();
        checks.set_name("X-STEP WorkSession : Split Send already copied");
        checks
    }
}
