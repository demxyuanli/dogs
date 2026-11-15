//! `Transfer_ResultFromModel` / `Transfer_ResultFromTransient`.

use std::sync::{Arc, RwLock};

use crate::if_select::graph::EntityId;
use crate::if_select::session::model_copier::CheckIterator;

use super::binder::BinderHandle;
use super::process::TransientProcess;
use super::status::CheckStatus;

/// `Transfer_ResultFromTransient`.
pub struct ResultFromTransient {
    start: EntityId,
    binder: RwLock<Option<BinderHandle>>,
    subs: RwLock<Vec<Arc<ResultFromTransient>>>,
}

impl ResultFromTransient {
    pub fn new(start: EntityId, binder: Option<BinderHandle>) -> Arc<Self> {
        Arc::new(Self {
            start,
            binder: RwLock::new(binder),
            subs: RwLock::new(Vec::new()),
        })
    }

    pub fn start(&self) -> EntityId {
        self.start
    }

    pub fn set_start(&self, start: EntityId) {
        // start is immutable in struct; recreate via new for API parity callers.
        let _ = start;
    }

    pub fn binder(&self) -> Option<BinderHandle> {
        self.binder.read().ok().and_then(|b| b.clone())
    }

    pub fn set_binder(&self, binder: Option<BinderHandle>) {
        if let Ok(mut b) = self.binder.write() {
            *b = binder;
        }
    }

    pub fn has_result(&self) -> bool {
        self.binder()
            .map(|b| b.has_result())
            .unwrap_or(false)
    }

    pub fn check_status(&self) -> CheckStatus {
        self.binder()
            .map(|b| b.check_status())
            .unwrap_or(CheckStatus::CheckOK)
    }

    pub fn clear_subs(&self) {
        if let Ok(mut s) = self.subs.write() {
            s.clear();
        }
    }

    pub fn add_sub_result(&self, sub: Arc<ResultFromTransient>) {
        if let Ok(mut s) = self.subs.write() {
            s.push(sub);
        }
    }

    pub fn nb_sub_results(&self) -> i32 {
        self.subs.read().map(|s| s.len() as i32).unwrap_or(0)
    }

    pub fn sub_result(&self, num: i32) -> Option<Arc<ResultFromTransient>> {
        self.subs
            .read()
            .ok()
            .and_then(|s| s.get((num as usize).wrapping_sub(1)).cloned())
    }

    pub fn result_from_key(&self, key: EntityId) -> Option<Arc<ResultFromTransient>> {
        if self.start == key {
            return Some(Arc::new(Self {
                start: self.start,
                binder: RwLock::new(self.binder()),
                subs: RwLock::new(
                    self.subs
                        .read()
                        .map(|s| s.clone())
                        .unwrap_or_default(),
                ),
            }));
        }
        let subs = self.subs.read().ok()?;
        for sub in subs.iter() {
            if let Some(r) = sub.result_from_key(key) {
                return Some(r);
            }
        }
        None
    }

    /// `Fill` from TransientProcess — scopes UNPORTED (ComputeScopes empty in OCCT).
    pub fn fill(&self, tp: &TransientProcess) {
        let binder = tp.find(self.start);
        self.set_binder(binder);
    }

    pub fn strip(&self) {
        // Clear scope-related sub lists; keep binder.
        self.clear_subs();
    }

    pub fn fill_back(&self, tp: &TransientProcess) {
        if let Some(b) = self.binder() {
            tp.bind(self.start, b);
        }
        if let Ok(subs) = self.subs.read() {
            for sub in subs.iter() {
                sub.fill_back(tp);
            }
        }
    }
}

/// `Transfer_ResultFromModel`.
pub struct ResultFromModel {
    file_name: RwLock<String>,
    main: RwLock<Option<Arc<ResultFromTransient>>>,
    main_label: RwLock<String>,
    main_number: RwLock<i32>,
    check_status: RwLock<CheckStatus>,
}

impl ResultFromModel {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            file_name: RwLock::new(String::new()),
            main: RwLock::new(None),
            main_label: RwLock::new(String::new()),
            main_number: RwLock::new(0),
            check_status: RwLock::new(CheckStatus::CheckAny),
        })
    }

    pub fn fill(&self, tp: &TransientProcess, ent: EntityId) -> bool {
        let binder = tp.find(ent);
        let has = binder.as_ref().map(|b| b.has_result()).unwrap_or(false);
        let main = ResultFromTransient::new(ent, binder);
        main.fill(tp);
        if let Ok(mut m) = self.main.write() {
            *m = Some(main);
        }
        if let Ok(mut n) = self.main_number.write() {
            *n = ent;
        }
        if let Ok(mut l) = self.main_label.write() {
            *l = format!("#{ent}");
        }
        has
    }

    pub fn set_file_name(&self, name: &str) {
        if let Ok(mut f) = self.file_name.write() {
            *f = name.to_string();
        }
    }

    pub fn file_name(&self) -> String {
        self.file_name.read().map(|f| f.clone()).unwrap_or_default()
    }

    pub fn main_result(&self) -> Option<Arc<ResultFromTransient>> {
        self.main.read().ok().and_then(|m| m.clone())
    }

    pub fn set_main_result(&self, amain: Option<Arc<ResultFromTransient>>) {
        if let Ok(mut m) = self.main.write() {
            *m = amain;
        }
    }

    pub fn main_label(&self) -> String {
        self.main_label.read().map(|l| l.clone()).unwrap_or_default()
    }

    pub fn main_number(&self) -> i32 {
        self.main_number.read().map(|n| *n).unwrap_or(0)
    }

    pub fn has_result(&self) -> bool {
        self.main_result()
            .map(|m| m.has_result())
            .unwrap_or(false)
    }

    pub fn strip(&self, mode: i32) {
        if mode >= 11 {
            if let Ok(mut m) = self.main.write() {
                if let Some(ref main) = *m {
                    let start = main.start();
                    *m = Some(ResultFromTransient::new(start, None));
                }
            }
        } else if mode >= 10 {
            if let Some(main) = self.main_result() {
                main.clear_subs();
            }
        } else if let Some(main) = self.main_result() {
            main.strip();
        }
    }

    pub fn fill_back(&self, tp: &TransientProcess) {
        if let Some(main) = self.main_result() {
            main.fill_back(tp);
        }
    }

    pub fn result_from_key(&self, start: EntityId) -> Option<Arc<ResultFromTransient>> {
        self.main_result()?.result_from_key(start)
    }

    pub fn results(&self, mode: i32) -> Vec<Arc<ResultFromTransient>> {
        let mut out = Vec::new();
        let Some(m) = self.main_result() else {
            return out;
        };
        out.push(m.clone());
        if mode >= 1 {
            for i in 1..=m.nb_sub_results() {
                if let Some(s) = m.sub_result(i) {
                    out.push(s);
                    if mode >= 2 {
                        // deeper levels already nested in sub.result_from_key walks
                    }
                }
            }
        }
        out
    }

    pub fn transferred_list(&self, level: i32) -> Vec<EntityId> {
        self.results(level)
            .into_iter()
            .filter(|r| r.has_result())
            .map(|r| r.start())
            .collect()
    }

    pub fn check_list(&self, _failsonly: bool, _level: i32) -> CheckIterator {
        let mut ch = CheckIterator::default();
        if let Some(m) = self.main_result() {
            if let Some(b) = m.binder() {
                for f in b.fails() {
                    ch.add_fail(&f);
                }
                ch.warnings.extend(b.warnings());
            }
        }
        ch
    }

    pub fn check_status(&self) -> CheckStatus {
        *self
            .check_status
            .read()
            .unwrap_or_else(|e| e.into_inner())
    }

    pub fn compute_check_status(&self, enforce: bool) -> CheckStatus {
        if !enforce {
            let cur = self.check_status();
            if cur != CheckStatus::CheckAny {
                return cur;
            }
        }
        let st = if let Some(m) = self.main_result() {
            m.check_status()
        } else {
            CheckStatus::CheckOK
        };
        if let Ok(mut c) = self.check_status.write() {
            *c = st;
        }
        st
    }

    /// `ComputeCheckStatus` numeric form used by older callers.
    pub fn compute_check_status_i32(&self, _failsonly: bool) -> i32 {
        match self.compute_check_status(true) {
            CheckStatus::CheckFail => 2,
            CheckStatus::CheckWarning => 1,
            _ => 0,
        }
    }

    pub fn checked_list(&self, with_check: CheckStatus, _result: bool) -> Vec<EntityId> {
        let Some(m) = self.main_result() else {
            return Vec::new();
        };
        let st = m.check_status();
        let ok = match with_check {
            CheckStatus::CheckAny => true,
            CheckStatus::CheckOK => st == CheckStatus::CheckOK,
            CheckStatus::CheckWarning => st == CheckStatus::CheckWarning,
            CheckStatus::CheckFail => st == CheckStatus::CheckFail,
            CheckStatus::CheckMessage => {
                st == CheckStatus::CheckWarning || st == CheckStatus::CheckFail
            }
            CheckStatus::CheckNoFail | CheckStatus::CheckNo => {
                st == CheckStatus::CheckOK || st == CheckStatus::CheckWarning
            }
        };
        if ok {
            vec![m.start()]
        } else {
            Vec::new()
        }
    }
}

impl Default for ResultFromModel {
    fn default() -> Self {
        Self {
            file_name: RwLock::new(String::new()),
            main: RwLock::new(None),
            main_label: RwLock::new(String::new()),
            main_number: RwLock::new(0),
            check_status: RwLock::new(CheckStatus::CheckAny),
        }
    }
}
