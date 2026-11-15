//! `TransferBRep_TransferResultInfo` (`TransferBRep_TransferResultInfo.cxx`).

use crate::transfer::binder::Binder;
use crate::transfer::status::CheckStatus;

/// Counters filled by `TransferBRep::TransferResultInfo` / `FillInfo`.
#[derive(Debug, Clone, Default)]
pub struct TransferResultInfo {
    pub result: i32,
    pub result_warning: i32,
    pub result_fail: i32,
    pub result_warning_fail: i32,
    pub no_result: i32,
    pub no_result_warning: i32,
    pub no_result_fail: i32,
    pub no_result_warning_fail: i32,
}

impl TransferResultInfo {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        *self = Self::default();
    }

    /// `FillInfo` (`TransferBRep.cxx:258-306`).
    pub fn fill_from_binder(&mut self, binder: &dyn Binder) {
        let has = binder.has_result();
        let st = binder.check_status();
        let warn = matches!(st, CheckStatus::CheckWarning);
        let fail = matches!(st, CheckStatus::CheckFail);
        // OCCT Check can be both warning and fail via HasWarnings && HasFailed;
        // our CheckStatus is a single enum — treat Fail as fail-only unless
        // warnings() is also non-empty.
        let has_warn = !binder.warnings().is_empty() || warn;
        let has_fail = !binder.fails().is_empty() || fail;
        if has {
            if has_warn && has_fail {
                self.result_warning_fail += 1;
            } else if has_warn {
                self.result_warning += 1;
            } else if has_fail {
                self.result_fail += 1;
            } else {
                self.result += 1;
            }
        } else if has_warn && has_fail {
            self.no_result_warning_fail += 1;
        } else if has_warn {
            self.no_result_warning += 1;
        } else if has_fail {
            self.no_result_fail += 1;
        } else {
            self.no_result += 1;
        }
    }
}
