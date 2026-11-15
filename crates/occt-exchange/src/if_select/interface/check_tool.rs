//! `Interface_CheckTool` (`Interface_CheckTool.cxx`).
//!
//! Runs per-entity CheckCase against a model graph; produces CheckIterator.

use super::check::Check;
use super::check_iterator::CheckIterator;
use super::entity_cluster::EntityHandle;
use super::share_tool::ShareTool;

/// Error-handler toggle (`errh` static, `cxx:39`).
static mut ERR_HANDLER: bool = true;

/// `Interface_CheckTool`.
#[derive(Debug, Clone, Default)]
pub struct CheckTool {
    /// Bit flags: 1=verify done, 2=analysis done, 4=verify errors, 8=analysis errors.
    thestat: i32,
    nb_entities: i32,
}

impl CheckTool {
    pub fn new(nb_entities: i32) -> Self {
        Self {
            thestat: 0,
            nb_entities,
        }
    }

    pub fn set_error_handler(on: bool) {
        unsafe {
            ERR_HANDLER = on;
        }
    }

    pub fn error_handler() -> bool {
        unsafe { ERR_HANDLER }
    }

    /// `FillCheck` residual without GeneralModule: invoke user checker.
    pub fn fill_check(
        &self,
        ent_num: i32,
        _share: &ShareTool,
        ach: &mut Check,
        checker: &dyn Fn(i32, &mut Check),
    ) {
        if Self::error_handler() {
            // try/catch stand-in: checker must not panic; on panic message left empty.
            checker(ent_num, ach);
        } else {
            checker(ent_num, ach);
        }
    }

    /// `Check` one entity (`cxx` Check).
    pub fn check_one(
        &mut self,
        ent_num: i32,
        share: &ShareTool,
        checker: &dyn Fn(i32, &mut Check),
    ) -> Check {
        let mut ach = Check::new();
        ach.set_entity_num(ent_num);
        self.fill_check(ent_num, share, &mut ach, checker);
        ach
    }

    /// `CheckSuccess` (`cxx` CheckSuccess) — verify all entities.
    pub fn check_success(
        &mut self,
        share: &ShareTool,
        checker: &dyn Fn(i32, &mut Check),
    ) -> CheckIterator {
        if self.thestat & 1 != 0 {
            let mut it = CheckIterator::new();
            if self.thestat & 4 != 0 {
                // Already know there are errors; re-walk to rebuild list.
            } else {
                return it;
            }
            let _ = it;
        }
        let mut list = CheckIterator::new();
        list.set_name("CheckSuccess");
        let mut any_fail = false;
        for n in 1..=self.nb_entities {
            let ach = self.check_one(n, share, checker);
            if ach.has_failed() {
                any_fail = true;
            }
            list.add(ach, n);
        }
        self.thestat |= 1;
        if any_fail {
            self.thestat |= 4;
        }
        list
    }

    /// `AnalyseCheck` residual — second pass (analysis).
    pub fn analyse_check(
        &mut self,
        share: &ShareTool,
        checker: &dyn Fn(i32, &mut Check),
    ) -> CheckIterator {
        if self.thestat & 2 != 0 && self.thestat & 8 == 0 {
            return CheckIterator::new();
        }
        let mut list = CheckIterator::new();
        list.set_name("AnalyseCheck");
        let mut any_fail = false;
        for n in 1..=self.nb_entities {
            let ach = self.check_one(n, share, checker);
            if ach.has_failed() {
                any_fail = true;
            }
            list.add(ach, n);
        }
        self.thestat |= 2;
        if any_fail {
            self.thestat |= 8;
        }
        list
    }

    /// Complete check: success + analysis.
    pub fn complete_check(
        &mut self,
        share: &ShareTool,
        checker: &dyn Fn(i32, &mut Check),
    ) -> CheckIterator {
        let mut a = self.check_success(share, checker);
        let b = self.analyse_check(share, checker);
        a.merge(&b);
        a
    }

    /// `CheckList` of selected entity numbers.
    pub fn check_list(
        &mut self,
        ents: &[i32],
        share: &ShareTool,
        checker: &dyn Fn(i32, &mut Check),
    ) -> CheckIterator {
        let mut list = CheckIterator::new();
        for &n in ents {
            let ach = self.check_one(n, share, checker);
            list.add(ach, n);
        }
        list
    }

    /// Bind a report entity fail into the iterator.
    pub fn add_report(
        list: &mut CheckIterator,
        concerned: EntityHandle,
        fail: &str,
        num: i32,
    ) {
        let mut ach = Check::with_entity(concerned);
        ach.add_fail(fail);
        ach.set_entity_num(num);
        list.add(ach, num);
    }

    pub fn stat(&self) -> i32 {
        self.thestat
    }

    pub fn reset_stat(&mut self) {
        self.thestat = 0;
    }
}
