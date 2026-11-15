//! `Interface_CheckIterator` (`Interface_CheckIterator.cxx`).

use crate::transfer::status::CheckStatus;

use super::check::Check;

/// Ordered checks with model entity numbers (`cxx:30-150+`).
#[derive(Debug, Clone, Default)]
pub struct CheckIterator {
    pub name: String,
    list: Vec<Check>,
    nums: Vec<i32>,
    /// Cursor; negative of last passed number used as optim (`thecurr`).
    curr: i32,
    pos: usize,
}

impl CheckIterator {
    pub fn new() -> Self {
        let mut s = Self::default();
        s.clear();
        s
    }

    pub fn with_name(name: &str) -> Self {
        let mut s = Self::new();
        s.set_name(name);
        s
    }

    pub fn set_name(&mut self, name: &str) {
        self.name = if name.is_empty() {
            String::new()
        } else {
            name.to_string()
        };
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn clear(&mut self) {
        self.list.clear();
        self.nums.clear();
        self.curr = 1;
        self.pos = 0;
    }

    pub fn merge(&mut self, other: &CheckIterator) {
        for (i, ch) in other.list.iter().enumerate() {
            self.add(ch.clone(), other.nums.get(i).copied().unwrap_or(0));
        }
    }

    /// `Add` (`cxx:98-150`).
    pub fn add(&mut self, ach: Check, num: i32) {
        if ach.nb_warnings() + ach.nb_fails() == 0 {
            return;
        }
        let mut nm = num;
        if num <= 0 {
            if let Some(n) = ach.entity_num() {
                nm = n;
            } else if ach.has_entity() {
                nm = -1;
            }
        }
        if nm >= 0 && nm <= -self.curr {
            let mut numpos = 0usize;
            for i in (0..self.list.len()).rev() {
                if self.nums[i] == nm {
                    numpos = i + 1;
                    break;
                }
            }
            if numpos > 0 && nm >= 0 {
                self.list[numpos - 1].get_messages(&ach);
            } else {
                self.list.push(ach);
                self.nums.push(nm);
            }
        } else {
            self.list.push(ach);
            self.nums.push(nm);
            self.curr = -nm;
        }
    }

    pub fn start(&mut self) {
        self.pos = 0;
    }

    pub fn more(&self) -> bool {
        self.pos < self.list.len()
    }

    pub fn next(&mut self) {
        self.pos += 1;
    }

    pub fn value(&self) -> Option<&Check> {
        self.list.get(self.pos)
    }

    pub fn number(&self) -> i32 {
        self.nums.get(self.pos).copied().unwrap_or(0)
    }

    pub fn nb_checks(&self) -> usize {
        self.list.len()
    }

    pub fn check(&self, num: usize) -> Option<&Check> {
        self.list.get(num.checked_sub(1)?)
    }

    /// Status over all checks (`IsEmpty` / Complies residual).
    pub fn status(&self) -> CheckStatus {
        let mut any_fail = false;
        let mut any_warn = false;
        for c in &self.list {
            if c.has_failed() {
                any_fail = true;
            }
            if c.has_warnings() {
                any_warn = true;
            }
        }
        if any_fail {
            CheckStatus::CheckFail
        } else if any_warn {
            CheckStatus::CheckWarning
        } else {
            CheckStatus::CheckOK
        }
    }

    pub fn is_empty(&self, failsonly: bool) -> bool {
        for c in &self.list {
            if c.has_failed() {
                return false;
            }
            if !failsonly && c.has_warnings() {
                return false;
            }
        }
        true
    }

    /// Collect checks matching status.
    pub fn extract(&self, status: CheckStatus) -> Self {
        let mut out = Self::with_name(&self.name);
        for (i, c) in self.list.iter().enumerate() {
            if c.complies(status) {
                out.list.push(c.clone());
                out.nums.push(self.nums[i]);
            }
        }
        out
    }

    pub fn checks(&self) -> &[Check] {
        &self.list
    }

    pub fn numbers(&self) -> &[i32] {
        &self.nums
    }
}
