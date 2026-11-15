//! `Interface_Check` (`Interface_Check.cxx`).

use std::sync::Arc;

use crate::transfer::status::CheckStatus;

use super::msg::Msg;

/// One fail/warning/info pair (final + original forms).
#[derive(Debug, Clone, Default)]
struct MsgPair {
    final_form: String,
    original: String,
}

/// `Interface_Check` — fail / warning / info lists bound to an optional entity.
#[derive(Debug, Clone, Default)]
pub struct Check {
    fails: Vec<MsgPair>,
    warnings: Vec<MsgPair>,
    infos: Vec<MsgPair>,
    /// Bound entity (`Standard_Transient`); stored as opaque Arc.
    entity: Option<Arc<dyn std::any::Any + Send + Sync>>,
    /// Numeric entity id when known (model Number).
    entity_num: Option<i32>,
}

impl Check {
    /// Empty check (`cxx:29`).
    pub fn new() -> Self {
        Self::default()
    }

    /// Check bound to an entity (`cxx:33-36`).
    pub fn with_entity(ent: Arc<dyn std::any::Any + Send + Sync>) -> Self {
        Self {
            entity: Some(ent),
            ..Default::default()
        }
    }

    pub fn send_fail(&mut self, msg: &Msg) {
        self.add_fail_msg(msg);
    }

    pub fn add_fail(&mut self, mess: &str) {
        if mess.is_empty() {
            return;
        }
        self.fails.push(MsgPair {
            final_form: mess.to_string(),
            original: mess.to_string(),
        });
    }

    pub fn add_fail_orig(&mut self, mess: &str, orig: &str) {
        if mess.is_empty() {
            return;
        }
        let original = if orig.is_empty() {
            mess.to_string()
        } else {
            orig.to_string()
        };
        self.fails.push(MsgPair {
            final_form: mess.to_string(),
            original,
        });
    }

    pub fn add_fail_msg(&mut self, msg: &Msg) {
        if msg.is_edited() {
            self.add_fail_orig(msg.value(), msg.original());
        } else {
            self.add_fail(msg.value());
        }
    }

    pub fn has_failed(&self) -> bool {
        !self.fails.is_empty()
    }

    pub fn nb_fails(&self) -> usize {
        self.fails.len()
    }

    /// 1-based Fail message (`cxx:129-137`).
    pub fn fail(&self, num: usize, final_form: bool) -> Option<&str> {
        let p = self.fails.get(num.checked_sub(1)?)?;
        Some(if final_form {
            p.final_form.as_str()
        } else {
            p.original.as_str()
        })
    }

    pub fn fails(&self, final_form: bool) -> Vec<String> {
        self.fails
            .iter()
            .map(|p| {
                if final_form {
                    p.final_form.clone()
                } else {
                    p.original.clone()
                }
            })
            .collect()
    }

    pub fn send_warning(&mut self, msg: &Msg) {
        self.add_warning_msg(msg);
    }

    pub fn add_warning(&mut self, mess: &str) {
        if mess.is_empty() {
            return;
        }
        self.warnings.push(MsgPair {
            final_form: mess.to_string(),
            original: mess.to_string(),
        });
    }

    pub fn add_warning_orig(&mut self, mess: &str, orig: &str) {
        if mess.is_empty() {
            return;
        }
        let original = if orig.is_empty() {
            mess.to_string()
        } else {
            orig.to_string()
        };
        self.warnings.push(MsgPair {
            final_form: mess.to_string(),
            original,
        });
    }

    pub fn add_warning_msg(&mut self, msg: &Msg) {
        if msg.is_edited() {
            self.add_warning_orig(msg.value(), msg.original());
        } else {
            self.add_warning(msg.value());
        }
    }

    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }

    pub fn nb_warnings(&self) -> usize {
        self.warnings.len()
    }

    pub fn warning(&self, num: usize, final_form: bool) -> Option<&str> {
        let p = self.warnings.get(num.checked_sub(1)?)?;
        Some(if final_form {
            p.final_form.as_str()
        } else {
            p.original.as_str()
        })
    }

    pub fn warnings(&self, final_form: bool) -> Vec<String> {
        self.warnings
            .iter()
            .map(|p| {
                if final_form {
                    p.final_form.clone()
                } else {
                    p.original.clone()
                }
            })
            .collect()
    }

    pub fn send_msg(&mut self, msg: &Msg) {
        let mess = msg.value().to_string();
        let orig = if msg.is_edited() {
            msg.original().to_string()
        } else {
            mess.clone()
        };
        self.infos.push(MsgPair {
            final_form: mess,
            original: orig,
        });
    }

    pub fn nb_info_msgs(&self) -> usize {
        self.infos.len()
    }

    pub fn info_msg(&self, num: usize, final_form: bool) -> Option<&str> {
        let p = self.infos.get(num.checked_sub(1)?)?;
        Some(if final_form {
            p.final_form.as_str()
        } else {
            p.original.as_str()
        })
    }

    pub fn info_msgs(&self, final_form: bool) -> Vec<String> {
        self.infos
            .iter()
            .map(|p| {
                if final_form {
                    p.final_form.clone()
                } else {
                    p.original.clone()
                }
            })
            .collect()
    }

    /// `Status` (`cxx:345-356`).
    pub fn status(&self) -> CheckStatus {
        if !self.fails.is_empty() {
            CheckStatus::CheckFail
        } else if !self.warnings.is_empty() {
            CheckStatus::CheckWarning
        } else {
            CheckStatus::CheckOK
        }
    }

    /// `Complies(status)` (`cxx:360-382`).
    pub fn complies(&self, status: CheckStatus) -> bool {
        let nof = self.fails.is_empty();
        let now = self.warnings.is_empty();
        match status {
            CheckStatus::CheckOK => nof && now,
            CheckStatus::CheckWarning => nof && !now,
            CheckStatus::CheckFail => !nof,
            CheckStatus::CheckAny => true,
            CheckStatus::CheckMessage => !nof || !now,
            CheckStatus::CheckNoFail | CheckStatus::CheckNo => nof,
        }
    }

    /// `Complies(mess, incl, status)` (`cxx:386-454`).
    pub fn complies_mess(&self, mess: &str, incl: i32, status: CheckStatus) -> bool {
        if mess.is_empty() {
            return false;
        }
        let match_one = |ames: &str| -> bool {
            if incl == 0 {
                mess == ames
            } else if incl < 0 {
                ames.contains(mess) || mess.contains(mess)
            } else {
                mess.contains(ames)
            }
        };
        if matches!(status, CheckStatus::CheckWarning | CheckStatus::CheckAny) {
            for i in (1..=self.nb_warnings()).rev() {
                if let Some(ames) = self.warning(i, true) {
                    if match_one(ames) {
                        return true;
                    }
                }
            }
        }
        if matches!(status, CheckStatus::CheckFail | CheckStatus::CheckAny) {
            for i in (1..=self.nb_fails()).rev() {
                if let Some(ames) = self.fail(i, true) {
                    if match_one(ames) {
                        return true;
                    }
                }
            }
        }
        false
    }

    pub fn has_entity(&self) -> bool {
        self.entity.is_some()
    }

    pub fn entity(&self) -> Option<&Arc<dyn std::any::Any + Send + Sync>> {
        self.entity.as_ref()
    }

    pub fn entity_num(&self) -> Option<i32> {
        self.entity_num
    }

    pub fn set_entity_num(&mut self, num: i32) {
        self.entity_num = Some(num);
    }

    pub fn clear(&mut self) {
        self.fails.clear();
        self.warnings.clear();
        self.infos.clear();
        self.entity = None;
        self.entity_num = None;
    }

    pub fn clear_fails(&mut self) {
        self.fails.clear();
    }

    pub fn clear_warnings(&mut self) {
        self.warnings.clear();
    }

    pub fn clear_info_msgs(&mut self) {
        self.infos.clear();
    }

    /// `Remove` (`cxx:509-574`) — simplified string match on final forms.
    pub fn remove(&mut self, mess: &str, incl: i32, status: CheckStatus) -> bool {
        if mess.is_empty() {
            return false;
        }
        let mut res = false;
        let match_one = |ames: &str| -> bool {
            if incl == 0 {
                mess == ames
            } else if incl < 0 {
                ames.contains(mess)
            } else {
                mess.contains(ames)
            }
        };
        if matches!(status, CheckStatus::CheckWarning | CheckStatus::CheckAny) {
            let mut i = self.warnings.len();
            while i > 0 {
                if match_one(&self.warnings[i - 1].final_form) {
                    self.warnings.remove(i - 1);
                    res = true;
                }
                i -= 1;
            }
        }
        if matches!(status, CheckStatus::CheckFail | CheckStatus::CheckAny) {
            let mut i = self.fails.len();
            while i > 0 {
                if match_one(&self.fails[i - 1].final_form) {
                    self.fails.remove(i - 1);
                    res = true;
                }
                i -= 1;
            }
        }
        res
    }

    /// `Mend` (`cxx:578-662`).
    pub fn mend(&mut self, pref: &str, num: i32) -> bool {
        if pref.len() == 2 {
            match pref.as_bytes() {
                b"FM" => return self.mend("Mended", num),
                b"CA" => {
                    self.clear();
                    return true;
                }
                b"CW" => {
                    if num == 0 {
                        self.clear_warnings();
                        return true;
                    }
                    if num < 0 || num as usize > self.nb_warnings() {
                        return false;
                    }
                    self.warnings.remove((num as usize) - 1);
                    return true;
                }
                b"CF" => {
                    if num == 0 {
                        self.clear_fails();
                        return true;
                    }
                    if num < 0 || num as usize > self.nb_fails() {
                        return false;
                    }
                    self.fails.remove((num as usize) - 1);
                    return true;
                }
                _ => {}
            }
        }
        if num == 0 {
            let n2 = self.nb_fails() as i32;
            for i in (1..=n2).rev() {
                self.mend(pref, i);
            }
            return true;
        }
        if num < 0 || num as usize > self.nb_fails() {
            return false;
        }
        let idx = (num as usize) - 1;
        let mut pair = self.fails.remove(idx);
        if !pref.is_empty() {
            pair.final_form = format!("{pref} : {}", pair.final_form);
            if pair.original != pair.final_form {
                pair.original = format!("{pref} : {}", pair.original);
            }
        }
        // Move fail to warning via AddFail then... cxx adds back as Fail.
        // Actually Mend converts fail to warning? Looking again - it Remove then AddFail
        // with prefixed text — stays a Fail. Wait: after Remove it AddFail — still fail.
        // That seems odd for "Mend". Looking at OCCT again - yes AddFail. Keep as Fail.
        if pair.original == pair.final_form {
            self.add_fail(&pair.final_form);
        } else {
            self.add_fail_orig(&pair.final_form, &pair.original);
        }
        true
    }

    pub fn set_entity(&mut self, ent: Arc<dyn std::any::Any + Send + Sync>) {
        self.entity = Some(ent);
    }

    pub fn get_entity(&mut self, ent: Arc<dyn std::any::Any + Send + Sync>) {
        if self.entity.is_none() {
            self.set_entity(ent);
        }
    }

    /// `GetMessages` (`cxx:689-749`).
    pub fn get_messages(&mut self, other: &Check) {
        for i in 1..=other.nb_fails() {
            if let (Some(f), Some(o)) = (other.fail(i, true), other.fail(i, false)) {
                self.add_fail_orig(f, o);
            }
        }
        for i in 1..=other.nb_warnings() {
            if let (Some(f), Some(o)) = (other.warning(i, true), other.warning(i, false)) {
                self.add_warning_orig(f, o);
            }
        }
        for i in 1..=other.nb_info_msgs() {
            if let (Some(f), Some(o)) = (other.info_msg(i, true), other.info_msg(i, false)) {
                self.infos.push(MsgPair {
                    final_form: f.to_string(),
                    original: o.to_string(),
                });
            }
        }
    }

    /// `GetAsWarning` (`cxx:754+`).
    pub fn get_as_warning(&mut self, other: &Check, fails_only: bool) {
        for i in 1..=other.nb_fails() {
            if let (Some(f), Some(o)) = (other.fail(i, true), other.fail(i, false)) {
                self.add_warning_orig(f, o);
            }
        }
        if !fails_only {
            for i in 1..=other.nb_warnings() {
                if let (Some(f), Some(o)) = (other.warning(i, true), other.warning(i, false)) {
                    self.add_warning_orig(f, o);
                }
            }
        }
    }

    /// Print fails/warnings as joined lines (`Print` residual).
    pub fn print_messages(&self) -> String {
        let mut out = String::new();
        for f in self.fails(true) {
            out.push_str("Fail: ");
            out.push_str(&f);
            out.push('\n');
        }
        for w in self.warnings(true) {
            out.push_str("Warning: ");
            out.push_str(&w);
            out.push('\n');
        }
        out
    }
}
