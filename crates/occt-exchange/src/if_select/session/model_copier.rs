//! `IFSelect_ModelCopier` (`IFSelect_ModelCopier.cxx`).
//!
//! Part A WorkSession Send* calls these methods; ShareOutResult evaluation is
//! supplied by Part A via [`ShareOutResult`].

use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::io::{
    AppliedModifiers, ContextModif, ContextWrite, CopyTool, ShareOut, ShareOutResult, WorkLibrary,
};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::Selection;

/// Check list stand-in (`Interface_CheckIterator`).
#[derive(Debug, Default, Clone)]
pub struct CheckIterator {
    pub name: String,
    pub fails: Vec<String>,
    pub warnings: Vec<String>,
}

impl CheckIterator {
    pub fn set_name(&mut self, name: &str) {
        self.name = name.to_string();
    }

    pub fn add_fail(&mut self, msg: &str) {
        self.fails.push(msg.to_string());
    }

    pub fn merge(&mut self, other: &CheckIterator) {
        self.fails.extend(other.fails.iter().cloned());
        self.warnings.extend(other.warnings.iter().cloned());
    }

    pub fn merge_strings(&mut self, msgs: &[String]) {
        for m in msgs {
            if m.starts_with("FAIL:") {
                self.fails.push(m.clone());
            } else {
                self.warnings.push(m.clone());
            }
        }
    }

    pub fn is_empty_fails(&self) -> bool {
        self.fails.is_empty()
    }
}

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

    /// `BeginSentFiles` (`cxx:690-705`) — optional ShareOut clear_result.
    pub fn begin_sent_files(&mut self, sho: Option<&mut ShareOut>, record: bool) {
        if let Some(s) = sho {
            s.clear_result(true);
            self.share_out = Some(s.clone_shallow());
        } else if let Some(ref mut owned) = self.share_out {
            owned.clear_result(true);
        }
        if record {
            self.sent_files = Some(Vec::new());
        } else {
            self.sent_files = None;
        }
    }

    /// `SetRemaining` (`cxx:645-665`) — add remain counts into graph statuses.
    pub fn set_remaining(&mut self, g: &mut GraphView) -> bool {
        let nb = g.size();
        if self.remain.is_empty() {
            return nb == 0;
        }
        if nb != (self.remain.len() as i32 - 1) {
            return false;
        }
        for i in 1..=nb {
            if g.status(i) >= 0 {
                g.set_status(i, g.status(i) + self.remain[i as usize]);
            }
        }
        for v in &mut self.remain {
            *v = 0;
        }
        true
    }

    pub fn add_sent_file(&mut self, filename: &str) {
        if let Some(ref mut list) = self.sent_files {
            list.push(filename.to_string());
        }
    }

    pub fn sent_files(&self) -> Option<&[String]> {
        self.sent_files.as_deref()
    }

    /// `Copy` (`cxx:141-147`) — requires Part A ShareOutResult evaluator.
    pub fn copy(
        &mut self,
        eval: &mut dyn ShareOutResult,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
    ) -> CheckIterator {
        let mut tc = CopyTool::new();
        self.copying(eval, wl, protocol, &mut tc)
    }

    /// Internal `Copying` (`cxx:151-188`).
    pub fn copying(
        &mut self,
        eval: &mut dyn ShareOutResult,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
        tc: &mut CopyTool,
    ) -> CheckIterator {
        println!("** WorkSession : Copying split data before sending");
        let mut checks = CheckIterator::default();
        self.share_out = Some(eval.share_out().clone_shallow());
        let gsize = eval.graph().size();
        self.remain = vec![0; (gsize + 1) as usize];

        eval.evaluate();
        while eval.more() {
            let filename = eval.file_name().to_string();
            let dispnum = eval.dispatch_rank();
            let (numod, _nbmod) = eval.packets_in_dispatch();
            let mut model: Option<Arc<dyn InterfaceModel>> = None;
            let mut curapp: Option<AppliedModifiers> = None;
            self.copied_model(
                eval.graph(),
                wl,
                protocol.as_ref(),
                &eval.packet_root(),
                &filename,
                dispnum,
                numod,
                tc,
                &mut model,
                &mut curapp,
                &mut checks,
            );
            if let Some(m) = model {
                self.add_file(&filename, m);
                if let Some(app) = curapp {
                    let idx = self.applieds.len();
                    if idx > 0 {
                        self.applieds[idx - 1] = Some(app);
                    }
                }
            }
            eval.next();
        }
        if let Some(ref mut sho) = self.share_out {
            let n = sho.nb_dispatches();
            sho.set_last_run(n);
        }
        checks.set_name("X-STEP WorkSession : Split Copy (no Write)");
        checks
    }

    /// `SendCopied` (`cxx:193-231`).
    pub fn send_copied(
        &mut self,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
    ) -> CheckIterator {
        println!("** WorkSession : Sending split data already copied");
        let mut checks = CheckIterator::default();
        let nb = self.nb_files();
        if nb > 0 {
            for i in 1..=nb {
                let name = self.file_name(i).to_string();
                if name.is_empty() {
                    continue;
                }
                let Some(model) = self.file_model(i) else {
                    continue;
                };
                let slots = self
                    .applieds
                    .get((i - 1) as usize)
                    .and_then(|a| a.as_ref())
                    .map(|a| a.slots().to_vec())
                    .unwrap_or_default();
                let mut ctx = ContextWrite::new(model, protocol.clone(), &name, slots);
                let res = wl.write_file(&mut ctx);
                checks.merge_strings(ctx.checks());
                if !res {
                    checks.add_fail(&format!(
                        "Split Send (WriteFile) abandon on file n0.{i}"
                    ));
                    println!("  **  Sending File n0.{i} has failed, abandon  **");
                    return checks;
                }
                self.add_sent_file(&name);
            }
            self.clear_result();
        }
        checks.set_name("X-STEP WorkSession : Split Send (Copy+Write)");
        checks
    }

    /// `Send` (`cxx:236-241`).
    pub fn send(
        &mut self,
        eval: &mut dyn ShareOutResult,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
    ) -> CheckIterator {
        let mut tc = CopyTool::new();
        self.sending(eval, wl, protocol, &mut tc)
    }

    /// `Sending` (`cxx:244-300`).
    pub fn sending(
        &mut self,
        eval: &mut dyn ShareOutResult,
        wl: &dyn WorkLibrary,
        protocol: Arc<dyn Protocol>,
        tc: &mut CopyTool,
    ) -> CheckIterator {
        let mut checks = CheckIterator::default();
        let mut i = 0i32;
        println!("** WorkSession : Copying then sending split data");
        self.share_out = Some(eval.share_out().clone_shallow());
        let gsize = eval.graph().size();
        self.remain = vec![0; (gsize + 1) as usize];

        eval.evaluate();
        while eval.more() {
            i += 1;
            let filename = eval.file_name().to_string();
            let dispnum = eval.dispatch_rank();
            let (numod, _nbmod) = eval.packets_in_dispatch();
            let mut model: Option<Arc<dyn InterfaceModel>> = None;
            let mut curapp: Option<AppliedModifiers> = None;
            self.copied_model(
                eval.graph(),
                wl,
                protocol.as_ref(),
                &eval.packet_root(),
                &filename,
                dispnum,
                numod,
                tc,
                &mut model,
                &mut curapp,
                &mut checks,
            );
            let Some(model) = model else {
                eval.next();
                continue;
            };
            let slots = curapp
                .as_ref()
                .map(|a| a.slots().to_vec())
                .unwrap_or_default();
            let mut ctx = ContextWrite::new(model, protocol.clone(), &filename, slots);
            let res = wl.write_file(&mut ctx);
            checks.merge_strings(ctx.checks());
            if !res {
                checks.add_fail(&format!(
                    "Split Send (WriteFile) abandon on file n0.{i}"
                ));
                println!(
                    "  **  Sending File {filename} has failed, abandon  **"
                );
                checks.set_name("X-STEP WorkSession : Split Send (only Write)");
                return checks;
            }
            self.add_sent_file(&filename);
            eval.next();
        }
        if let Some(ref mut sho) = self.share_out {
            let n = sho.nb_dispatches();
            sho.set_last_run(n);
        }
        checks.set_name("X-STEP WorkSession : Split Send (only Write)");
        checks
    }

    /// `SendAll` (`cxx:305-355`) — Part A WorkSession SendAll calls this.
    pub fn send_all(
        &mut self,
        filename: &str,
        g: &GraphView,
        wl: &dyn WorkLibrary,
        protocol: Option<Arc<dyn Protocol>>,
    ) -> CheckIterator {
        let mut checks = CheckIterator::default();
        checks.set_name("X-STEP WorkSession : Send All");
        println!("** WorkSession : Sending all data");
        let model = g.model().clone();
        let Some(protocol) = protocol else {
            return checks;
        };
        let mut tc = CopyTool::new();
        let nb = model.nb_entities();
        tc.bind_identity(nb);

        let pipo = EntityIterator::new();
        let mut newmod: Option<Arc<dyn InterfaceModel>> = None;
        let mut applied: Option<AppliedModifiers> = None;
        self.copied_model(
            g,
            wl,
            protocol.as_ref(),
            &pipo,
            filename,
            0,
            0,
            &mut tc,
            &mut newmod,
            &mut applied,
            &mut checks,
        );
        let slots = applied
            .as_ref()
            .map(|a| a.slots().to_vec())
            .unwrap_or_default();
        // cxx:342 uses original model for ContextWrite
        let mut ctx = ContextWrite::new(model, protocol, filename, slots);
        let res = wl.write_file(&mut ctx);
        checks.merge_strings(ctx.checks());
        if !res {
            checks.add_fail("SendAll (WriteFile) has failed");
        }
        checks
    }

    /// `SendSelected` (`cxx:361-432`) — Part A WorkSession SendSelected calls this.
    pub fn send_selected(
        &mut self,
        filename: &str,
        g: &GraphView,
        wl: &dyn WorkLibrary,
        protocol: Option<Arc<dyn Protocol>>,
        list: &EntityIterator,
    ) -> CheckIterator {
        let mut checks = CheckIterator::default();
        checks.set_name("X-STEP WorkSession : Send Selected");
        println!("** WorkSession : Sending selected data");
        let original = g.model().clone();
        let Some(protocol) = protocol else {
            return checks;
        };
        // Full NewEmptyModel + AddWithRefs UNPORTED; bind selected ids identity
        // and write the original model filtered by CopiedModel modifiers.
        // UNPORTED: InterfaceModel::NewEmptyModel / AddWithRefs (ModelCopier.cxx:376-385)
        let newmod = original.clone();
        let mut tc = CopyTool::new();
        for &id in list.items() {
            tc.bind(id, id);
        }
        if self.remain.is_empty() {
            self.remain = vec![0; (g.size() + 1) as usize];
        }
        let pipo = EntityIterator::new();
        let mut out_mod: Option<Arc<dyn InterfaceModel>> = Some(newmod.clone());
        let mut applied: Option<AppliedModifiers> = None;
        self.copied_model(
            g,
            wl,
            protocol.as_ref(),
            &pipo,
            filename,
            0,
            0,
            &mut tc,
            &mut out_mod,
            &mut applied,
            &mut checks,
        );
        let mut num = 0i32;
        while let Some((next, _e1, _e2)) = tc.last_copied_after(num) {
            if (next as usize) < self.remain.len() {
                // last_copied_after returns 1-based event index; remain uses entity id
            }
            // Feed remain by entity id from bind map walk
            num = next;
        }
        for &id in list.items() {
            if id > 0 && (id as usize) < self.remain.len() {
                self.remain[id as usize] += 1;
            }
        }
        let slots = applied
            .as_ref()
            .map(|a| a.slots().to_vec())
            .unwrap_or_default();
        let write_model = out_mod.unwrap_or(newmod);
        let mut ctx = ContextWrite::new(write_model, protocol, filename, slots);
        let res = wl.write_file(&mut ctx);
        checks.merge_strings(ctx.checks());
        if !res {
            checks.add_fail("SendSelected (WriteFile) has failed");
        }
        let _ = original;
        checks
    }

    /// `CopiedModel` (`cxx:438-569`).
    pub fn copied_model(
        &mut self,
        g: &GraphView,
        wl: &dyn WorkLibrary,
        protocol: &dyn Protocol,
        tocopy: &EntityIterator,
        filename: &str,
        dispnum: i32,
        _numod: i32,
        tc: &mut CopyTool,
        newmod: &mut Option<Arc<dyn InterfaceModel>>,
        applied: &mut Option<AppliedModifiers>,
        checks: &mut CheckIterator,
    ) {
        *applied = None;
        let original = g.model().clone();
        if dispnum > 0 {
            // NewEmptyModel + CopyModel — without mutable empty model, keep original
            // and still run CopyModel hook + remain feed.
            // UNPORTED: InterfaceModel::NewEmptyModel (ModelCopier.cxx:460)
            tc.clear();
            let mut scratch = crate::if_select::model::EmptyModel;
            let _ = wl.copy_model(original.as_ref(), &mut scratch, tocopy);
            // Remain: mark copied entity numbers from tocopy list
            for &id in tocopy.items() {
                if id > 0 && (id as usize) < self.remain.len() {
                    self.remain[id as usize] += 1;
                }
                tc.bind(id, id);
            }
            *newmod = Some(original.clone());
        } else if newmod.is_none() {
            *newmod = Some(original.clone());
        }

        let Some(model_arc) = newmod.clone() else {
            return;
        };

        // Model modifiers (`cxx:480-521`)
        let nbmod = self
            .share_out
            .as_ref()
            .map(|s| s.nb_modifiers(true))
            .unwrap_or(0);
        for i in 1..=nbmod {
            let Some(unmod) = self
                .share_out
                .as_ref()
                .and_then(|s| s.general_modifier(true, i))
            else {
                continue;
            };
            if dispnum > 0 {
                if let Some(disp) = self
                    .share_out
                    .as_ref()
                    .and_then(|s| s.dispatch(dispnum))
                {
                    if !unmod.applies(&disp) {
                        continue;
                    }
                }
            }
            let mut ctx = ContextModif::new(g.clone(), filename);
            if let Some(sel) = unmod.selection() {
                let entiter = sel.unique_result(g);
                ctx.select(&entiter);
            }
            if ctx.is_for_none() {
                continue;
            }
            // Modifier::Perform needs Modifier trait; GeneralModifier-only slots skip.
            // UNPORTED: downcast GeneralModifier -> Modifier Perform (ModelCopier.cxx:511)
            checks.merge_strings(ctx.checks());
            let _ = (protocol, &model_arc, &unmod);
        }

        // File modifiers recorded (`cxx:523-568`)
        let nbmod = self
            .share_out
            .as_ref()
            .map(|s| s.nb_modifiers(false))
            .unwrap_or(0);
        if nbmod == 0 {
            return;
        }
        let mut app = AppliedModifiers::new(nbmod, model_arc.nb_entities());
        for i in 1..=nbmod {
            let Some(unmod) = self
                .share_out
                .as_ref()
                .and_then(|s| s.general_modifier(false, i))
            else {
                continue;
            };
            if dispnum > 0 {
                if let Some(disp) = self
                    .share_out
                    .as_ref()
                    .and_then(|s| s.dispatch(dispnum))
                {
                    if !unmod.applies(&disp) {
                        continue;
                    }
                }
            }
            let sel: Option<Arc<dyn Selection>> = unmod.selection();
            if sel.is_none() {
                app.add_modif(unmod);
            } else if let Some(sel) = sel {
                // cxx:552-566 — AddNum for Search hits; register modifier first.
                let list = sel.unique_result(g);
                let any = list.items().iter().any(|&id| tc.search(id).is_some());
                if any {
                    app.add_modif(unmod);
                    for &id in list.items() {
                        if tc.search(id).is_some() {
                            app.add_num(id);
                        }
                    }
                }
            }
        }
        *applied = Some(app);
    }
}
