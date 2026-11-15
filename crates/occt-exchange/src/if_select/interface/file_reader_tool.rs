//! `Interface_FileReaderTool` (`Interface_FileReaderTool.cxx`).
//!
//! LoadModel orchestration: BeginRead header, then per-record LoadedEntity
//! with optional error isolation. Protocol / ReaderLib recognition is injected
//! via callbacks so STEP/IGES readers can plug in without owning the loop.

use super::check::Check;
use super::entity_cluster::EntityHandle;
use super::msg::Msg;
use super::report_entity::ReportEntity;

/// Record id in the FileReaderData (1-based in OCCT).
pub type RecordNum = i32;

/// Trace sink for XSTEP_* messages during LoadModel.
pub trait FileReaderMessenger {
    fn send(&mut self, msg: &Msg);
}

/// No-op messenger.
pub struct NullMessenger;
impl FileReaderMessenger for NullMessenger {
    fn send(&mut self, _msg: &Msg) {}
}

/// Collecting messenger for tests / diagnostics.
#[derive(Debug, Default, Clone)]
pub struct VecMessenger {
    pub lines: Vec<String>,
}

impl FileReaderMessenger for VecMessenger {
    fn send(&mut self, msg: &Msg) {
        self.lines.push(msg.value().to_string());
    }
}

/// `Interface_FileReaderTool`.
#[derive(Debug, Clone)]
pub struct FileReaderTool {
    /// `thetrace` (`cxx:123-131`).
    pub trace_level: i32,
    /// `theerrhand` (`cxx:136-146`).
    pub error_handle: bool,
    /// Bound model entity count after LoadModel.
    pub nb_entities: usize,
    /// Report entities collected during LoadModel failures.
    pub reports: Vec<(RecordNum, ReportEntity)>,
    /// `thenbreps` / `thenbrep0` residual counts.
    pub nb_reps: i32,
    pub nb_rep0: i32,
}

impl Default for FileReaderTool {
    fn default() -> Self {
        Self::new()
    }
}

impl FileReaderTool {
    /// `Interface_FileReaderTool()` (`cxx:54-60`).
    pub fn new() -> Self {
        Self {
            trace_level: 0,
            error_handle: true,
            nb_entities: 0,
            reports: Vec::new(),
            nb_reps: 0,
            nb_rep0: 0,
        }
    }

    pub fn set_trace_level(&mut self, level: i32) {
        self.trace_level = level;
    }

    pub fn set_error_handle(&mut self, err: bool) {
        self.error_handle = err;
    }

    /// `Recognize` residual (`cxx:198-251`) — ReaderLib CaseNum then GeneralLib NewVoid.
    pub fn recognize<FCase, FNewVoid, FNewRead>(
        &self,
        num: RecordNum,
        mut case_num: FCase,
        mut new_void: FNewVoid,
        mut new_read: FNewRead,
        ach: &mut Check,
    ) -> Option<EntityHandle>
    where
        FCase: FnMut(RecordNum) -> i32,
        FNewVoid: FnMut(i32) -> Option<EntityHandle>,
        FNewRead: FnMut(i32, RecordNum, &mut Check) -> Option<EntityHandle>,
    {
        let cn = case_num(num);
        if cn <= 0 {
            return None;
        }
        if let Some(ent) = new_void(cn) {
            return Some(ent);
        }
        new_read(cn, num, ach)
    }

    /// `LoadedEntity` residual (`cxx:518-548+`) — AnalyseRecord under optional report.
    pub fn loaded_entity_analyse<FAnalyse, FUnknown>(
        &mut self,
        num: RecordNum,
        anent: EntityHandle,
        mut analyse_record: FAnalyse,
        mut unknown_entity: FUnknown,
        is_unknown: bool,
        messenger: &mut dyn FileReaderMessenger,
    ) -> EntityHandle
    where
        FAnalyse: FnMut(RecordNum, &EntityHandle, &mut Check),
        FUnknown: FnMut() -> EntityHandle,
    {
        let mut ach = Check::with_entity(anent.clone());
        let mut irep = 0i32;
        if self.nb_rep0 > 0 {
            if let Some((_, rep)) = self.reports.iter().find(|(n, _)| *n == num) {
                irep = num;
                ach = rep.check().clone();
                ach.set_entity(anent.clone());
            }
        }
        if self.trace_level >= 2 && is_unknown {
            messenger.send(&Msg::with_str("XSTEP_22", ""));
        }
        analyse_record(num, &anent, &mut ach);
        if ach.has_failed() || ach.has_warnings() {
            let mut rep = ReportEntity::with_check(ach.clone(), anent.clone());
            if ach.has_failed() {
                let undef = unknown_entity();
                let mut ach2 = ach.clone();
                analyse_record(num, &undef, &mut ach2);
                rep.set_content(undef);
            }
            self.nb_reps += 1;
            if irep == 0 {
                self.reports.push((num, rep));
            } else if let Some(slot) = self.reports.iter_mut().find(|(n, _)| *n == num) {
                slot.1 = rep;
            }
        }
        anent
    }

    /// `LoadModel` (`cxx:276-514`) — EndRead is a no-op when omitted.
    pub fn load_model<FBegin, FNext, FLoad>(
        &mut self,
        begin_read: FBegin,
        next_record: FNext,
        loaded_entity: FLoad,
    ) -> Result<(), String>
    where
        FBegin: FnOnce() -> Result<(), String>,
        FNext: FnMut(RecordNum) -> RecordNum,
        FLoad: FnMut(RecordNum) -> Result<Option<EntityHandle>, String>,
    {
        self.load_model_with_end(begin_read, next_record, loaded_entity, || Ok(()))
    }

    /// `LoadModel` with explicit `EndRead` (`cxx:492-513`).
    pub fn load_model_with_end<FBegin, FNext, FLoad, FEnd>(
        &mut self,
        begin_read: FBegin,
        next_record: FNext,
        loaded_entity: FLoad,
        end_read: FEnd,
    ) -> Result<(), String>
    where
        FBegin: FnOnce() -> Result<(), String>,
        FNext: FnMut(RecordNum) -> RecordNum,
        FLoad: FnMut(RecordNum) -> Result<Option<EntityHandle>, String>,
        FEnd: FnOnce() -> Result<(), String>,
    {
        self.load_model_with_messenger(
            begin_read,
            next_record,
            loaded_entity,
            end_read,
            &mut NullMessenger,
        )
    }

    pub fn load_model_with_messenger<FBegin, FNext, FLoad, FEnd>(
        &mut self,
        begin_read: FBegin,
        mut next_record: FNext,
        mut loaded_entity: FLoad,
        end_read: FEnd,
        messenger: &mut dyn FileReaderMessenger,
    ) -> Result<(), String>
    where
        FBegin: FnOnce() -> Result<(), String>,
        FNext: FnMut(RecordNum) -> RecordNum,
        FLoad: FnMut(RecordNum) -> Result<Option<EntityHandle>, String>,
        FEnd: FnOnce() -> Result<(), String>,
    {
        // Header (`cxx:292-312`).
        if self.error_handle {
            if begin_read().is_err() {
                messenger.send(&Msg::new("XSTEP_11"));
            }
        } else {
            begin_read()?;
        }

        let mut num0 = next_record(0);
        let mut loaded = 0usize;
        while num0 > 0 {
            let num = num0;
            match loaded_entity(num) {
                Ok(Some(_)) => {
                    loaded += 1;
                    num0 = next_record(num);
                }
                Ok(None) => {
                    // Null entity ignored (`cxx:342-350`).
                    if self.trace_level > 0 {
                        messenger.send(&Msg::with_i1("XSTEP_21", loaded as i32));
                    }
                    num0 = next_record(num);
                }
                Err(msg) => {
                    if !self.error_handle {
                        return Err(msg);
                    }
                    // Exception recovery: report + advance (`cxx:360-395`).
                    num0 = next_record(num);
                    let mut ach = Check::new();
                    // XSTEP_278 fail with label stand-in (`cxx:396-398`).
                    ach.send_fail(&Msg::with_str("XSTEP_278", &msg));
                    if self.trace_level > 0 {
                        messenger.send(&Msg::with_i1("XSTEP_23", num));
                    }
                    let placeholder: EntityHandle = std::sync::Arc::new(num);
                    let mut rep = ReportEntity::with_check(ach, placeholder);
                    // Unknown content residual (`cxx:429-443`).
                    let undef: EntityHandle = std::sync::Arc::new(format!("Unknown@{num}"));
                    rep.set_content(undef);
                    self.nb_reps += 1;
                    self.reports.push((num, rep));
                }
            }
        }
        self.nb_entities = loaded;

        // Report flush residual (`cxx:464-490`) — caller applies SetReportEntity.
        if !self.reports.is_empty() && self.trace_level > 0 {
            messenger.send(&Msg::with_i1("XSTEP_24", self.nb_reps));
        }

        // EndRead (`cxx:492-513`).
        if self.error_handle {
            if end_read().is_err() {
                messenger.send(&Msg::new("XSTEP_11"));
            }
        } else {
            end_read()?;
        }
        Ok(())
    }

    /// Apply deferred reports onto a model-like sink (`cxx:464-490`).
    pub fn apply_reports<FSet>(&self, mut set_report: FSet)
    where
        FSet: FnMut(RecordNum, &ReportEntity),
    {
        for (num, rep) in &self.reports {
            set_report(*num, rep);
        }
    }
}
