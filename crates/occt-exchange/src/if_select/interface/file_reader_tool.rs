//! `Interface_FileReaderTool` (`Interface_FileReaderTool.cxx`).
//!
//! LoadModel orchestration: SetEntities recognize/bind, then per-record
//! LoadedEntity (AnalyseRecord + AddEntity + report/error-load reload).

use std::collections::HashMap;

use super::check::Check;
use super::entity_cluster::EntityHandle;
use super::file_reader_data::FileReaderData;
use super::model_table::{ModelEntity, ModelTable};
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
    /// Report entities collected during SetEntities / LoadedEntity (`thereports`).
    pub reports: HashMap<RecordNum, ReportEntity>,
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
            reports: HashMap::new(),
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

    pub fn clear(&mut self) {
        self.reports.clear();
        self.nb_reps = 0;
        self.nb_rep0 = 0;
        self.nb_entities = 0;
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

    /// `SetEntities` (`cxx:158-193`) — recognize each record, bind into FileReaderData.
    pub fn set_entities<FRecognize, FUnknown>(
        &mut self,
        reader: &mut FileReaderData,
        mut recognize: FRecognize,
        mut unknown_entity: FUnknown,
    ) where
        FRecognize: FnMut(RecordNum, &mut Check) -> Option<EntityHandle>,
        FUnknown: FnMut() -> EntityHandle,
    {
        self.nb_reps = 0;
        self.nb_rep0 = 0;
        self.reports.clear();

        let mut num = reader.find_next_record(0);
        while num > 0 {
            let mut ach = Check::new();
            let newent = match recognize(num, &mut ach) {
                Some(ent) => {
                    if ach.nb_fails() + ach.nb_warnings() > 0 {
                        self.nb_reps += 1;
                        self.nb_rep0 += 1;
                        self.reports
                            .insert(num, ReportEntity::with_check(ach, ent.clone()));
                    }
                    ent
                }
                None => {
                    let undef = unknown_entity();
                    self.nb_reps += 1;
                    self.nb_rep0 += 1;
                    self.reports
                        .insert(num, ReportEntity::with_check(ach, undef.clone()));
                    undef
                }
            };
            reader.bind_entity(num, newent);
            num = reader.find_next_record(num);
        }
    }

    /// `LoadedEntity` full bind loop (`cxx:518-601`).
    ///
    /// AnalyseRecord fills `anent`, model receives AddEntity, reports are
    /// staged for the LoadModel flush. IsErrorLoad triggers Unknown reload.
    pub fn loaded_entity<FAnalyse, FUnknown, FIsUnknown>(
        &mut self,
        reader: &mut FileReaderData,
        model: &mut ModelTable,
        num: RecordNum,
        mut analyse_record: FAnalyse,
        mut unknown_entity: FUnknown,
        mut is_unknown: FIsUnknown,
        messenger: &mut dyn FileReaderMessenger,
    ) -> Option<EntityHandle>
    where
        FAnalyse: FnMut(RecordNum, &EntityHandle, &mut Check),
        FUnknown: FnMut() -> EntityHandle,
        FIsUnknown: FnMut(&EntityHandle) -> bool,
    {
        let anent = reader.bound_entity(num)?.clone();
        let mut ach = Check::with_entity(anent.clone());
        let mut irep = 0i32;
        if self.nb_rep0 > 0 {
            if let Some(rep) = self.reports.get(&num) {
                irep = num;
                ach = rep.check().clone();
                ach.set_entity(anent.clone());
            }
        }

        if self.trace_level >= 2 && is_unknown(&anent) {
            messenger.send(&Msg::with_str("XSTEP_22", ""));
        }

        analyse_record(num, &anent, &mut ach);

        // AddEntity (`cxx:552`).
        let label = format!("#{num}");
        model.add_entity(ModelEntity::new(label, anent.clone()));

        let mut nbf = ach.nb_fails();
        let nbw = ach.nb_warnings();
        if nbf + nbw > 0 {
            let mut rep = ReportEntity::with_check(ach.clone(), anent.clone());
            if irep == 0 {
                self.nb_reps += 1;
                irep = num;
            }
            // IsErrorLoad reload (`cxx:587-596`).
            if reader.is_error_load() {
                nbf = if reader.reset_error_load() { 1 } else { 0 };
            }
            if nbf > 0 {
                let undef = unknown_entity();
                let mut ach2 = ach.clone();
                analyse_record(num, &undef, &mut ach2);
                rep.set_content(undef);
            }
            self.reports.insert(irep, rep);
            if self.trace_level >= 2 {
                messenger.send(&Msg::with_i1("XSTEP_23", num));
            }
        } else if reader.is_error_load() {
            // Error-load without prior fails still reloads unknown (`cxx:587-596`).
            if reader.reset_error_load() {
                let mut rep = ReportEntity::with_check(ach, anent.clone());
                let undef = unknown_entity();
                let mut ach2 = Check::with_entity(undef.clone());
                analyse_record(num, &undef, &mut ach2);
                rep.set_content(undef);
                self.nb_reps += 1;
                self.reports.insert(num, rep);
            }
        }

        Some(anent)
    }

    /// Legacy AnalyseRecord-only residual (no model bind).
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
            if let Some(rep) = self.reports.get(&num) {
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
                self.reports.insert(num, rep);
            } else {
                self.reports.insert(irep, rep);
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
                    if self.trace_level > 0 {
                        messenger.send(&Msg::with_i1("XSTEP_21", loaded as i32));
                    }
                    num0 = next_record(num);
                }
                Err(msg) => {
                    if !self.error_handle {
                        return Err(msg);
                    }
                    num0 = next_record(num);
                    let mut ach = Check::new();
                    ach.send_fail(&Msg::with_str("XSTEP_278", &msg));
                    if self.trace_level > 0 {
                        messenger.send(&Msg::with_i1("XSTEP_23", num));
                    }
                    let placeholder: EntityHandle = std::sync::Arc::new(num);
                    let mut rep = ReportEntity::with_check(ach, placeholder);
                    let undef: EntityHandle = std::sync::Arc::new(format!("Unknown@{num}"));
                    rep.set_content(undef);
                    self.nb_reps += 1;
                    self.reports.insert(num, rep);
                }
            }
        }
        self.nb_entities = loaded;

        if !self.reports.is_empty() && self.trace_level > 0 {
            messenger.send(&Msg::with_i1("XSTEP_24", self.nb_reps));
        }

        if self.error_handle {
            if end_read().is_err() {
                messenger.send(&Msg::new("XSTEP_11"));
            }
        } else {
            end_read()?;
        }
        Ok(())
    }

    /// Full LoadModel over FileReaderData + ModelTable (`cxx:276-514` bind path).
    pub fn load_model_bound<FBegin, FAnalyse, FUnknown, FIsUnknown, FEnd>(
        &mut self,
        reader: &mut FileReaderData,
        model: &mut ModelTable,
        begin_read: FBegin,
        mut analyse_record: FAnalyse,
        mut unknown_entity: FUnknown,
        mut is_unknown: FIsUnknown,
        end_read: FEnd,
        messenger: &mut dyn FileReaderMessenger,
    ) -> Result<(), String>
    where
        FBegin: FnOnce() -> Result<(), String>,
        FAnalyse: FnMut(RecordNum, &EntityHandle, &mut Check),
        FUnknown: FnMut() -> EntityHandle,
        FIsUnknown: FnMut(&EntityHandle) -> bool,
        FEnd: FnOnce() -> Result<(), String>,
    {
        if self.error_handle {
            if begin_read().is_err() {
                messenger.send(&Msg::new("XSTEP_11"));
            }
        } else {
            begin_read()?;
        }

        model.reservate(reader.nb_entities());

        let mut num0 = reader.find_next_record(0);
        let mut loaded = 0usize;
        while num0 > 0 {
            let num = num0;
            match self.loaded_entity(
                reader,
                model,
                num,
                &mut analyse_record,
                &mut unknown_entity,
                &mut is_unknown,
                messenger,
            ) {
                Some(_) => {
                    loaded += 1;
                    num0 = reader.find_next_record(num);
                }
                None => {
                    if self.trace_level > 0 {
                        messenger.send(&Msg::with_i1("XSTEP_21", loaded as i32));
                    }
                    num0 = reader.find_next_record(num);
                }
            }
        }
        self.nb_entities = loaded;

        // Report flush (`cxx:464-490`) — SetReportEntity(-Number(anent), rep).
        if !self.reports.is_empty() {
            if self.trace_level > 0 {
                messenger.send(&Msg::with_i1("XSTEP_24", self.nb_reps));
            }
            for (&num, rep) in &self.reports {
                let model_num = reader
                    .bound_entity(num)
                    .map(|h| model.number(h))
                    .unwrap_or(0);
                if model_num != 0 {
                    let _ = model.set_report_entity(-model_num, rep.clone());
                }
            }
        }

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
