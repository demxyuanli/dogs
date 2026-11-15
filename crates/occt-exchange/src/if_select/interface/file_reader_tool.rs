//! `Interface_FileReaderTool` (`Interface_FileReaderTool.cxx`).
//!
//! LoadModel orchestration: BeginRead header, then per-record LoadedEntity
//! with optional error isolation. Protocol / ReaderLib recognition is injected
//! via callbacks so STEP/IGES readers can plug in without owning the loop.

use super::check::Check;
use super::entity_cluster::EntityHandle;
use super::report_entity::ReportEntity;

/// Record id in the FileReaderData (1-based in OCCT).
pub type RecordNum = i32;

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
        }
    }

    pub fn set_trace_level(&mut self, level: i32) {
        self.trace_level = level;
    }

    pub fn set_error_handle(&mut self, err: bool) {
        self.error_handle = err;
    }

    /// `LoadModel` (`cxx:276-...`).
    ///
    /// `begin_read`: header (`BeginRead`). `next_record(prev)` mirrors
    /// `FindNextRecord`. `loaded_entity(num)` mirrors `LoadedEntity` (read +
    /// bind). Failed loads with `error_handle` record a ReportEntity and
    /// continue at the next record (`cxx:360-395`).
    pub fn load_model<FBegin, FNext, FLoad>(
        &mut self,
        begin_read: FBegin,
        mut next_record: FNext,
        mut loaded_entity: FLoad,
    ) -> Result<(), String>
    where
        FBegin: FnOnce() -> Result<(), String>,
        FNext: FnMut(RecordNum) -> RecordNum,
        FLoad: FnMut(RecordNum) -> Result<Option<EntityHandle>, String>,
    {
        // Header (`cxx:292-312`).
        if self.error_handle {
            if let Err(_e) = begin_read() {
                // OCCT continues after header failure message (XSTEP_11).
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
                    num0 = next_record(num);
                }
                Err(msg) => {
                    if !self.error_handle {
                        return Err(msg);
                    }
                    // Exception recovery: report + advance (`cxx:360-395`).
                    let mut ach = Check::new();
                    ach.add_fail(&msg);
                    // Concerned entity unknown here; use a placeholder Arc.
                    let placeholder: EntityHandle = std::sync::Arc::new(num);
                    self.reports
                        .push((num, ReportEntity::with_check(ach, placeholder)));
                    num0 = next_record(num);
                }
            }
        }
        self.nb_entities = loaded;
        Ok(())
    }
}
