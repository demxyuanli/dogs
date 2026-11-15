//! `IFSelect_WorkLibrary` (`IFSelect_WorkLibrary.hxx` / `.cxx`).
//!
//! `IgesWorkLibrary` lifts `iges_select_work_library::work_library_read_file`
//! into the trait (`IGESSelect_WorkLibrary.cxx:73-99`).

use std::any::Any;
use std::path::Path;
use std::sync::Arc;

use crate::iges_read::iges_select_work_library::work_library_read_file_as_model;
use crate::if_select::graph::EntityIterator;
use crate::if_select::model::{InterfaceModel, Protocol};

use super::context_write::ContextWrite;

/// `IFSelect_WorkLibrary` virtual ReadFile / WriteFile / DumpEntity.
pub trait WorkLibrary: Send + Sync {
    /// `ReadFile` (`hxx:57-59`) — status 0 OK, <0 not found, >0 read error.
    fn read_file(
        &self,
        name: &Path,
        protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>);

    /// `ReadStream` default (`cxx:118-124`) returns 1.
    fn read_stream(
        &self,
        _name: &str,
        _data: &[u8],
        _protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>) {
        (1, None)
    }

    /// `WriteFile` (`hxx:90`).
    fn write_file(&self, ctx: &mut ContextWrite) -> bool;

    /// `CopyModel` default (`cxx:32-45`) — UNPORTED without CopyTool.
    fn copy_model(
        &self,
        _original: &dyn InterfaceModel,
        _new_model: &mut dyn InterfaceModel,
        _list: &EntityIterator,
    ) -> bool {
        // UNPORTED: Interface_CopyTool TransferEntity / FillModel
        true
    }

    /// `DumpEntity` with level.
    fn dump_entity(
        &self,
        model: &dyn InterfaceModel,
        protocol: &dyn Protocol,
        entity: i32,
        level: i32,
    ) -> String;

    fn dump_levels(&self) -> (i32, i32);
    fn set_dump_levels(&mut self, def: i32, max: i32);
    fn set_dump_help(&mut self, level: i32, help: &str);
    fn dump_help(&self, level: i32) -> &str;

    fn as_any(&self) -> &dyn Any;
}

/// Shared dump-level state (`thelevdef` / `thelevhlp`).
#[derive(Debug, Clone)]
pub struct WorkLibraryDumpState {
    pub lev_def: i32,
    pub helps: Vec<Option<String>>,
}

impl Default for WorkLibraryDumpState {
    fn default() -> Self {
        Self {
            lev_def: 0,
            helps: Vec::new(),
        }
    }
}

impl WorkLibraryDumpState {
    pub fn set_dump_levels(&mut self, def: i32, max: i32) {
        self.lev_def = def;
        self.helps.clear();
        if max >= 0 {
            self.helps.resize((max + 1) as usize, None);
        }
    }

    pub fn dump_levels(&self) -> (i32, i32) {
        if self.helps.is_empty() {
            (0, -1)
        } else {
            (self.lev_def, (self.helps.len() as i32) - 1)
        }
    }

    pub fn set_dump_help(&mut self, level: i32, help: &str) {
        if level < 0 || level as usize >= self.helps.len() {
            return;
        }
        self.helps[level as usize] = Some(help.to_string());
    }

    pub fn dump_help(&self, level: i32) -> &str {
        if level < 0 || level as usize >= self.helps.len() {
            return "";
        }
        self.helps[level as usize]
            .as_deref()
            .unwrap_or("")
    }
}

/// `IGESSelect_WorkLibrary` ReadFile wired to existing iges reader.
#[derive(Debug, Clone)]
pub struct IgesWorkLibrary {
    pub mode_fnes: bool,
    dump: WorkLibraryDumpState,
}

impl IgesWorkLibrary {
    /// `IGESSelect_WorkLibrary::IGESSelect_WorkLibrary` (`cxx:51-71`).
    pub fn new(mode_fnes: bool) -> Self {
        let mut dump = WorkLibraryDumpState::default();
        dump.set_dump_levels(4, 6);
        dump.set_dump_help(0, "Only DNum");
        dump.set_dump_help(1, "DNum, IGES Type & Form");
        dump.set_dump_help(2, "Main Directory Information");
        dump.set_dump_help(3, "Complete Directory Part");
        dump.set_dump_help(4, "Directory + Fields (except list contents)");
        dump.set_dump_help(5, "Complete (with list contents)");
        dump.set_dump_help(6, "Complete + Transformed data");
        Self { mode_fnes, dump }
    }
}

impl Default for IgesWorkLibrary {
    fn default() -> Self {
        Self::new(false)
    }
}

impl WorkLibrary for IgesWorkLibrary {
    /// `IGESSelect_WorkLibrary::ReadFile` (`cxx:73-99`).
    fn read_file(
        &self,
        name: &Path,
        _protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>) {
        work_library_read_file_as_model(name)
    }

    fn write_file(&self, ctx: &mut ContextWrite) -> bool {
        // Prefer IgesSelectWorkLibrary for full SendModel; this stub delegates
        // a minimal path so Send* hooks can write when only IgesWorkLibrary is set.
        use crate::iges_select::iges_writer_model::IgesModelWriter;
        use std::fs::File;
        use std::io::Write;
        let Some(model) = ctx.model() else {
            return false;
        };
        let path = std::path::Path::new(ctx.file_name());
        let mut stream = match File::create(path) {
            Ok(f) => f,
            Err(_) => {
                ctx.add_fail("IGES File could not be created");
                return false;
            }
        };
        let mut vw = IgesModelWriter::new(model.as_ref());
        if self.mode_fnes {
            vw.set_write_mode(10);
        }
        vw.send_model();
        let ok = vw.print(&mut stream);
        let _ = stream.flush();
        ok
    }

    fn dump_entity(
        &self,
        _model: &dyn InterfaceModel,
        _protocol: &dyn Protocol,
        entity: i32,
        level: i32,
    ) -> String {
        format!("IGES entity {entity} dump level {level}")
    }

    fn dump_levels(&self) -> (i32, i32) {
        self.dump.dump_levels()
    }

    fn set_dump_levels(&mut self, def: i32, max: i32) {
        self.dump.set_dump_levels(def, max);
    }

    fn set_dump_help(&mut self, level: i32, help: &str) {
        self.dump.set_dump_help(level, help);
    }

    fn dump_help(&self, level: i32) -> &str {
        self.dump.dump_help(level)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}
