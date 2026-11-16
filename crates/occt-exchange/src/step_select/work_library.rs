//! `StepSelect_WorkLibrary` (`StepSelect_WorkLibrary.cxx` / `.hxx`).

use std::any::Any;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::sync::{Arc, Mutex};

use crate::if_select::graph::EntityIterator;
use crate::if_select::io::{ContextWrite, WorkLibrary, WorkLibraryDumpState};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::step::interface_load::load_step_interface_model;

/// `StepSelect_WorkLibrary`.
pub struct StepSelectWorkLibrary {
    copy_mode: bool,
    lab_mode: Mutex<i32>,
    dump: Mutex<WorkLibraryDumpState>,
}

impl StepSelectWorkLibrary {
    /// `StepSelect_WorkLibrary(copymode)` (`cxx:37-45`).
    pub fn new(copy_mode: bool) -> Self {
        let mut dump = WorkLibraryDumpState::default();
        dump.set_dump_levels(1, 2);
        dump.set_dump_help(0, "#id + Step Type");
        dump.set_dump_help(1, "Entity as in file");
        dump.set_dump_help(2, "Entity + shareds (level 1) as in file");
        Self {
            copy_mode,
            lab_mode: Mutex::new(0),
            dump: Mutex::new(dump),
        }
    }

    /// `SetDumpLabel` (`cxx:49-52`).
    pub fn set_dump_label(&self, mode: i32) {
        if let Ok(mut m) = self.lab_mode.lock() {
            *m = mode;
        }
    }
}

impl Default for StepSelectWorkLibrary {
    fn default() -> Self {
        Self::new(true)
    }
}

impl WorkLibrary for StepSelectWorkLibrary {
    /// `ReadFile` (`cxx:54-65`).
    fn read_file(
        &self,
        name: &Path,
        protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>) {
        if !protocol.type_name().eq_ignore_ascii_case("step")
            && !protocol.type_name().to_ascii_lowercase().contains("step")
        {
            return (1, None);
        }
        let content = match fs::read_to_string(name) {
            Ok(c) => c,
            Err(_) => return (-1, None),
        };
        match load_step_interface_model(&content) {
            Ok(model) => (0, Some(model)),
            Err(_) => (1, None),
        }
    }

    /// `ReadStream` (`cxx:67-80`).
    fn read_stream(
        &self,
        _name: &str,
        data: &[u8],
        protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>) {
        if !protocol.type_name().eq_ignore_ascii_case("step")
            && !protocol.type_name().to_ascii_lowercase().contains("step")
        {
            return (1, None);
        }
        let content = match std::str::from_utf8(data) {
            Ok(s) => s,
            Err(_) => return (1, None),
        };
        match load_step_interface_model(content) {
            Ok(model) => (0, Some(model)),
            Err(_) => (1, None),
        }
    }

    /// `WriteFile` (`cxx:82-150`) — STEP physical file from InterfaceModel.
    ///
    /// Prefer [`SharedModelTable`] + [`StepGeomItem`] OwnParams (draft args /
    /// refs / reals); fall back to type-name stubs for empty payloads.
    fn write_file(&self, ctx: &mut ContextWrite) -> bool {
        let Some(model) = ctx.model() else {
            return false;
        };
        let Some(prot) = ctx.protocol() else {
            return false;
        };
        if !prot.type_name().eq_ignore_ascii_case("step")
            && !prot.type_name().to_ascii_lowercase().contains("step")
        {
            return false;
        }

        let file_name = ctx.file_name().to_string();
        let path = Path::new(&file_name);
        let mut stream = match fs::File::create(path) {
            Ok(f) => f,
            Err(_) => {
                ctx.add_fail("Step File could not be created");
                println!(" Step File could not be created : {file_name}");
                return false;
            }
        };
        println!(
            " Step File Name : {file_name} ({} ents) ",
            model.nb_entities()
        );

        let nbmod = ctx.nb_modifiers();
        for numod in 1..=nbmod {
            ctx.set_modifier(numod);
            if let Some(filemod) = ctx.file_modifier() {
                print!(" .. FileMod.{numod} {}", filemod.label());
                if ctx.is_for_all() {
                    print!(" (all model)");
                } else {
                    print!(" ({} entities)", ctx.selected_entities().len());
                }
            }
        }

        print!(" Write ");
        let file_stem = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("session.stp");
        let mut body = String::new();
        body.push_str("ISO-10303-21;\nHEADER;\n");
        body.push_str("FILE_DESCRIPTION(('STEP AP214'),'2;1');\n");
        body.push_str(&format!(
            "FILE_NAME('{file_stem}','',(''),(''),'Open CASCADE STEP translator','','');\n"
        ));
        body.push_str("FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n");
        body.push_str("ENDSEC;\nDATA;\n");

        let table = model
            .as_any()
            .downcast_ref::<crate::if_select::interface::SharedModelTable>();
        for i in 1..=model.nb_entities() {
            if let Some(table) = table {
                if let Some((ty, shared, handle)) = table.entity_snapshot(i) {
                    if let Some(item) = handle.downcast_ref::<crate::step::control::actor_write::StepGeomItem>()
                    {
                        body.push_str(&crate::step::control::actor_write::helpers::format_step_geom_entity(
                            i, item, &shared,
                        ));
                        continue;
                    }
                    if !ty.is_empty() {
                        body.push_str(&format!("#{i}={ty}(*);\n"));
                    }
                    continue;
                }
            }
            let ty = model.type_name(i);
            if ty.is_empty() {
                continue;
            }
            let shared = model.fill_shared(i);
            if shared.is_empty() {
                body.push_str(&format!("#{i}={ty}(*);\n"));
            } else {
                let refs = shared
                    .iter()
                    .map(|s| format!("#{s}"))
                    .collect::<Vec<_>>()
                    .join(",");
                body.push_str(&format!("#{i}={ty}('',{refs});\n"));
            }
        }
        body.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        let mut is_good = stream.write_all(body.as_bytes()).is_ok();
        println!(" Done");
        is_good = stream.flush().is_ok() && is_good;
        is_good
    }

    /// `CopyModel` (`cxx:152-162`).
    fn copy_model(
        &self,
        _original: &dyn InterfaceModel,
        _new_model: &mut dyn InterfaceModel,
        _list: &EntityIterator,
    ) -> bool {
        self.copy_mode
    }

    /// `DumpEntity` (`cxx:164-`).
    fn dump_entity(
        &self,
        model: &dyn InterfaceModel,
        _protocol: &dyn Protocol,
        entity: i32,
        level: i32,
    ) -> String {
        if entity <= 0 || entity > model.nb_entities() {
            return String::new();
        }
        let ty = model.type_name(entity);
        let mut s = format!(" --- (STEP) Entity #{entity}");
        if model.is_error_entity(entity) {
            s.push_str(" ***  NOT WELL LOADED : CONTENT FROM FILE  ***");
        } else if model.is_unknown_entity(entity) {
            s.push_str(" ***  UNKNOWN TYPE  ***");
        }
        s.push_str(&format!(" Type : {ty}"));
        if level >= 1 {
            let shared = model.fill_shared(entity);
            if level >= 2 && !shared.is_empty() {
                s.push_str(&format!(" shareds={shared:?}"));
            }
        }
        s
    }

    fn dump_levels(&self) -> (i32, i32) {
        self.dump
            .lock()
            .map(|d| d.dump_levels())
            .unwrap_or((0, -1))
    }

    fn set_dump_levels(&mut self, def: i32, max: i32) {
        if let Ok(mut d) = self.dump.lock() {
            d.set_dump_levels(def, max);
        }
    }

    fn set_dump_help(&mut self, level: i32, help: &str) {
        if let Ok(mut d) = self.dump.lock() {
            d.set_dump_help(level, help);
        }
    }

    fn dump_help(&self, level: i32) -> &str {
        // WorkLibraryDumpState stores owned Strings; return static placeholders
        // matching ctor helps when lock fails / lifetime requires 'static.
        match level {
            0 => "#id + Step Type",
            1 => "Entity as in file",
            2 => "Entity + shareds (level 1) as in file",
            _ => "",
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}
