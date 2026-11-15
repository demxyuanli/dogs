//! `IGESSelect_WorkLibrary` WriteFile + dump helpers (`IGESSelect_WorkLibrary.cxx`).

use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

use crate::iges_read::iges_select_work_library::work_library_read_file_as_model;
use crate::if_select::graph::EntityIterator;
use crate::if_select::io::{
    ContextWrite, IgesWorkLibrary, WorkLibrary, WorkLibraryDumpState,
};
use crate::if_select::model::{InterfaceModel, Protocol};

use super::iges_entity_info::as_iges_info;

/// `IGESSelect_WorkLibrary`.
pub struct IgesSelectWorkLibrary {
    inner: IgesWorkLibrary,
    mode_fnes: bool,
}

impl IgesSelectWorkLibrary {
    /// `IGESSelect_WorkLibrary(modefnes)` (`cxx:51-71`).
    pub fn new(mode_fnes: bool) -> Self {
        // `IgesWorkLibrary::new` already sets dump levels/helps (`cxx:63-70`).
        Self {
            inner: IgesWorkLibrary::new(mode_fnes),
            mode_fnes,
        }
    }

    pub fn mode_fnes(&self) -> bool {
        self.mode_fnes
    }
}

impl WorkLibrary for IgesSelectWorkLibrary {
    fn read_file(
        &self,
        name: &Path,
        protocol: &dyn Protocol,
    ) -> (i32, Option<Arc<dyn InterfaceModel>>) {
        self.inner.read_file(name, protocol)
    }

    /// `WriteFile` (`cxx:103-170`).
    fn write_file(&self, ctx: &mut ContextWrite) -> bool {
        let Some(model) = ctx.model() else {
            return false;
        };
        let Some(_prot) = ctx.protocol() else {
            return false;
        };
        // IGES model check: prefer IgesEntityInfo adapter or type_name probe.
        let is_iges = as_iges_info(model.as_ref()).is_some()
            || (0..model.nb_entities()).any(|i| {
                let tn = model.type_name(i + 1);
                tn.contains("IGES") || tn.is_empty()
            });
        if !is_iges && model.nb_entities() > 0 {
            // Still attempt write for EmptyModel-less IGES adapters.
        }

        let path = Path::new(ctx.file_name());
        let mut stream = match File::create(path) {
            Ok(f) => f,
            Err(_) => {
                ctx.add_fail("IGES File could not be created");
                println!(" - IGES File could not be created : {}", ctx.file_name());
                return false;
            }
        };
        println!(
            " IGES File Name : {} ({} ents) ",
            ctx.file_name(),
            model.nb_entities()
        );

        let nbmod = ctx.nb_modifiers();
        for numod in 1..=nbmod {
            ctx.set_modifier(numod);
            // FileModifier Perform UNPORTED — modifiers recorded only.
            print!(" .. FileMod.{numod}");
            if ctx.is_for_all() {
                print!(" (all model)");
            } else {
                print!(" ({} entities)", ctx.selected_entities().len());
            }
        }

        // Full IGESData_IGESWriter SendModel/Print UNPORTED — emit entity table stub.
        print!(" Write ");
        if self.mode_fnes {
            // WriteMode = 10 in OCCT FNES path.
        }
        let mut ok = writeln!(stream, "IGES stub export nb={}", model.nb_entities()).is_ok();
        for i in 1..=model.nb_entities() {
            let line = format!(
                "DE {} type={} ",
                i,
                model.type_name(i)
            );
            ok = writeln!(stream, "{line}").is_ok() && ok;
        }
        println!(" Done");
        // UNPORTED: IGESData_IGESWriter::SendModel + Print (WorkLibrary.cxx:151-158)
        let _ = work_library_read_file_as_model;
        ok
    }

    fn copy_model(
        &self,
        original: &dyn InterfaceModel,
        new_model: &mut dyn InterfaceModel,
        list: &EntityIterator,
    ) -> bool {
        self.inner.copy_model(original, new_model, list)
    }

    fn dump_entity(
        &self,
        model: &dyn InterfaceModel,
        protocol: &dyn Protocol,
        entity: i32,
        level: i32,
    ) -> String {
        let mut s = format!(" --- Entity {entity}");
        if let Some(info) = as_iges_info(model) {
            if let Some(t) = info.iges_type_number(entity) {
                let f = info.iges_form_number(entity).unwrap_or(0);
                s.push_str(&format!(" Type {t} Form {f}"));
            }
        } else {
            s.push_str(&format!(" Type cdl : {}", model.type_name(entity)));
        }
        // UNPORTED: IGESData_IGESDumper Dump (WorkLibrary.cxx:247-256)
        let _ = (protocol, level);
        s
    }

    fn dump_levels(&self) -> (i32, i32) {
        self.inner.dump_levels()
    }
    fn set_dump_levels(&mut self, def: i32, max: i32) {
        self.inner.set_dump_levels(def, max);
    }
    fn set_dump_help(&mut self, level: i32, help: &str) {
        self.inner.set_dump_help(level, help);
    }
    fn dump_help(&self, level: i32) -> &str {
        self.inner.dump_help(level)
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Expose dump state type for callers.
pub type DumpState = WorkLibraryDumpState;
