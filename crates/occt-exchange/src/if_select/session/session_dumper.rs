//! `IFSelect_SessionDumper` (`IFSelect_SessionDumper.cxx`).

use std::sync::{Arc, Mutex, OnceLock};

use super::session_file::SessionFile;

/// `IFSelect_SessionDumper`.
pub trait SessionDumper: Send + Sync {
    fn next(&self) -> Option<Arc<dyn SessionDumper>>;
    fn write_own(&self, file: &mut SessionFile, type_name: &str) -> bool;
    fn read_own(&self, file: &mut SessionFile, type_name: &str) -> Option<String>;
}

struct Library {
    first: Option<Arc<dyn SessionDumper>>,
}

fn library() -> &'static Mutex<Library> {
    static LIB: OnceLock<Mutex<Library>> = OnceLock::new();
    LIB.get_or_init(|| Mutex::new(Library { first: None }))
}

/// Push a dumper to the front of the library (`cxx:28-39`).
pub fn register_dumper(dumper: Arc<dyn SessionDumper>) {
    let mut lib = library().lock().unwrap_or_else(|e| e.into_inner());
    // BasicDumper once-init is performed by BasicDumper::ensure_library.
    lib.first = Some(dumper);
}

pub fn first_dumper() -> Option<Arc<dyn SessionDumper>> {
    library()
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .first
        .clone()
}
