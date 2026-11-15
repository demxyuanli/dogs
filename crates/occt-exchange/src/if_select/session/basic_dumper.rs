//! `IFSelect_BasicDumper` (`IFSelect_BasicDumper.cxx`) — type recognition skeleton.

use std::sync::{Arc, OnceLock};

use super::session_dumper::{register_dumper, SessionDumper};
use super::session_file::SessionFile;

/// `IFSelect_BasicDumper`.
pub struct BasicDumper;

impl BasicDumper {
    /// Ensures the library contains BasicDumper (`SessionDumper ctor` side-effect).
    pub fn ensure_library() {
        static ONCE: OnceLock<()> = OnceLock::new();
        ONCE.get_or_init(|| {
            register_dumper(Arc::new(BasicDumper));
        });
    }
}

impl SessionDumper for BasicDumper {
    fn next(&self) -> Option<Arc<dyn SessionDumper>> {
        None
    }

    fn write_own(&self, _file: &mut SessionFile, type_name: &str) -> bool {
        // Types with no own params return true; unknown returns false (`cxx:53-121`).
        matches!(
            type_name,
            "IFSelect_SelectModelRoots"
                | "IFSelect_SelectModelEntities"
                | "IFSelect_SelectPointed"
                | "IFSelect_SelectUnion"
                | "IFSelect_SelectIntersection"
                | "IFSelect_SelectDiff"
                | "IFSelect_SelectUnknownEntities"
                | "IFSelect_SelectErrorEntities"
                | "IFSelect_SelectIncorrectEntities"
                | "IFSelect_SelectRoots"
                | "IFSelect_SelectRootComps"
                | "IFSelect_SelectShared"
                | "IFSelect_SelectSharing"
                | "IFSelect_DispPerOne"
                | "IFSelect_DispGlobal"
                | "IFSelect_SelectEntityNumber"
                | "IFSelect_SelectRange"
                | "IFSelect_DispPerCount"
                | "IFSelect_TransformStandard"
        )
    }

    fn read_own(&self, _file: &mut SessionFile, type_name: &str) -> Option<String> {
        if self.write_own(&mut SessionFile::empty(), type_name) {
            Some(type_name.to_string())
        } else {
            None
        }
    }
}
