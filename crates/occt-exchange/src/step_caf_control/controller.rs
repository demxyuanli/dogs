//! `STEPCAFControl_Controller` (`STEPCAFControl_Controller.cxx`).

use std::sync::OnceLock;

use crate::if_select::{Static, StaticKind};

use super::actor_write::ActorWrite;

/// `STEPCAFControl_Controller` — registers CAF write actor and statics.
#[derive(Debug, Default)]
pub struct Controller {
    pub adaptor_write: ActorWrite,
}

impl Controller {
    /// `STEPCAFControl_Controller()` (`cxx:28-32`).
    pub fn new() -> Self {
        Self {
            adaptor_write: ActorWrite::new(),
        }
    }

    /// `Init` (`cxx:36-76`) — one-shot static registration.
    pub fn init() -> bool {
        static DONE: OnceLock<bool> = OnceLock::new();
        if *DONE.get_or_init(|| {
            let _ctl = Controller::new();
            // Interface_Static enums for sub-shape name read/write (`cxx:61-73`).
            let _ = Static::init(
                "write.stepcaf.subshapes.name",
                StaticKind::Integer,
                "0",
            );
            let _ = Static::init(
                "read.stepcaf.subshapes.name",
                StaticKind::Integer,
                "0",
            );
            true
        }) {
            return true;
        }
        true
    }
}
