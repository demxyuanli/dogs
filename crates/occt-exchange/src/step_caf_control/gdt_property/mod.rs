//! `STEPCAFControl_GDTProperty` (`STEPCAFControl_GDTProperty.cxx`).
//!
//! Tessellation / LimitsAndFits STEP entity construction that needs the full
//! STEP schema is UNPORTED; name and enum mapping tables follow the cxx.

mod dim_names;
mod enums;
mod geom_tol;
mod modifiers;

pub use dim_names::*;
pub use enums::*;
pub use geom_tol::*;
pub use modifiers::*;

/// Empty constructor (`hxx`).
#[derive(Debug, Default, Clone, Copy)]
pub struct GdtProperty;

impl GdtProperty {
    pub fn new() -> Self {
        Self
    }
}
