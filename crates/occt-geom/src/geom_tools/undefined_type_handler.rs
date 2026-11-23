//! `GeomTools_UndefinedTypeHandler` — extension point for unknown geom types.
//!
//! Source: `GeomTools_UndefinedTypeHandler.cxx` / `.hxx`, `GeomTools.cxx`
//! `SetUndefinedTypeHandler` / `GetUndefinedTypeHandler`.
//!
//! The default handler prints a diagnostic and leaves the stream / handle
//! untouched on Read (null slot). Applications may install a custom handler
//! to serialize proprietary curve / surface subtypes.

use std::sync::{Arc, RwLock};

use occt_geom2d::curve::Curve2d;

use crate::curve::Curve;
use crate::surface::Surface;

/// `GeomTools_UndefinedTypeHandler` virtual interface.
pub trait UndefinedTypeHandler: Send + Sync {
    /// `PrintCurve` (`cxx:28-39`).
    fn print_curve(&self, _c: &dyn Curve, out: &mut String, compact: bool) {
        if compact {
            eprintln!("****** UNKNOWN CURVE TYPE ******");
        } else {
            out.push_str("****** UNKNOWN CURVE TYPE ******\n");
        }
    }

    /// `ReadCurve` (`cxx:44-48`): default leaves `C` null and consumes no tokens.
    fn read_curve(
        &self,
        _ctype: i32,
        _tokens: &mut dyn Iterator<Item = String>,
    ) -> Option<Arc<dyn Curve>> {
        None
    }

    /// `PrintCurve2d` (`cxx:53-64`).
    fn print_curve2d(&self, _c: &dyn Curve2d, out: &mut String, compact: bool) {
        if compact {
            eprintln!("****** UNKNOWN CURVE2d TYPE ******");
        } else {
            out.push_str("****** UNKNOWN CURVE2d TYPE ******\n");
        }
    }

    /// `ReadCurve2d` (`cxx:69-74`).
    fn read_curve2d(
        &self,
        _ctype: i32,
        _tokens: &mut dyn Iterator<Item = String>,
    ) -> Option<Arc<dyn Curve2d>> {
        None
    }

    /// `PrintSurface` (`cxx:79-90`).
    fn print_surface(&self, _s: &dyn Surface, out: &mut String, compact: bool) {
        if compact {
            eprintln!("****** UNKNOWN SURFACE TYPE ******");
        } else {
            out.push_str("****** UNKNOWN SURFACE TYPE ******\n");
        }
    }

    /// `ReadSurface` (`cxx:93-98`).
    fn read_surface(
        &self,
        _stype: i32,
        _tokens: &mut dyn Iterator<Item = String>,
    ) -> Option<Arc<dyn Surface>> {
        None
    }
}

/// Default handler (`new GeomTools_UndefinedTypeHandler`).
#[derive(Debug, Default, Clone, Copy)]
pub struct DefaultUndefinedTypeHandler;

impl UndefinedTypeHandler for DefaultUndefinedTypeHandler {}

static ACTIVE_HANDLER: std::sync::OnceLock<RwLock<Arc<dyn UndefinedTypeHandler>>> =
    std::sync::OnceLock::new();

fn handler_slot() -> &'static RwLock<Arc<dyn UndefinedTypeHandler>> {
    ACTIVE_HANDLER.get_or_init(|| RwLock::new(Arc::new(DefaultUndefinedTypeHandler)))
}

/// `GeomTools::SetUndefinedTypeHandler`.
pub fn set_undefined_type_handler(handler: Arc<dyn UndefinedTypeHandler>) {
    if let Ok(mut g) = handler_slot().write() {
        *g = handler;
    }
}

/// `GeomTools::GetUndefinedTypeHandler`.
pub fn get_undefined_type_handler() -> Arc<dyn UndefinedTypeHandler> {
    handler_slot()
        .read()
        .map(|g| g.clone())
        .unwrap_or_else(|_| Arc::new(DefaultUndefinedTypeHandler))
}
