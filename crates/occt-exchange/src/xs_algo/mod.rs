//! `XSAlgo` package (`TKXSBase/XSAlgo`).
//!
//! Shape processing adaptor used by STEP/IGES Actor Read/Write.

mod shape_processor;
mod units_methods;

pub use shape_processor::{ParameterMap, ShapeProcessor};
pub use units_methods::{get_cascade_length_unit, set_cascade_length_unit};
