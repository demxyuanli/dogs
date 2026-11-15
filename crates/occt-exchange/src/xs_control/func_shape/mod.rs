//! `XSControl_FuncShape` (`XSControl_FuncShape.cxx`).
//!
//! Draw/IFSelect Act command bodies that need a live SessionPilot are recorded
//! as registered names in [`Init`]. Portable helpers `MoreShapes` / `FileAndVar`
//! / `IsEqualSubShape` are ported fully.

mod helpers;
mod init;

pub use helpers::{file_and_var, is_equal_sub_shape, more_shapes};
pub use init::{init, registered_commands, FuncShapeCommand};
