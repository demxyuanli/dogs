//! `XSControl` package (`TKXSBase/XSControl`).
//!
//! Composes on `if_select::WorkSession` / `WorkLibrary`. Transfer Process/Binder
//! come from `crate::transfer` (Part A). FuncShape helpers live in [`func_shape`].

mod connected_shapes;
mod controller;
pub mod func_shape;
mod helpers;
mod reader;
mod select_for_transfer;
mod sign_transfer_status;
mod transfer_reader;
mod transfer_writer;
mod utils;
mod vars;
mod work_session;
mod writer;

pub use connected_shapes::ConnectedShapes;
pub use controller::Controller;
pub use func_shape::{file_and_var, init as init_func_shape, more_shapes, registered_commands};
pub use helpers::{session_from_pilot, vars_from_pilot};
pub use reader::Reader;
pub use select_for_transfer::SelectForTransfer;
pub use sign_transfer_status::SignTransferStatus;
pub use transfer_reader::TransferReader;
pub use transfer_writer::TransferWriter;
pub use utils::Utils;
pub use vars::Vars;
pub use work_session::XsWorkSession;
pub use writer::Writer;
