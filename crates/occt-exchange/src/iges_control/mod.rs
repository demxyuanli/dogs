//! `IGESControl` package (`TKDEIGES/IGESControl`).
//!
//! Controller + ActorWrite wiring onto [`crate::xs_control`].

mod actor_write;
mod controller;

pub use actor_write::ActorWrite;
pub use controller::IgesController;
