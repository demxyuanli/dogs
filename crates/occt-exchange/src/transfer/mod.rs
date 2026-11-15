//! `Transfer` package (`TKXSBase/Transfer`) — Process / Binder kernel.
//!
//! Part A owns the Transfer API used by XSControl and STEP/IGES actors.

pub mod actor;
pub mod binder;
pub mod finder;
pub mod process;
pub mod result;
pub mod shape_result;
pub mod status;
pub mod transfer_dispatch;
pub mod transfer_input;
pub mod transfer_output;

pub use actor::{
    ActorDispatch, ActorOfFinderProcess, ActorOfTransientProcess, ActorReadHandle,
    ActorWriteHandle, NullActorOfFinderProcess, NullActorOfTransientProcess,
};
pub use binder::{
    get_typed_result, Binder, BinderHandle, BinderOfTransientInteger, MultipleBinder,
    SimpleBinderOfTransient, TransientListBinder, VoidBinder,
};
pub use finder::{
    DataInfo, FindHasher, Finder, FinderHandle, FinderKey, MapContainer, ShapeMapper,
    TransientMapper,
};
pub use process::{
    ContextMap, FinderProcess, IteratorOfProcessForFinder, IteratorOfProcessForTransient,
    ProcessForFinder, ProcessForTransient, TransferIterator, TransientProcess,
};
pub use result::{ResultFromModel, ResultFromTransient};
pub use shape_result::{
    as_simple, binder_from_shape, shape_result, shape_result_from_binder, shapes_from_process,
};
pub use status::{
    CheckStatus, StatusExec, StatusResult, TransferDeadLoop, TransferFailure, UndefMode,
};
pub use transfer_dispatch::{DispatchControl, TransferDispatch};
pub use transfer_input::TransferInput;
pub use transfer_output::TransferOutput;
