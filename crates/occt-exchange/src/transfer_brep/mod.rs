//! `TransferBRep` package (`TKXSBase/TransferBRep`).
//!
//! Shape-oriented binders and helpers on top of [`crate::transfer`].

mod binder_of_shape;
mod checks;
mod reader;
mod result_info;
mod shape_list_binder;
mod shapes;

pub use binder_of_shape::{BinderOfShape, ShapeBinder};
pub use checks::{
    check_from_messages, check_object, checked, checked_shapes, result_check_list,
};
pub use reader::TransferBRepReader;
pub use result_info::TransferResultInfo;
pub use shape_list_binder::ShapeListBinder;
pub use shapes::{
    result_from_shape, set_shape_result, set_transient_from_shape, shape_mapper_key, shape_result,
    shape_result_from_binder, shape_state, shapes_from_list, shapes_from_process,
    transient_from_shape, ShapeAppend,
};
