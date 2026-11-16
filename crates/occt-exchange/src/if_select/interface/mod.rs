//! Interface package pieces used by IFSelect Graph / ShareTool / Transfer.
//!
//! Ports from `TKXSBase/Interface` (Batch34 / Batch38 pad).

mod bit_map;
mod category;
mod check;
mod check_iterator;
mod check_tool;
mod cumulate;
mod entity_cluster;
mod entity_iterator;
mod entity_list;
mod file_parameter;
mod file_reader_data;
mod file_reader_tool;
mod float_writer;
mod g_tool;
mod general_module_ext;
mod int_list;
mod line_buffer;
mod model_table;
mod msg;
mod param_set;
mod report_entity;
mod share_flags;
mod share_tool;
mod stat;
mod static_param;
mod undefined_content;

pub use bit_map::BitMap;
pub use category::Category;
pub use check::Check;
pub use check_iterator::CheckIterator as InterfaceCheckIterator;
pub use check_tool::CheckTool;
pub use cumulate::Cumulate;
pub use entity_cluster::{EntityCluster, EntityHandle};
pub use entity_iterator::EntityIterator as InterfaceEntityIterator;
pub use entity_list::EntityList;
pub use file_parameter::{FileParameter, ParamType};
pub use file_reader_data::FileReaderData;
pub use file_reader_tool::{
    FileReaderMessenger, FileReaderTool, NullMessenger, RecordNum, VecMessenger,
};
pub use float_writer::FloatWriter;
pub use g_tool::{
    ClassNumber, CopyCaseSink, GTool, GeneralLib, GeneralModule,
};
pub use general_module_ext::{
    copy_case_with_model, fill_shared_case, GeneralModuleDefaults, IgesGeneralModule,
    SharedCollector, StepGeneralModule,
};
pub use int_list::IntList;
pub use line_buffer::LineBuffer;
pub use model_table::{DataState, ModelEntity, ModelTable, SharedModelTable};
pub use msg::Msg;
pub use param_set::ParamSet;
pub use report_entity::ReportEntity;
pub use share_flags::ShareFlags;
pub use share_tool::ShareTool;
pub use stat::Stat;
pub use static_param::{Static, StaticKind};
pub use undefined_content::UndefinedContent;
