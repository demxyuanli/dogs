//! `IGESSelect` package — Select*/Sign*/Disp* + WorkLibrary WriteFile + Run.
//!
//! Source: `DataExchange/TKDEIGES/IGESSelect/`.

#![allow(dead_code)]

pub mod activator;
pub mod dispatch;
pub mod iges_entity_info;
pub mod iges_writer_model;
pub mod modifier;
pub mod run;
pub mod select;
pub mod sign;
pub mod view_sorter;
pub mod work_library;

pub use activator::IgesSelectActivator;
pub use dispatch::{DispPerDrawing, DispPerSingleView};
pub use iges_entity_info::{IgesEntityInfo, IgesInfoAdapter};
pub use iges_writer_model::IgesModelWriter;
pub use modifier::{
    AddGroup, AutoCorrect, ComputeStatus, FileModifier, FloatFormat, RebuildDrawings,
    RebuildGroups, SetGlobalParameter, SetVersion5, SplineToBSpline, UpdateCreationDate,
    UpdateFileName, UpdateLastChange,
};
pub use run::{run, what_iges};
pub use select::{
    SelectBasicGeom, SelectBypassGroup, SelectBypassSubfigure, SelectDrawingFrom, SelectFaces,
    SelectFromDrawing, SelectFromSingleView, SelectLevelNumber, SelectName, SelectPCurves,
    SelectSingleViewFrom, SelectSubordinate, SelectVisibleStatus,
};
pub use sign::{IgesName, IgesTypeForm, SignColor, SignLevelNumber, SignStatus};
pub use view_sorter::ViewSorter;
pub use work_library::IgesSelectWorkLibrary;

/// Register IGESSelect Activator command dictionary (`IGESSelect_Activator` ctor).
pub fn init_activator() {
    IgesSelectActivator::ensure_registered();
}
