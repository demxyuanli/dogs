//! `STEPSelections` package (`TKDESTEP/STEPSelections`).
//!
//! Graph-driven explorers / counters for STEP shape assembly structure.

mod assembly_component;
mod assembly_explorer;
mod assembly_link;
mod counter;
mod select_assembly;
mod select_derived;
mod select_faces;
mod select_for_transfer;
mod select_gs_curves;
mod select_instances;

pub use assembly_component::AssemblyComponent;
pub use assembly_explorer::AssemblyExplorer;
pub use assembly_link::AssemblyLink;
pub use counter::Counter;
pub use select_assembly::SelectAssembly;
pub use select_derived::{SelectDerived, StepReadWriteModule};
pub use select_faces::SelectFaces;
pub use select_for_transfer::SelectForTransfer;
pub use select_gs_curves::SelectGsCurves;
pub use select_instances::SelectInstances;

use crate::if_select::model::InterfaceModel;

/// Uppercased STEP type name helper.
pub(crate) fn type_of(model: &dyn InterfaceModel, id: i32) -> String {
    model.type_name(id).to_ascii_uppercase()
}

pub(crate) fn is_kind(model: &dyn InterfaceModel, id: i32, needle: &str) -> bool {
    type_of(model, id).contains(needle)
}
