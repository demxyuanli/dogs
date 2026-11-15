//! Build an `InterfaceModel` table from STEP physical file text.
//!
//! Used by `StepSelect_WorkLibrary::ReadFile` so ActorRead can Recognize by
//! type name and decode typed `StepGeom_*` payloads for StepToGeom /
//! StepToTopoDS without duplicating the BRep geometry reader.

use std::sync::Arc;

use crate::if_select::model::InterfaceModel;

use super::read_geometry::data_section;
use super::step_model::StepInterfaceModel;
use super::transfer::parse_records;

/// Parse STEP content into a [`StepInterfaceModel`] implementing [`InterfaceModel`].
pub fn load_step_interface_model(content: &str) -> Result<Arc<dyn InterfaceModel>, String> {
    let data = data_section(content)?;
    let records = parse_records(data)?;
    let model = StepInterfaceModel::from_records(records);
    Ok(Arc::new(model) as Arc<dyn InterfaceModel>)
}
