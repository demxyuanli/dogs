//! Build an `InterfaceModel` table from STEP physical file text.
//!
//! Used by `StepSelect_WorkLibrary::ReadFile` so ActorRead can Recognize by
//! type name and decode typed `StepGeom_*` payloads for StepToGeom /
//! StepToTopoDS without duplicating the BRep geometry reader.

use std::sync::Arc;

use crate::if_select::model::InterfaceModel;

use super::read_geometry::data_section;
use super::step_model::StepInterfaceModel;
use super::transfer::{parse_records, parse_str, split_top};

/// Parse STEP content into a [`StepInterfaceModel`] implementing [`InterfaceModel`].
pub fn load_step_interface_model(content: &str) -> Result<Arc<dyn InterfaceModel>, String> {
    let data = data_section(content)?;
    let records = parse_records(data)?;
    let preprocessor_version = extract_preprocessor_version(content);
    let model = StepInterfaceModel::from_records_with_header(records, preprocessor_version);
    Ok(Arc::new(model) as Arc<dyn InterfaceModel>)
}

/// `HeaderSection_FileName::PreprocessorVersion` (`ActorRead.cxx:386`).
///
/// `FILE_NAME(name, timestamp, (authors), (orgs), preprocessor, origin, auth)`.
pub(crate) fn extract_preprocessor_version(content: &str) -> Option<String> {
    let header_start = content.find("HEADER;")?;
    let after = &content[header_start + 7..];
    let header_end = after.find("ENDSEC;")?;
    let header = &after[..header_end];
    let upper = header.to_ascii_uppercase();
    let key = "FILE_NAME";
    let pos = upper.find(key)?;
    let rest = header[pos + key.len()..].trim_start();
    if !rest.starts_with('(') {
        return None;
    }
    let mut depth = 0i32;
    let mut end = None;
    for (i, c) in rest.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    end = Some(i);
                    break;
                }
            }
            _ => {}
        }
    }
    let end = end?;
    let inner = &rest[1..end];
    let args = split_top(inner);
    // 5th attribute (0-based index 4).
    let raw = args.get(4)?;
    let s = parse_str(raw);
    if s.is_empty() || s == "$" {
        None
    } else {
        Some(s)
    }
}
