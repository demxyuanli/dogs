//! `IGESSelect_WorkLibrary::ReadFile` (`IGESSelect_WorkLibrary.cxx:73-99`).

use std::any::Any;
use std::path::Path;
use std::sync::Arc;

use super::iges_data_iges_model::IgesModel;
use super::iges_file_read::iges_file_read;
use crate::if_select::model::InterfaceModel;

pub(in crate::iges_read) fn work_library_read_file(path: &Path) -> Result<IgesModel, String> {
    // status < 0 is "file not found"; status > 0 is a read error. Both fail
    // the load and null the model (`cxx:84-98`). `iges_file_read` returns
    // those as `Err`.
    iges_file_read(path)
}

/// Adapter so an [`IgesModel`] sits behind [`InterfaceModel`] for IFSelect.
#[derive(Debug, Clone)]
struct IgesModelAsInterface {
    model: IgesModel,
}

impl InterfaceModel for IgesModelAsInterface {
    fn nb_entities(&self) -> i32 {
        let n = self.model.entities.len();
        if n == 0 {
            0
        } else {
            (n - 1) as i32
        }
    }

    fn type_name(&self, num: i32) -> &str {
        let _ = num;
        "IGESData_IGESEntity"
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// `IGESSelect_WorkLibrary::ReadFile` status + model for [`crate::if_select::io::WorkLibrary`].
///
/// Returns `(status, model)` with status 0 OK, `<0` not found, `>0` read error
/// (`cxx:84-98`).
pub(crate) fn work_library_read_file_as_model(
    path: &Path,
) -> (i32, Option<Arc<dyn InterfaceModel>>) {
    match work_library_read_file(path) {
        Ok(model) => (0, Some(Arc::new(IgesModelAsInterface { model }))),
        Err(e) => {
            let status = if e.contains("not found") || e.contains("No such file") {
                -1
            } else {
                1
            };
            (status, None)
        }
    }
}
