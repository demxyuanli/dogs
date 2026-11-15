//! `IFSelect_Transformer` (`IFSelect_Transformer.hxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::{InterfaceModel, Protocol};

/// `IFSelect_Transformer`.
pub trait Transformer: Send + Sync {
    /// `Perform` (`hxx:69-72`).
    fn perform(
        &mut self,
        g: &GraphView,
        protocol: &dyn Protocol,
        checks: &mut Vec<String>,
        new_mod: &mut Option<Arc<dyn InterfaceModel>>,
    ) -> bool;

    /// `ChangeProtocol` default keeps starting protocol (`hxx:81`).
    fn change_protocol(&self, _new_proto: &mut Option<Arc<dyn Protocol>>) -> bool {
        false
    }

    /// `Updated` (`hxx:88-89`).
    fn updated(&self, ent_from: EntityId) -> Option<EntityId>;

    fn label(&self) -> String;
}
