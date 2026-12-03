//! Helpers from `STEPControl_ActorWrite.cxx` (hasGeometry / IsManifold /
//! UsedTolerance / getNMSSR / separateShape / mergeInfo / transferVertex).
//!
//! Split by concern; every item is re-exported so `use ...actor_write::helpers::{...}`
//! keeps the same surface:
//!
//! * `actor_helpers.rs`  - `STEPControl_ActorWrite::hasGeometry` / `IsManifold` /
//!                         `UsedTolerance` / `getNMSSR` / `mergeInfo` /
//!                         `separateShape` / `transferVertex`.
//! * `geom_items.rs`     - binder to `StepGeomItem` plumbing, ref scan, drafts.
//! * `format_entity.rs`  - `STEPConstruct_Part` entity text (`MakeStepEdge`).
//! * `units.rs`          - `STEPConstruct_UnitContext` geom representation context.
//! * `reps.rs`           - shape representation / SDR / NAUO counterparts.
//! * `shape_utils.rs`    - small `TopExp`-style shape collectors.

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::brep_tool::BRepTool;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Compound, Edge, Face, TopoShape};
use occt_topo::topo_tools::{
    children_keep_orientation, explorer_shapes, explorer_shapes_avoiding, is_same, shapes_of,
    AncestorMap,
};

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Msg;
use crate::if_select::interface::ModelEntity;
use crate::transfer::binder::{BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::super::write_params::{StepDataFactors, StepWriteParams};


mod actor_helpers;
mod format_entity;
mod geom_items;
mod reps;
mod shape_utils;
mod units;

pub use actor_helpers::*;
pub use format_entity::*;
pub use geom_items::*;
pub use reps::*;
pub use shape_utils::*;
pub use units::*;

/// STEP representation / topology item bound into FinderProcess.
///
/// Carries nested refs and numeric fields so TopoDSToStep makers emit real
/// geometry trees (CARTESIAN_POINT / DIRECTION / EDGE_CURVE / ...) instead of
/// bare type-name drafts.
#[derive(Debug)]
pub struct StepGeomItem {
    pub type_name: String,
    pub entity_id: Option<EntityId>,
    /// Nested STEP items (Init attributes that are entity refs).
    pub refs: Vec<Arc<StepGeomItem>>,
    /// Refs filled in after the handle was shared, mirroring an OCCT handle
    /// that is `Init`-ed without items and gets them later through a setter on
    /// the same object (`ShapeRepresentation::SetItems`,
    /// `ActorWrite.cxx:1817-1885`). When `Some`, it replaces `refs` at emit
    /// time; the assembled compound's `ShapeRepresentation` is created before
    /// its component loop (so every child `CDSR` can name it) and only then
    /// receives its item list.
    pub late_refs: std::sync::Mutex<Option<Vec<Arc<StepGeomItem>>>>,
    /// `SURFACE_CURVE` / `SEAM_CURVE` associated_geometry slots filled later by
    /// `MakeStepFace` without replacing the Arc EdgeCurve already holds
    /// (`MakeStepFace.cxx:447-458` mutates the same handle).
    pub assoc_geom: std::sync::Mutex<Vec<Arc<StepGeomItem>>>,
    /// Numeric / boolean payload (coords, scale, same_sense as 0/1).
    pub reals: Vec<f64>,
    pub name: String,
    /// OwnParams text when known (`Part` / `ContextTool` drafts). `#N` inside
    /// are remapped via [`ModelEntity::shared`] at WriteFile time.
    pub args: Vec<String>,
}

impl Clone for StepGeomItem {
    fn clone(&self) -> Self {
        Self {
            type_name: self.type_name.clone(),
            entity_id: self.entity_id,
            refs: self.refs.clone(),
            late_refs: std::sync::Mutex::new(self.late_refs.lock().unwrap().clone()),
            assoc_geom: std::sync::Mutex::new(self.assoc_geom.lock().unwrap().clone()),
            reals: self.reals.clone(),
            name: self.name.clone(),
            args: self.args.clone(),
        }
    }
}

impl StepGeomItem {
    pub fn new(type_name: impl Into<String>) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: None,
            refs: Vec::new(),
            late_refs: std::sync::Mutex::new(None),
            assoc_geom: std::sync::Mutex::new(Vec::new()),
            reals: Vec::new(),
            name: String::new(),
            args: Vec::new(),
        }
    }

    pub fn with_id(type_name: impl Into<String>, id: EntityId) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: Some(id),
            refs: Vec::new(),
            late_refs: std::sync::Mutex::new(None),
            assoc_geom: std::sync::Mutex::new(Vec::new()),
            reals: Vec::new(),
            name: String::new(),
            args: Vec::new(),
        }
    }

    /// Push a PCURVE into associated_geometry (shared-handle safe).
    pub fn push_assoc(&self, r: Arc<StepGeomItem>) {
        self.assoc_geom.lock().unwrap().push(r);
    }

    /// Replace associated_geometry slot `i` (0-based among assoc slots).
    pub fn set_assoc(&self, i: usize, r: Arc<StepGeomItem>) {
        let mut g = self.assoc_geom.lock().unwrap();
        if i < g.len() {
            g[i] = r;
        } else if i == g.len() {
            g.push(r);
        }
    }

    pub fn assoc_len(&self) -> usize {
        self.assoc_geom.lock().unwrap().len()
    }

    pub fn with_refs(mut self, refs: Vec<Arc<StepGeomItem>>) -> Self {
        self.refs = refs;
        self
    }

    pub fn with_reals(mut self, reals: Vec<f64>) -> Self {
        self.reals = reals;
        self
    }

    pub fn with_args(mut self, args: Vec<String>) -> Self {
        self.args = args;
        self
    }

    pub fn push_ref(&mut self, r: Arc<StepGeomItem>) {
        self.refs.push(r);
    }

    /// `ShapeRepresentation::SetItems` on an already-shared handle: the item
    /// list of a representation created before its component loop
    /// (`ActorWrite.cxx:1878-1879`).
    pub fn set_late_refs(&self, refs: Vec<Arc<StepGeomItem>>) {
        *self.late_refs.lock().unwrap() = Some(refs);
    }

    /// Refs to emit: the late-filled list once a setter ran, else the `Init`
    /// list.
    pub fn effective_refs(&self) -> Vec<Arc<StepGeomItem>> {
        match self.late_refs.lock().unwrap().clone() {
            Some(r) => r,
            None => self.refs.clone(),
        }
    }

    pub fn as_entity(&self) -> ModelEntity {
        ModelEntity::new(self.type_name.clone(), Arc::new(self.clone()) as _)
    }
}
