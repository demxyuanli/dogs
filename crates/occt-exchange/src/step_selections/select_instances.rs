//! `STEPSelections_SelectInstances` (`STEPSelections_SelectInstances.cxx`).

use std::collections::HashSet;
use std::sync::Mutex;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::SelectDeductState;
use crate::if_select::selection::{SelectExplore, SelectExploreState};
use crate::if_select::selection::SelectionIterator;
use crate::if_select::selection::Selection;
use crate::step::construct::Assembly;

use super::is_kind;

/// Collect instance entities under ShapeDefinitionRepresentation roots.
pub struct SelectInstances {
    state: SelectExploreState,
    cached_model_nb: Mutex<i32>,
    cached_entities: Mutex<Vec<EntityId>>,
}

impl Default for SelectInstances {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectInstances {
    pub fn new() -> Self {
        Self {
            state: SelectExploreState::new(-1),
            cached_model_nb: Mutex::new(0),
            cached_entities: Mutex::new(Vec::new()),
        }
    }

    pub fn deduct_mut(&mut self) -> &mut SelectDeductState {
        &mut self.state.deduct
    }

    fn add_all_sharings(start: EntityId, graph: &GraphView, explored: &mut EntityIterator) {
        if start <= 0 {
            return;
        }
        for &sub in graph.shareds(start).items() {
            explored.add_item(sub);
            Self::add_all_sharings(sub, graph, explored);
        }
    }

    fn add_instances(start: EntityId, graph: &GraphView, explored: &mut EntityIterator) {
        if start <= 0 {
            return;
        }
        explored.add_item(start);
        let model = graph.model();

        if is_kind(model.as_ref(), start, "SHAPE_DEFINITION_REPRESENTATION") {
            for &sub in graph.shareds(start).items() {
                if is_kind(model.as_ref(), sub, "SHAPE_REPRESENTATION")
                    || is_kind(model.as_ref(), sub, "REPRESENTATION")
                {
                    Self::add_instances(sub, graph, explored);
                }
                if is_kind(model.as_ref(), sub, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
                    Self::add_instances(sub, graph, explored);
                }
            }
            return;
        }

        if is_kind(model.as_ref(), start, "SHAPE_REPRESENTATION")
            && !is_kind(model.as_ref(), start, "RELATIONSHIP")
        {
            for &item in graph.shareds(start).items() {
                Self::add_instances(item, graph, explored);
            }
            return;
        }

        if is_kind(model.as_ref(), start, "FACETED_BREP")
            || is_kind(model.as_ref(), start, "BREP_WITH_VOIDS")
            || is_kind(model.as_ref(), start, "MANIFOLD_SOLID_BREP")
            || is_kind(model.as_ref(), start, "SHELL_BASED_SURFACE_MODEL")
            || is_kind(model.as_ref(), start, "GEOMETRIC_SET")
            || is_kind(model.as_ref(), start, "FACE_SURFACE")
            || is_kind(model.as_ref(), start, "ADVANCED_FACE")
            || is_kind(model.as_ref(), start, "MAPPED_ITEM")
        {
            Self::add_all_sharings(start, graph, explored);
            return;
        }

        if is_kind(model.as_ref(), start, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            let mut rep1 = 0i32;
            let mut rep2 = 0i32;
            let mut nauo_relating = 0i32;
            let mut nauo_related = 0i32;
            for &s in graph.shareds(start).items() {
                if is_kind(model.as_ref(), s, "REPRESENTATION_RELATIONSHIP")
                    || is_kind(model.as_ref(), s, "SHAPE_REPRESENTATION_RELATIONSHIP")
                {
                    let reps: Vec<EntityId> = graph.shareds(s).items().to_vec();
                    if !reps.is_empty() {
                        rep1 = reps[0];
                    }
                    if reps.len() > 1 {
                        rep2 = reps[1];
                    }
                }
                if is_kind(model.as_ref(), s, "PRODUCT_DEFINITION_SHAPE") {
                    for &n in graph.shareds(s).items() {
                        if is_kind(model.as_ref(), n, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                            let ends: Vec<EntityId> = graph.shareds(n).items().to_vec();
                            if ends.len() >= 2 {
                                nauo_relating = ends[0];
                                nauo_related = ends[1];
                            }
                        }
                    }
                }
            }
            let reversed = Assembly::check_srr_reverses_nauo(
                graph,
                start,
                nauo_related,
                nauo_relating,
                rep1,
                rep2,
            );
            let rep = if reversed { rep2 } else { rep1 };
            if rep > 0 {
                for &sdr in graph.sharings(rep).items() {
                    if is_kind(model.as_ref(), sdr, "SHAPE_DEFINITION_REPRESENTATION") {
                        Self::add_instances(sdr, graph, explored);
                    }
                }
            }
            return;
        }

        if is_kind(model.as_ref(), start, "SHAPE_REPRESENTATION_RELATIONSHIP")
            || is_kind(model.as_ref(), start, "REPRESENTATION_RELATIONSHIP")
        {
            for &a in graph.shareds(start).items() {
                Self::add_instances(a, graph, explored);
            }
        }
    }

    fn ensure_cache(&self, g: &GraphView) -> Vec<EntityId> {
        let nb = g.model().nb_entities();
        let mut cached_nb = self.cached_model_nb.lock().unwrap_or_else(|e| e.into_inner());
        let mut cached = self.cached_entities.lock().unwrap_or_else(|e| e.into_inner());
        if *cached_nb != nb || cached.is_empty() {
            let mut entities = EntityIterator::new();
            for &root in g.root_entities().items() {
                Self::add_instances(root, g, &mut entities);
            }
            *cached = entities.items().to_vec();
            *cached_nb = nb;
        }
        cached.clone()
    }
}

impl Selection for SelectInstances {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let entities = self.ensure_cache(g);
        let input = self.state.deduct.input_result(g);
        if !input.is_empty() {
            let filter: HashSet<EntityId> = input.items().iter().copied().collect();
            let mut result = EntityIterator::new();
            for &e in &entities {
                if filter.contains(&e) {
                    result.add_item(e);
                }
            }
            return result;
        }
        EntityIterator::from_ids(entities)
    }

    fn has_unique_result(&self) -> bool {
        true
    }

    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
}

impl SelectExplore for SelectInstances {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }

    fn explore(
        &self,
        _level: i32,
        _start: EntityId,
        _g: &GraphView,
        _explored: &mut EntityIterator,
    ) -> bool {
        false
    }

    fn explore_label(&self) -> String {
        "Instances".into()
    }
}
