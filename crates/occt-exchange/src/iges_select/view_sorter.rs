//! `IGESSelect_ViewSorter` (`IGESSelect_ViewSorter.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::io::PacketList;
use crate::if_select::model::InterfaceModel;

use super::iges_entity_info::as_iges_info;

const POUR_DRAWING: i32 = 404;

/// `IGESSelect_ViewSorter`.
pub struct ViewSorter {
    model: Option<Arc<dyn InterfaceModel>>,
    /// Unique entities added (order preserved).
    map: Vec<EntityId>,
    map_index: HashMap<EntityId, usize>,
    /// Distinct view/drawing items (1-based keys in items).
    items: Vec<EntityId>,
    item_index: HashMap<EntityId, usize>,
    /// Final sets after Sort*.
    finals: Vec<EntityId>,
    final_index: HashMap<EntityId, usize>,
    /// Per-entity item index (0 = remain).
    ind_item: Vec<i32>,
    /// Per-entity final index (0 = remain).
    ind_fin: Vec<i32>,
}

impl Default for ViewSorter {
    fn default() -> Self {
        Self::new()
    }
}

impl ViewSorter {
    pub fn new() -> Self {
        Self {
            model: None,
            map: Vec::new(),
            map_index: HashMap::new(),
            items: Vec::new(),
            item_index: HashMap::new(),
            finals: Vec::new(),
            final_index: HashMap::new(),
            ind_item: Vec::new(),
            ind_fin: Vec::new(),
        }
    }

    pub fn set_model(&mut self, model: Arc<dyn InterfaceModel>) {
        self.model = Some(model);
    }

    pub fn clear(&mut self) {
        self.map.clear();
        self.map_index.clear();
        self.items.clear();
        self.item_index.clear();
        self.finals.clear();
        self.final_index.clear();
        self.ind_item.clear();
        self.ind_fin.clear();
    }

    /// `AddEntity` (`cxx:75-121`).
    pub fn add_entity(&mut self, id: EntityId) -> bool {
        if id <= 0 {
            return false;
        }
        if self.map_index.contains_key(&id) {
            return false;
        }
        self.map_index.insert(id, self.map.len());
        self.map.push(id);

        let view = self.resolve_view(id);
        let mut viewindex = 0i32;
        if let Some(v) = view {
            if let Some(&idx) = self.item_index.get(&v) {
                viewindex = (idx + 1) as i32;
            } else {
                self.item_index.insert(v, self.items.len());
                self.items.push(v);
                viewindex = self.items.len() as i32;
            }
        }
        self.ind_item.push(viewindex);
        self.ind_fin.push(0);
        true
    }

    pub fn add_list(&mut self, list: &EntityIterator) {
        for &id in list.items() {
            let _ = self.add_entity(id);
        }
    }

    pub fn add_model(&mut self, model: &dyn InterfaceModel) {
        let nb = model.nb_entities();
        for i in 1..=nb {
            let _ = self.add_entity(i);
        }
    }

    pub fn nb_entities(&self) -> i32 {
        self.map.len() as i32
    }

    fn resolve_view(&self, id: EntityId) -> Option<EntityId> {
        let Some(model) = &self.model else {
            return None;
        };
        let Some(info) = as_iges_info(model.as_ref()) else {
            return None;
        };
        let ty = info.iges_type_number(id)?;
        if ty == POUR_DRAWING {
            return Some(id);
        }
        // ViewKindEntity: treat type 410 as view; else use view() field.
        if info.is_view_kind(id) {
            return Some(id);
        }
        info.view_entity(id)
    }

    /// `SortSingleViews` (`cxx:155-196`).
    pub fn sort_single_views(&mut self, also_frames: bool) {
        self.finals.clear();
        self.final_index.clear();
        let nb = self.ind_item.len();
        for i in 0..nb {
            let numitem = self.ind_item[i];
            let mut finalindex = 0i32;
            if numitem > 0 {
                let item = self.items[(numitem as usize) - 1];
                let mut ok = false;
                if also_frames {
                    if let Some(model) = &self.model {
                        if let Some(info) = as_iges_info(model.as_ref()) {
                            ok = info.iges_type_number(item) == Some(POUR_DRAWING);
                        }
                    }
                }
                if !ok {
                    if let Some(model) = &self.model {
                        if let Some(info) = as_iges_info(model.as_ref()) {
                            ok = info.is_single_view(item);
                        }
                    }
                }
                if ok {
                    if let Some(&idx) = self.final_index.get(&item) {
                        finalindex = (idx + 1) as i32;
                    } else {
                        self.final_index.insert(item, self.finals.len());
                        self.finals.push(item);
                        finalindex = self.finals.len() as i32;
                    }
                }
            }
            self.ind_fin[i] = finalindex;
        }
    }

    /// `SortDrawings` (`cxx:198-249`).
    ///
    /// Sharings walk needs Graph; without it, only entities that are themselves
    /// Drawing (404) become final sets (`UNPORTED: Graph::Sharings`).
    pub fn sort_drawings(&mut self, _g: &GraphView) {
        self.finals.clear();
        self.final_index.clear();
        let nb = self.ind_item.len();
        for i in 0..nb {
            let numitem = self.ind_item[i];
            let mut finalindex = 0i32;
            if numitem > 0 {
                let item = self.items[(numitem as usize) - 1];
                let mut drawing: Option<EntityId> = None;
                if let Some(model) = &self.model {
                    if let Some(info) = as_iges_info(model.as_ref()) {
                        if info.iges_type_number(item) == Some(POUR_DRAWING) {
                            drawing = Some(item);
                        } else {
                            // UNPORTED: Interface_Graph::Sharings for containing Drawing
                            // (IGESSelect_ViewSorter.cxx:225-237)
                            let _ = info;
                        }
                    }
                }
                if let Some(d) = drawing {
                    if let Some(&idx) = self.final_index.get(&d) {
                        finalindex = (idx + 1) as i32;
                    } else {
                        self.final_index.insert(d, self.finals.len());
                        self.finals.push(d);
                        finalindex = self.finals.len() as i32;
                    }
                }
            }
            self.ind_fin[i] = finalindex;
        }
    }

    pub fn nb_sets(&self, final_sets: bool) -> i32 {
        if final_sets {
            self.finals.len() as i32
        } else {
            self.items.len() as i32
        }
    }

    pub fn set_item(&self, num: i32, final_sets: bool) -> Option<EntityId> {
        if num <= 0 {
            return None;
        }
        if final_sets {
            self.finals.get((num as usize) - 1).copied()
        } else {
            self.items.get((num as usize) - 1).copied()
        }
    }

    /// `Sets` (`cxx:279-312`).
    pub fn sets(&self, final_sets: bool) -> Option<PacketList> {
        let model = self.model.clone()?;
        let mut list = PacketList::new(model);
        let nbs = self.nb_sets(final_sets);
        let nb = if final_sets {
            self.ind_fin.len()
        } else {
            self.ind_item.len()
        };
        for num in 1..=nbs {
            list.add_packet();
            for i in 0..nb {
                let idx = if final_sets {
                    self.ind_fin[i]
                } else {
                    self.ind_item[i]
                };
                if idx != num {
                    continue;
                }
                let _ = list.add(self.map[i]);
            }
        }
        Some(list)
    }
}
