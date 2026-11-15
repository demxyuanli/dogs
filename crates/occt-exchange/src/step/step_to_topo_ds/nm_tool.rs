//! `StepToTopoDS_NMTool` (`StepToTopoDS_NMTool.cxx` / `.hxx`).
//!
//! Non-manifold / I-DEAS representation-item maps and NM-edge registration
//! used by `TranslateVertex` / `TranslateEdge` and ActorRead.

use std::collections::HashMap;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{explorer_shapes, is_same};

/// `StepToTopoDS_NMTool`.
#[derive(Debug, Clone, Default)]
pub struct NmTool {
    /// `myActiveFlag` (`cxx:25` / `:61-73`).
    active: bool,
    /// `myIDEASCase` (`cxx:25` / `:175-191`).
    ideas_case: bool,
    /// `myRIMap` — RepresentationItem entity id → shape (`cxx:49-54`).
    ri_map: HashMap<usize, TopoShape>,
    /// `myRINamesMap` — RepresentationItem name → shape (`cxx:49-54`).
    ri_names_map: HashMap<String, TopoShape>,
    /// `myNMEdges` (`cxx:154-159`).
    nm_edges: Vec<TopoShape>,
}

impl NmTool {
    /// `StepToTopoDS_NMTool()` (`cxx:23-27`).
    pub fn new() -> Self {
        Self::default()
    }

    /// `Init(MapOfRI, MapOfRINames)` (`cxx:48-54`).
    pub fn init(
        &mut self,
        map_of_ri: HashMap<usize, TopoShape>,
        map_of_ri_names: HashMap<String, TopoShape>,
    ) {
        self.ri_map = map_of_ri;
        self.ri_names_map = map_of_ri_names;
    }

    /// `SetActive` (`cxx:61-64`).
    pub fn set_active(&mut self, is_active: bool) {
        self.active = is_active;
    }

    /// `IsActive` (`cxx:71-74`).
    pub fn is_active(&self) -> bool {
        self.active
    }

    /// ActorRead spelling of [`Self::set_active`] (non-manifold mode flag).
    pub fn set_non_manifold(&mut self, v: bool) {
        self.set_active(v);
    }

    /// ActorRead spelling of [`Self::is_active`].
    pub fn is_non_manifold(&self) -> bool {
        self.is_active()
    }

    /// `CleanUp` (`cxx:81-85`).
    pub fn clean_up(&mut self) {
        self.ri_map.clear();
        self.ri_names_map.clear();
    }

    /// `IsBound(RI)` (`cxx:92-95`).
    pub fn is_bound(&self, ri: usize) -> bool {
        self.ri_map.contains_key(&ri)
    }

    /// `IsBound(RIName)` (`cxx:102-105`).
    pub fn is_bound_name(&self, ri_name: &str) -> bool {
        self.ri_names_map.contains_key(ri_name)
    }

    /// `Bind(RI, S)` (`cxx:112-116`).
    pub fn bind(&mut self, ri: usize, s: &TopoShape) {
        self.ri_map.insert(ri, s.clone());
    }

    /// `Bind(RIName, S)` (`cxx:123-126`).
    pub fn bind_name(&mut self, ri_name: String, s: &TopoShape) {
        self.ri_names_map.insert(ri_name, s.clone());
    }

    /// `Find(RI)` (`cxx:133-136`).
    pub fn find(&self, ri: usize) -> Option<TopoShape> {
        self.ri_map.get(&ri).cloned()
    }

    /// `Find(RIName)` (`cxx:143-146`).
    pub fn find_name(&self, ri_name: &str) -> Option<TopoShape> {
        self.ri_names_map.get(ri_name).cloned()
    }

    /// `RegisterNMEdge` (`cxx:154-159`).
    pub fn register_nm_edge(&mut self, edge: &TopoShape) {
        if !self.is_edge_registered_as_nm(edge) {
            self.nm_edges.push(edge.clone());
        }
    }

    /// `IsSuspectedAsClosing` (`cxx:168-172`).
    pub fn is_suspected_as_closing(
        &self,
        base_shell: &TopoShape,
        suspected_shell: &TopoShape,
    ) -> bool {
        self.is_pure_nm_shell(suspected_shell)
            && self.is_adjacent_shell(base_shell, suspected_shell)
    }

    /// `SetIDEASCase` (`cxx:179-182`).
    pub fn set_ideas_case(&mut self, ideas_case: bool) {
        self.ideas_case = ideas_case;
    }

    /// `IsIDEASCase` (`cxx:189-192`).
    pub fn is_ideas_case(&self) -> bool {
        self.ideas_case
    }

    /// `IsPureNMShell` (`cxx:199-213`).
    pub fn is_pure_nm_shell(&self, shell: &TopoShape) -> bool {
        for edge in explorer_shapes(shell, ShapeType::Edge) {
            if !self.is_edge_registered_as_nm(&edge) {
                return false;
            }
        }
        true
    }

    /// `isEdgeRegisteredAsNM` (`cxx:220-234`).
    fn is_edge_registered_as_nm(&self, edge: &TopoShape) -> bool {
        self.nm_edges.iter().any(|e| is_same(e, edge))
    }

    /// `isAdjacentShell` (`cxx:241-264`).
    fn is_adjacent_shell(&self, shell_a: &TopoShape, shell_b: &TopoShape) -> bool {
        if is_same(shell_a, shell_b) {
            return false;
        }
        let edges_b = explorer_shapes(shell_b, ShapeType::Edge);
        for ea in explorer_shapes(shell_a, ShapeType::Edge) {
            for eb in &edges_b {
                if is_same(&ea, eb) {
                    return true;
                }
            }
        }
        false
    }
}
