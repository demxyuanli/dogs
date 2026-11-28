//! `TopoDSToStep_Tool` (`TopoDSToStep_Tool.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, Shell, TopoShape, Vertex, Wire};
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use crate::step::control::actor_write::helpers::StepGeomItem;

/// `TopoDSToStep_Tool` — shape -> STEP item map + current context.
///
/// The map is `NCollection_DataMap<TopoDS_Shape, ..., TopTools_ShapeMapHasher>`
/// (`TopoDSToStep_Tool.hxx:106-107`), so the key is `TopoDS_Shape::IsSame`:
/// the `TShape` together with the `TopLoc_Location`, orientation ignored
/// (`TopTools_ShapeMapHasher.hxx:35-52`). A `TShape` that appears at two
/// locations is therefore two entries, which is exactly how a located solid
/// (an ASCII BREP whose shell repeats the same faces under a translation)
/// reaches the file as two sets of entities.
pub struct Tool {
    map: HashMap<ShapeMapKey, (TopoShape, Arc<StepGeomItem>)>,
    faceted_context: bool,
    lowest_tol: f64,
    reversed_surface: bool,
    pcurve_mode: i32,
    current_shell: Option<Shell>,
    current_face: Option<Face>,
    current_wire: Option<Wire>,
    current_edge: Option<Edge>,
    current_vertex: Option<Vertex>,
}

impl Default for Tool {
    fn default() -> Self {
        Self::new(false, 1)
    }
}

impl Tool {
    /// `TopoDSToStep_Tool(M, FacetedContext, theSurfCurveMode)` (`cxx:34-43`).
    pub fn new(faceted_context: bool, surf_curve_mode: i32) -> Self {
        Self {
            map: HashMap::new(),
            faceted_context,
            lowest_tol: 0.0,
            reversed_surface: false,
            pcurve_mode: surf_curve_mode,
            current_shell: None,
            current_face: None,
            current_wire: None,
            current_edge: None,
            current_vertex: None,
        }
    }

    pub fn init(&mut self, faceted_context: bool, surf_curve_mode: i32) {
        self.map.clear();
        self.faceted_context = faceted_context;
        self.pcurve_mode = surf_curve_mode;
    }

    /// `IsBound` (`cxx:60-63`).
    pub fn is_bound(&self, s: &TopoShape) -> bool {
        self.map.contains_key(&shape_map_key(s))
    }

    /// `Bind` (`cxx:67-71`).
    pub fn bind(&mut self, s: &TopoShape, t: Arc<StepGeomItem>) {
        self.map.insert(shape_map_key(s), (s.clone(), t));
    }

    /// `Find` (`cxx:75-78`).
    pub fn find(&self, s: &TopoShape) -> Option<Arc<StepGeomItem>> {
        self.map.get(&shape_map_key(s)).map(|(_, t)| t.clone())
    }

    pub fn faceted(&self) -> bool {
        self.faceted_context
    }

    pub fn set_current_shell(&mut self, s: Shell) {
        self.current_shell = Some(s);
    }

    pub fn current_shell(&self) -> Option<&Shell> {
        self.current_shell.as_ref()
    }

    pub fn set_current_face(&mut self, f: Face) {
        let face_tol = BRepTool::face_tolerance(&f);
        if face_tol > self.lowest_tol {
            self.lowest_tol = face_tol;
        }
        self.current_face = Some(f);
    }

    pub fn current_face(&self) -> Option<&Face> {
        self.current_face.as_ref()
    }

    pub fn set_current_wire(&mut self, w: Wire) {
        self.current_wire = Some(w);
    }

    pub fn current_wire(&self) -> Option<&Wire> {
        self.current_wire.as_ref()
    }

    pub fn set_current_edge(&mut self, e: Edge) {
        let edge_tol = BRepTool::edge_tolerance(&e);
        if edge_tol > self.lowest_tol {
            self.lowest_tol = edge_tol;
        }
        self.current_edge = Some(e);
    }

    pub fn current_edge(&self) -> Option<&Edge> {
        self.current_edge.as_ref()
    }

    pub fn set_current_vertex(&mut self, v: Vertex) {
        let vertex_tol = BRepTool::vertex_tolerance(&v);
        if vertex_tol > self.lowest_tol {
            self.lowest_tol = vertex_tol;
        }
        self.current_vertex = Some(v);
    }

    pub fn current_vertex(&self) -> Option<&Vertex> {
        self.current_vertex.as_ref()
    }

    pub fn lowest_3d_tolerance(&self) -> f64 {
        self.lowest_tol
    }

    pub fn set_surface_reversed(&mut self, rev: bool) {
        self.reversed_surface = rev;
    }

    pub fn is_surface_reversed(&self) -> bool {
        self.reversed_surface
    }

    pub fn pcurve_mode(&self) -> i32 {
        self.pcurve_mode
    }

    /// Iterate map entries for `TopoDSToStep::AddResult(FP, Tool)`.
    pub fn map_entries(&self) -> impl Iterator<Item = (&TopoShape, &Arc<StepGeomItem>)> {
        self.map.values().map(|(s, t)| (s, t))
    }
}
