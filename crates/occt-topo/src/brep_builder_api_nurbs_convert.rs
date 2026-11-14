//! `BRepBuilderAPI_NurbsConvert` (`BRepBuilderAPI_NurbsConvert.cxx:30-175`).
//!
//! Thin shell over [`NurbsConvertModification`] + [`Modifier`], plus
//! `CorrectVertexTol` (`cxx:57-122`) after `GetUpdatedEdges`.

use std::collections::HashSet;

use occt_core::precision::epsilon;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::brep_tools_modifier::{Modifier, NurbsConvertModification};
use crate::builder::TopoBuilder;
use crate::shape::{Edge, TopoShape, Vertex};
use crate::shape_fix_compose_shell::MapReShape;
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{children_keep_orientation, explorer_shapes, shape_map_key};

/// `BRepBuilderAPI_NurbsConvert` (`BRepBuilderAPI_NurbsConvert.hxx`).
pub struct BRepBuilderApiNurbsConvert {
    /// Result shape after [`Self::perform`].
    my_shape: Option<TopoShape>,
    /// `myInitialShape` — the input handed to `DoModif` / `Perform`.
    my_initial_shape: Option<TopoShape>,
    /// `myDone`.
    my_done: bool,
    /// `myVtxToReplace` (`cxx:57-122`): insertion-ordered vertex replacements.
    my_vtx_to_replace: Vec<(TopoShape, TopoShape)>,
    /// `mySubs` — reshape that applies `myVtxToReplace` to `myShape`.
    my_subs: MapReShape,
}

impl BRepBuilderApiNurbsConvert {
    /// `BRepBuilderAPI_NurbsConvert()` (`cxx:30-34`).
    pub fn new() -> Self {
        Self {
            my_shape: None,
            my_initial_shape: None,
            my_done: false,
            my_vtx_to_replace: Vec::new(),
            my_subs: MapReShape::new(),
        }
    }

    /// `BRepBuilderAPI_NurbsConvert(S, Copy)` (`cxx:38-43`).
    pub fn on_shape(shape: &TopoShape, copy: bool) -> Result<Self, String> {
        let mut this = Self::new();
        this.perform(shape, copy)?;
        Ok(this)
    }

    /// `Perform(S, Copy)` (`cxx:47-53`).
    pub fn perform(&mut self, shape: &TopoShape, _copy: bool) -> Result<(), String> {
        self.my_done = false;
        self.my_initial_shape = Some(shape.clone());
        let nurbs = NurbsConvertModification::new();
        let modifier = Modifier::on_shape_with(shape, &nurbs)?;
        self.my_shape = Some(modifier.modified_shape(shape)?);
        // `cxx:52`: `CorrectVertexTol()` after `DoModif`.
        self.correct_vertex_tol(&nurbs);
        self.my_done = true;
        Ok(())
    }

    /// `CorrectVertexTol()` (`BRepBuilderAPI_NurbsConvert.cxx:57-122`).
    ///
    /// Walks `GetUpdatedEdges()` of the NURBS modification. Vertices that still
    /// match the initial shape and whose tolerance is below the new edge
    /// tolerance are replaced; other vertices only have their tolerance raised.
    /// When replacements were scheduled, `mySubs` rewrites `myShape`.
    fn correct_vertex_tol(&mut self, modif: &NurbsConvertModification) {
        let bb = TopoBuilder::new();

        // `cxx:59-65`: vertices of the initial shape.
        let mut an_init_vertices: HashSet<_> = HashSet::new();
        if let Some(initial) = self.my_initial_shape.clone() {
            for v in explorer_shapes(&initial, ShapeType::Vertex) {
                an_init_vertices.insert(shape_map_key(&v));
            }
        }

        // `cxx:70`.
        self.my_vtx_to_replace.clear();

        // `cxx:71-105`: `aModif->GetUpdatedEdges()`.
        for an_e in modif.updated_edges() {
            let Some(edge) = Edge::wrap(an_e.clone()) else {
                continue;
            };
            let an_e_tol = BRepTool::edge_tolerance(&edge);
            let tol = an_e_tol + epsilon(an_e_tol);
            // `cxx:74-75`: `TopoDS_Iterator(anE)`.
            for v in children_keep_orientation(&an_e) {
                let Some(a_vtx) = Vertex::wrap(v) else {
                    continue;
                };
                if an_init_vertices.contains(&shape_map_key(&a_vtx.0)) {
                    if let Some(new_vtx) = self.vtx_replacement(&a_vtx.0) {
                        // `cxx:81-83`.
                        GeometryRegistry::global().raise_vertex_tolerance(&new_vtx, tol);
                    } else {
                        // `cxx:85-96`.
                        let a_v_tol = BRepTool::vertex_tolerance(&a_vtx);
                        if a_v_tol < an_e_tol {
                            // `BRep_Tool::Pnt(aVtx)` (`cxx:90`).
                            let a_v_pnt = BRepTool::vertex_point_world(&a_vtx);
                            let mut new_vtx = bb.make_vertex(a_v_pnt, tol);
                            new_vtx.0.set_orientation(a_vtx.0.orientation());
                            self.bind_vtx_replacement(&a_vtx.0, &new_vtx.0);
                        }
                    }
                } else {
                    // `cxx:99-101`.
                    GeometryRegistry::global().raise_vertex_tolerance(&a_vtx.0, tol);
                }
            }
        }

        // `cxx:107-110`.
        if self.my_vtx_to_replace.is_empty() {
            return;
        }

        // `cxx:112-120`.
        self.my_subs = MapReShape::new();
        for (old, new) in self.my_vtx_to_replace.iter() {
            self.my_subs.replace(old, new);
        }
        let Some(shape) = self.my_shape.clone() else {
            return;
        };
        let applied = self.my_subs.apply(&shape);
        let replaced = self.my_subs.value(&applied).unwrap_or(applied);
        self.my_shape = Some(replaced);
    }

    fn vtx_replacement(&self, v: &TopoShape) -> Option<TopoShape> {
        self.my_vtx_to_replace
            .iter()
            .find(|(old, _)| shape_map_key(old) == shape_map_key(v))
            .map(|(_, new)| new.clone())
    }

    fn bind_vtx_replacement(&mut self, v: &TopoShape, new_v: &TopoShape) {
        for entry in self.my_vtx_to_replace.iter_mut() {
            if shape_map_key(&entry.0) == shape_map_key(v) {
                entry.1 = new_v.clone();
                return;
            }
        }
        self.my_vtx_to_replace.push((v.clone(), new_v.clone()));
    }

    /// `IsDone()`.
    pub fn is_done(&self) -> bool {
        self.my_done
    }

    /// `Shape()`.
    pub fn shape(&self) -> Option<&TopoShape> {
        self.my_shape.as_ref()
    }
}

impl Default for BRepBuilderApiNurbsConvert {
    fn default() -> Self {
        Self::new()
    }
}
