//! `ShapeFix_EdgeConnect` (`ShapeFix_EdgeConnect.cxx`).

use std::collections::HashMap;

use occt_core::gp::{GpPnt, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::curve_on_surface::CurveOnSurface;
use occt_geom::Curve;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, TopoShape, Vertex};
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::topo_tools::{edge_vertices, edges_of_wire, explorer_shapes, is_same, wires_of};

/// `ShapeFix_EdgeConnect` (`ShapeFix_EdgeConnect.hxx`).
#[derive(Default)]
pub struct ShapeFixEdgeConnect {
    /// `myVertices`: vertex -> shared vertex.
    vertices: HashMap<usize, (Vertex, Vertex)>,
    /// `myLists`: shared vertex -> alternating vertex/edge list.
    lists: HashMap<usize, (Vertex, Vec<(Vertex, Edge)>)>,
}

impl ShapeFixEdgeConnect {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Add(aFirst, aSecond)` (`cxx:48-119`).
    pub fn add_edges(&mut self, a_first: &Edge, a_second: &Edge) {
        let the_first_vertex = last_vertex_cum(a_first);
        let the_second_vertex = first_vertex_cum(a_second);
        let (Some(the_first_vertex), Some(the_second_vertex)) =
            (the_first_vertex, the_second_vertex)
        else {
            return;
        };

        let fk = key(&the_first_vertex.0);
        let sk = key(&the_second_vertex.0);

        if let Some((_, first_shared)) = self.vertices.get(&fk).cloned() {
            let first_shared_key = key(&first_shared.0);
            if let Some((_, second_shared)) = self.vertices.get(&sk).cloned() {
                if !is_same(&first_shared.0, &second_shared.0) {
                    let second_shared_key = key(&second_shared.0);
                    if let Some((_, second_list)) = self.lists.remove(&second_shared_key) {
                        for (v, _e) in &second_list {
                            self.vertices
                                .insert(key(&v.0), (v.clone(), first_shared.clone()));
                        }
                        if let Some((_, first_list)) = self.lists.get_mut(&first_shared_key) {
                            first_list.extend(second_list);
                        }
                    }
                }
            } else {
                self.vertices
                    .insert(sk, (the_second_vertex.clone(), first_shared.clone()));
                if let Some((_, first_list)) = self.lists.get_mut(&first_shared_key) {
                    first_list.push((the_second_vertex, a_second.clone()));
                }
            }
        } else if let Some((_, second_shared)) = self.vertices.get(&sk).cloned() {
            let second_shared_key = key(&second_shared.0);
            self.vertices
                .insert(fk, (the_first_vertex.clone(), second_shared.clone()));
            if let Some((_, second_list)) = self.lists.get_mut(&second_shared_key) {
                second_list.push((the_first_vertex, a_first.clone()));
            }
        } else {
            self.vertices
                .insert(fk, (the_first_vertex.clone(), the_first_vertex.clone()));
            self.vertices
                .insert(sk, (the_second_vertex.clone(), the_first_vertex.clone()));
            self.lists.insert(
                fk,
                (
                    the_first_vertex.clone(),
                    vec![
                        (the_first_vertex, a_first.clone()),
                        (the_second_vertex, a_second.clone()),
                    ],
                ),
            );
        }
    }

    /// `Add(aShape)` (`cxx:126-152`).
    pub fn add_shape(&mut self, a_shape: &TopoShape) {
        for w in wires_of(a_shape) {
            let edges = edges_of_wire(&w);
            if edges.is_empty() {
                continue;
            }
            let the_first = edges[0].clone();
            let mut the_edge = the_first.clone();
            for next in edges.iter().skip(1) {
                self.add_edges(&the_edge, next);
                the_edge = next.clone();
            }
            if w.0.is_closed() {
                self.add_edges(&the_edge, &the_first);
            }
        }
        let _ = explorer_shapes(a_shape, ShapeType::Wire);
    }

    /// `Build()` (`cxx:156-353`).
    pub fn build(&mut self) {
        let reg = GeometryRegistry::global();
        let lists: Vec<_> = self.lists.values().cloned().collect();
        for (shared_vertex, list) in lists {
            let mut positions: Vec<GpXyz> = Vec::new();
            for (the_vertex, the_edge) in &list {
                let mut edge = the_edge.clone();
                edge.0.set_orientation(Orientation::Forward);
                let (start, end) = edge_vertices(&edge);
                let use_start = start
                    .as_ref()
                    .is_some_and(|s| is_same(&s.0, &the_vertex.0));
                let use_end = end.as_ref().is_some_and(|s| is_same(&s.0, &the_vertex.0));

                if let Some(c3d) = BRepTool::edge_curve(&edge) {
                    let (f, l) = BRepTool::edge_parameters(&edge);
                    if use_start {
                        positions.push(*c3d.d0(f).xyz());
                    }
                    if use_end {
                        positions.push(*c3d.d0(l).xyz());
                    }
                }
                for (surf, pc, f, l) in reg.edge_pcurve_reps(&edge.0) {
                    let cos = CurveOnSurface::new(pc, surf);
                    if use_start {
                        positions.push(*cos.d0(f).xyz());
                    }
                    if use_end {
                        positions.push(*cos.d0(l).xyz());
                    }
                }
            }

            let nb = positions.len();
            let mut position = GpXyz::new(0.0, 0.0, 0.0);
            if nb > 0 {
                let mut lbound = positions[0];
                let mut rbound = positions[0];
                for p in &positions {
                    position = *p;
                    lbound.set_x(lbound.x().min(p.x()));
                    rbound.set_x(rbound.x().max(p.x()));
                    lbound.set_y(lbound.y().min(p.y()));
                    rbound.set_y(rbound.y().max(p.y()));
                    lbound.set_z(lbound.z().min(p.z()));
                    rbound.set_z(rbound.z().max(p.z()));
                }
                if nb > 1 {
                    position = GpXyz::new(
                        (lbound.x() + rbound.x()) / 2.0,
                        (lbound.y() + rbound.y()) / 2.0,
                        (lbound.z() + rbound.z()) / 2.0,
                    );
                }
            }

            let mut max_dev = 0.0;
            for p in &positions {
                let d = (position.subtracted(p)).modulus();
                if d > max_dev {
                    max_dev = d;
                }
            }
            max_dev *= 1.0001;
            if max_dev < CONFUSION {
                max_dev = CONFUSION;
            }

            let pnt = GpPnt::from_xyz(&position);
            reg.set_vertex(
                &shared_vertex.0,
                VertexGeom {
                    point: pnt,
                    tolerance: max_dev,
                },
            );

            // cxx:293-348: iterate edges, Replace vertices via Remove/Add.
            let builder = TopoBuilder::new();
            for (the_vertex, the_edge) in &list {
                let mut edge = the_edge.clone();
                edge.0.set_orientation(Orientation::Forward); // cxx:302
                let (start, end) = edge_vertices(&edge);
                let use_start = start
                    .as_ref()
                    .is_some_and(|s| is_same(&s.0, &the_vertex.0));
                let use_end = end.as_ref().is_some_and(|s| is_same(&s.0, &the_vertex.0));
                // cxx:308-316: start preferred for closed edges.
                let Some(old_vertex) = (if use_start { start } else { end }) else {
                    continue;
                };
                // cxx:318-330.
                let mut new_vertex = shared_vertex.clone();
                if use_start {
                    new_vertex.0.set_orientation(Orientation::Forward);
                } else {
                    new_vertex.0.set_orientation(Orientation::Reversed);
                }
                if is_same(&old_vertex.0, &new_vertex.0) {
                    continue; // cxx:331
                }
                // cxx:334-346.
                let freeflag = edge.0.free();
                edge.0.set_free(true);
                builder.remove(&mut edge.0, &old_vertex.0);
                builder.add(&mut edge.0, &new_vertex.0);
                if use_start && use_end {
                    let mut old_rev = old_vertex.clone();
                    old_rev.0.set_orientation(Orientation::Reversed);
                    let mut new_rev = new_vertex.clone();
                    new_rev.0.set_orientation(Orientation::Reversed);
                    builder.remove(&mut edge.0, &old_rev.0);
                    builder.add(&mut edge.0, &new_rev.0);
                }
                edge.0.set_free(freeflag);
            }
        }
        self.clear();
    }

    /// `Clear()` (`cxx:357-361`).
    pub fn clear(&mut self) {
        self.vertices.clear();
        self.lists.clear();
    }
}

fn key(s: &TopoShape) -> usize {
    GeometryRegistry::shape_key(s)
}

fn first_vertex_cum(edge: &Edge) -> Option<Vertex> {
    // `TopExp::FirstVertex(E, true)` — orientation-aware.
    first_vertex(edge)
}

fn last_vertex_cum(edge: &Edge) -> Option<Vertex> {
    last_vertex(edge)
}
