//! The nine edges of `BRepPrim_OneAxis`.
//!
//! Source: `BRepPrim_OneAxis.cxx:920-1284` (OCCT 8.0.1). Every getter keeps
//! OCCT's lazy caching (`EdgesBuilt[i]`) and its inference rules: sides of a
//! closed meridian collapse into one edge, a non-positive `Angle` makes
//! `StartEdge`/`EndEdge` share an edge, and an on-axis meridian turns the ring
//! edge into a degenerated edge.
//!
//! `None` is the `Standard_DomainError` arm of the `Raise_if` guards
//! (`cxx:923-924`, `:1073-1074`, `:1189-1190`, `:1239-1240`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::gp::{GpAx1, GpAx2, GpCirc, GpLin, GpVec};
use occt_core::precision::CONFUSION;
use occt_geom::{Curve, GeomCircle, GeomLine};

use crate::abs::Orientation;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Vertex};
use crate::tgeometry::GeometryRegistry;

use super::{
    OneAxis, EAXIS, EBOTEND, EBOTSTART, EBOTTOM, EEND, ETOP, ETOPEND, ETOPSTART, ESTART,
};

impl OneAxis {
    /// `AxisEdge()` (`cxx:920-963`).
    pub fn axis_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[EAXIS] {
            if !self.has_sides() || self.meridian_closed() {
                return None;
            }
            let y_max = self.meridian_value(self.v_max).y();
            let y_min = self.meridian_value(self.v_min).y();
            let inverted = self.is_height_inverted();
            if self.are_heights_equal() {
                // `MakeDegeneratedEdge(myEdges[EAXIS]);
                //  AddEdgeVertex(myEdges[EAXIS], AxisTopVertex(), h, h);`
                // (`cxx:932-934`).
                let e = Edge::new();
                GeometryRegistry::global().set_degenerated(&e.0, true);
                self.edges[EAXIS] = Some(e);
                if let Some(v) = self.axis_top_vertex() {
                    self.add_edge_vertex_span(EAXIS, &v, y_max, y_max);
                }
            } else {
                // `gp_Lin L(myAxes.Axis()); MakeEdge(myEdges[EAXIS], L);`
                // (`cxx:938-939`).
                let axis = *self.axes.axis();
                self.make_lin_edge(EAXIS, axis);
                if !self.v_max_infinite() {
                    if let Some(v) = self.axis_top_vertex() {
                        self.add_edge_vertex(EAXIS, &v, y_max, inverted);
                    }
                }
                if !self.v_min_infinite() {
                    if let Some(v) = self.axis_bottom_vertex() {
                        self.add_edge_vertex(EAXIS, &v, y_min, !inverted);
                    }
                }
            }
            self.edges_built[EAXIS] = true;
        }
        self.edges[EAXIS].clone()
    }

    /// `StartEdge()` (`cxx:968-1019`).
    pub fn start_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[ESTART] {
            if !self.has_sides() && self.edges_built[EEND] {
                // `myEdges[ESTART] = myEdges[EEND];` (`cxx:976`).
                self.edges[ESTART] = self.edges[EEND].clone();
            } else {
                let meridian = self.meridian.clone();
                let axes = self.axes;
                let e = meridian.make_empty_meridian_edge(&axes, 0.0);
                self.edges[ESTART] = Some(e);
                let off = self.meridian_offset;
                if self.meridian_closed() {
                    if let Some(v) = self.top_start_vertex() {
                        self.add_edge_vertex_span(ESTART, &v, self.v_min + off, self.v_max + off);
                    }
                } else {
                    if !self.v_max_infinite() {
                        if let Some(v) = self.top_start_vertex() {
                            self.add_edge_vertex(ESTART, &v, self.v_max + off, false);
                        }
                    }
                    if !self.v_min_infinite() {
                        if let Some(v) = self.bottom_start_vertex() {
                            self.add_edge_vertex(ESTART, &v, self.v_min + off, true);
                        }
                    }
                }
            }
            self.edges_built[ESTART] = true;
        }
        self.edges[ESTART].clone()
    }

    /// `EndEdge()` (`cxx:1024-1066`).
    pub fn end_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[EEND] {
            if !self.has_sides() && self.edges_built[ESTART] {
                self.edges[EEND] = self.edges[ESTART].clone();
            } else {
                let meridian = self.meridian.clone();
                let axes = self.axes;
                let e = meridian.make_empty_meridian_edge(&axes, self.angle);
                self.edges[EEND] = Some(e);
                let off = self.meridian_offset;
                if self.meridian_closed() {
                    if let Some(v) = self.top_end_vertex() {
                        self.add_edge_vertex_span(EEND, &v, self.v_min + off, self.v_max + off);
                    }
                } else {
                    if !self.v_max_infinite() {
                        if let Some(v) = self.top_end_vertex() {
                            self.add_edge_vertex(EEND, &v, self.v_max + off, false);
                        }
                    }
                    if !self.v_min_infinite() {
                        if let Some(v) = self.bottom_end_vertex() {
                            self.add_edge_vertex(EEND, &v, self.v_min + off, true);
                        }
                    }
                }
            }
            self.edges_built[EEND] = true;
        }
        self.edges[EEND].clone()
    }

    /// `StartTopEdge()` (`cxx:1071-1091`).
    pub fn start_top_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[ETOPSTART] {
            if !self.has_top() || !self.has_sides() {
                return None;
            }
            let mp = self.meridian_value(self.v_max);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let d = *self.axes.x_direction();
            self.make_lin_edge(ETOPSTART, GpAx1::new(p, d));
            if let Some(v) = self.axis_top_vertex() {
                self.add_edge_vertex(ETOPSTART, &v, 0.0, true);
            }
            if let Some(v) = self.top_start_vertex() {
                self.add_edge_vertex(ETOPSTART, &v, mp.x(), false);
            }
            self.edges_built[ETOPSTART] = true;
        }
        self.edges[ETOPSTART].clone()
    }

    /// `StartBottomEdge()` (`cxx:1099-1122`).
    pub fn start_bottom_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[EBOTSTART] {
            if !self.has_bottom() || !self.has_sides() {
                return None;
            }
            let mp = self.meridian_value(self.v_min);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let d = *self.axes.x_direction();
            self.make_lin_edge(EBOTSTART, GpAx1::new(p, d));
            if let Some(v) = self.bottom_start_vertex() {
                self.add_edge_vertex(EBOTSTART, &v, mp.x(), false);
            }
            if let Some(v) = self.axis_bottom_vertex() {
                self.add_edge_vertex(EBOTSTART, &v, 0.0, true);
            }
            self.edges_built[EBOTSTART] = true;
        }
        self.edges[EBOTSTART].clone()
    }

    /// `EndTopEdge()` (`cxx:1128-1151`).
    pub fn end_top_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[ETOPEND] {
            if !self.has_top() || !self.has_sides() {
                return None;
            }
            let mp = self.meridian_value(self.v_max);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let mut l = GpLin::new(GpAx1::new(p, *self.axes.x_direction()));
            l.rotate(self.axes.axis(), self.angle);
            self.make_lin_edge(ETOPEND, *l.position());
            if let Some(v) = self.axis_top_vertex() {
                self.add_edge_vertex(ETOPEND, &v, 0.0, true);
            }
            if let Some(v) = self.top_end_vertex() {
                self.add_edge_vertex(ETOPEND, &v, mp.x(), false);
            }
            self.edges_built[ETOPEND] = true;
        }
        self.edges[ETOPEND].clone()
    }

    /// `EndBottomEdge()` (`cxx:1158-1182`).
    pub fn end_bottom_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[EBOTEND] {
            if !self.has_bottom() || !self.has_sides() {
                return None;
            }
            let mp = self.meridian_value(self.v_min);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let mut l = GpLin::new(GpAx1::new(p, *self.axes.x_direction()));
            l.rotate(self.axes.axis(), self.angle);
            self.make_lin_edge(EBOTEND, *l.position());
            if let Some(v) = self.axis_bottom_vertex() {
                self.add_edge_vertex(EBOTEND, &v, 0.0, true);
            }
            if let Some(v) = self.bottom_end_vertex() {
                self.add_edge_vertex(EBOTEND, &v, mp.x(), false);
            }
            self.edges_built[EBOTEND] = true;
        }
        self.edges[EBOTEND].clone()
    }

    /// `TopEdge()` (`cxx:1187-1232`).
    pub fn top_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[ETOP] {
            if self.meridian_closed() && self.edges_built[EBOTTOM] {
                self.edges[ETOP] = self.edges[EBOTTOM].clone();
            } else {
                let mp = self.meridian_value(self.v_max);
                if !self.meridian_on_axis(self.v_max) {
                    let shift =
                        GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
                    let p = self.axes.location().translated_vec(&shift);
                    let circ = GpCirc::new(
                        GpAx2::new(p, self.axes.direction(), *self.axes.x_direction()).ok()?,
                        mp.x(),
                    );
                    self.make_circle_edge(ETOP, circ);
                } else {
                    let e = Edge::new();
                    GeometryRegistry::global().set_degenerated(&e.0, true);
                    self.edges[ETOP] = Some(e);
                }
                if !self.has_top() {
                    if let Some(v) = self.top_end_vertex() {
                        self.add_edge_vertex_span(ETOP, &v, 0.0, self.angle);
                    }
                } else {
                    if let Some(v) = self.top_end_vertex() {
                        self.add_edge_vertex(ETOP, &v, self.angle, false);
                    }
                    if let Some(v) = self.top_start_vertex() {
                        self.add_edge_vertex(ETOP, &v, 0.0, true);
                    }
                }
            }
            self.edges_built[ETOP] = true;
        }
        self.edges[ETOP].clone()
    }

    /// `BottomEdge()` (`cxx:1237-1283`).
    pub fn bottom_edge(&mut self) -> Option<Edge> {
        if !self.edges_built[EBOTTOM] {
            if self.meridian_closed() && self.edges_built[ETOP] {
                self.edges[EBOTTOM] = self.edges[ETOP].clone();
            } else {
                let mp = self.meridian_value(self.v_min);
                if !self.meridian_on_axis(self.v_min) {
                    let shift =
                        GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
                    let p = self.axes.location().translated_vec(&shift);
                    let circ = GpCirc::new(
                        GpAx2::new(p, self.axes.direction(), *self.axes.x_direction()).ok()?,
                        mp.x(),
                    );
                    self.make_circle_edge(EBOTTOM, circ);
                } else {
                    let e = Edge::new();
                    GeometryRegistry::global().set_degenerated(&e.0, true);
                    self.edges[EBOTTOM] = Some(e);
                }
                if !self.has_bottom() {
                    if let Some(v) = self.bottom_end_vertex() {
                        self.add_edge_vertex_span(EBOTTOM, &v, 0.0, self.angle);
                    }
                } else {
                    if let Some(v) = self.bottom_end_vertex() {
                        self.add_edge_vertex(EBOTTOM, &v, self.angle, false);
                    }
                    if let Some(v) = self.bottom_start_vertex() {
                        self.add_edge_vertex(EBOTTOM, &v, 0.0, true);
                    }
                }
            }
            self.edges_built[EBOTTOM] = true;
        }
        self.edges[EBOTTOM].clone()
    }

    /// `BRepPrim_Builder::MakeEdge(E, L)` (`BRepPrim_Builder.cxx:81-84`):
    /// `MakeEdge` with `Precision::Confusion()`. The `(0, 0)` range is what
    /// `BRep_Builder::UpdateCurves` gives a fresh edge (`cxx:60-92`); the
    /// `AddEdgeVertex` calls below then drive `First`/`Last`
    /// (`BRep_Builder.cxx:1272-1286`).
    fn make_lin_edge(&mut self, idx: usize, l: GpAx1) {
        let b = TopoBuilder::new();
        let curve: Arc<dyn Curve> = Arc::new(GeomLine::new(GpLin::new(l)));
        let e = b.make_edge(curve, 0.0, 0.0);
        GeometryRegistry::global().set_edge_tolerance(&e.0, CONFUSION);
        self.edges[idx] = Some(e);
    }

    /// `BRepPrim_Builder::MakeEdge(E, C)` (`BRepPrim_Builder.cxx:88-91`).
    fn make_circle_edge(&mut self, idx: usize, c: GpCirc) {
        let b = TopoBuilder::new();
        let curve: Arc<dyn Curve> = Arc::new(GeomCircle::new(c));
        let e = b.make_edge(curve, 0.0, 2.0 * PI);
        GeometryRegistry::global().set_edge_tolerance(&e.0, CONFUSION);
        self.edges[idx] = Some(e);
    }

    /// `BRepPrim_Builder::AddEdgeVertex(E, V, P, direct)`
    /// (`BRepPrim_Builder.cxx:143-155`): add the vertex (reversed when
    /// `!direct`) and store `P` as its parameter on the edge.
    fn add_edge_vertex(&mut self, idx: usize, v: &Vertex, par: f64, direct: bool) {
        let Some(e) = self.edges[idx].as_mut() else {
            return;
        };
        let b = TopoBuilder::new();
        let reg = GeometryRegistry::global();
        let vv = v
            .0
            .oriented(if direct {
                Orientation::Forward
            } else {
                Orientation::Reversed
            });
        b.add(&mut e.0, &vv);
        reg.set_vertex_parameter_on_edge(&e.0, &vv, par);
    }

    /// `BRepPrim_Builder::AddEdgeVertex(E, V, P1, P2)`
    /// (`BRepPrim_Builder.cxx:158-170`): one vertex in both orientations, then
    /// `Range(E, P1, P2)`.
    fn add_edge_vertex_span(&mut self, idx: usize, v: &Vertex, p1: f64, p2: f64) {
        let Some(e) = self.edges[idx].as_mut() else {
            return;
        };
        let b = TopoBuilder::new();
        let reg = GeometryRegistry::global();
        let fwd = v.0.oriented(Orientation::Forward);
        let rev = v.0.oriented(Orientation::Reversed);
        b.add(&mut e.0, &fwd);
        b.add(&mut e.0, &rev);
        reg.set_edge_range(&e.0, p1, p2);
    }
}
