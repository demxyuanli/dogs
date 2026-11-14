//! `ShapeFix_WireVertex` (`ShapeFix_WireVertex.cxx`).

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;

use crate::brep_builder_update_vertex::update_vertex_on_edge;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Vertex, Wire};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::shape_analysis_wire_vertex::ShapeAnalysisWireVertex;
use crate::shhealing::wire_fix::{
    copy_replace_vertices_with, first_vertex, last_vertex,
};
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::{edges_of_wire, is_same};

/// `ShapeFix_WireVertex` (`ShapeFix_WireVertex.hxx`).
#[derive(Clone)]
pub struct ShapeFixWireVertex {
    analyzer: ShapeAnalysisWireVertex,
}

impl Default for ShapeFixWireVertex {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixWireVertex {
    /// `ShapeFix_WireVertex()` (`cxx:33`).
    pub fn new() -> Self {
        Self {
            analyzer: ShapeAnalysisWireVertex::new(),
        }
    }

    /// `Init(wire, preci)` (`cxx:37-41`).
    pub fn init_wire(&mut self, wire: &Wire, preci: f64) {
        self.init_edges(edges_of_wire(wire), preci);
    }

    /// `Init(sbwd, preci)` (`cxx:45-50`).
    pub fn init_edges(&mut self, edges: Vec<Edge>, preci: f64) {
        self.analyzer.init_edges(edges, preci);
        self.analyzer.set_precision(preci);
        self.analyzer.analyze();
    }

    /// `Init(sawv)` (`cxx:54-57`).
    pub fn init_analyzer(&mut self, sawv: ShapeAnalysisWireVertex) {
        self.analyzer = sawv;
    }

    /// `Analyzer()` (`cxx:61-64`).
    pub fn analyzer(&self) -> &ShapeAnalysisWireVertex {
        &self.analyzer
    }

    /// `Analyzer()` mutable for callers that continue fixing after analysis.
    pub fn analyzer_mut(&mut self) -> &mut ShapeAnalysisWireVertex {
        &mut self.analyzer
    }

    /// `WireData` edges (`cxx:68-71`): the fixed edge sequence.
    pub fn edges(&self) -> &[Edge] {
        self.analyzer.edges()
    }

    /// `Wire()` (`cxx:75-78`).
    pub fn wire(&self) -> Wire {
        TopoBuilder::new().make_wire(self.analyzer.edges())
    }

    /// `FixSame()` (`ShapeFix_WireVertex.cxx:82-137`).
    pub fn fix_same(&mut self) -> i32 {
        if !self.analyzer.is_done() {
            return 0;
        }
        let mut nbfix = 0;
        let nb = self.analyzer.nb_edges() as usize;
        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i as i32);
            if stat != 1 && stat != 2 {
                continue;
            }
            let e1 = self.analyzer.edges()[i - 1].clone();
            let e2 = self.analyzer.edges()[j - 1].clone();
            let Some(v1) = last_vertex(&e1) else {
                continue;
            };
            let Some(v2) = first_vertex(&e2) else {
                continue;
            };
            if is_same(&v1.0, &v2.0) {
                self.analyzer.set_same_vertex(i as i32);
                continue;
            }
            if stat == 2 {
                if let Some((_c, _cf, cl)) = ShapeAnalysisEdge::curve3d(&e1) {
                    let _ = update_vertex_on_edge(
                        &v1.0,
                        cl,
                        &e1.0,
                        self.analyzer.precision(),
                    );
                }
                if let Some((_c, cf, _cl)) = ShapeAnalysisEdge::curve3d(&e2) {
                    let _ = update_vertex_on_edge(
                        &v1.0,
                        cf,
                        &e2.0,
                        self.analyzer.precision(),
                    );
                }
            }
            let ne2 = copy_replace_vertices_with(&e2, Some(&v1), None);
            let ne1 = copy_replace_vertices_with(&e1, None, Some(&v1));
            self.analyzer.set_edge(i as i32, ne1);
            self.analyzer.set_edge(j as i32, ne2);
            self.analyzer.set_same_vertex(i as i32);
            nbfix += 1;
        }
        nbfix
    }

    /// `Fix()` (`ShapeFix_WireVertex.cxx:141-293`).
    pub fn fix(&mut self) -> i32 {
        if !self.analyzer.is_done() {
            return 0;
        }
        let nb = self.analyzer.nb_edges() as usize;
        let mut nbfix = 0;
        for i in 1..=nb {
            if self.analyzer.status(i as i32) > 0 {
                nbfix += 1;
            }
        }
        if nbfix == 0 {
            return 0;
        }

        let mut vi: Vec<Option<Vertex>> = vec![None; nb];
        let mut vj: Vec<Option<Vertex>> = vec![None; nb];
        let mut ef: Vec<Edge> = Vec::with_capacity(nb);
        let mut ui = vec![0.0; nb];
        let mut uj = vec![0.0; nb];

        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i as i32);
            let e_i = self.analyzer.edges()[i - 1].clone();
            let e_j = self.analyzer.edges()[j - 1].clone();
            vi[i - 1] = last_vertex(&e_i);
            vj[j - 1] = first_vertex(&e_j);
            ef.push(e_i);
            let mut upre = self.analyzer.u_previous(i as i32);
            let mut ufol = self.analyzer.u_following(j as i32);
            if stat < 4 {
                if let Some((_c, _cf, cl)) = ShapeAnalysisEdge::curve3d(&ef[i - 1]) {
                    upre = cl;
                }
            }
            if stat < 3 || stat == 4 {
                if let Some((_c, cf, _cl)) = ShapeAnalysisEdge::curve3d(&e_j) {
                    ufol = cf;
                }
            }
            ui[i - 1] = upre;
            uj[j - 1] = ufol;
        }

        let prec = self.analyzer.precision();
        // Shared vertex written at each junction: last of edge i / first of edge j.
        let mut shared: Vec<Option<Vertex>> = vec![None; nb];
        for i in 1..=nb {
            let j = if i == nb { 1 } else { i + 1 };
            let stat = self.analyzer.status(i as i32);
            let Some(v1) = vi[i - 1].clone() else {
                continue;
            };
            let e1 = &ef[i - 1];
            let e2 = &ef[j - 1];
            let upre = ui[i - 1];
            let ufol = uj[j - 1];

            if stat > 2 {
                let pos = self.analyzer.position(i as i32);
                let p = GpPnt::new(pos.x(), pos.y(), pos.z());
                let tol = BRepTool::vertex_tolerance(&v1).max(prec).max(CONFUSION);
                GeometryRegistry::global().set_vertex(
                    &v1.0,
                    VertexGeom {
                        point: p,
                        tolerance: tol,
                    },
                );
            }
            if stat > 0 {
                let _ = update_vertex_on_edge(&v1.0, upre, &e1.0, prec);
                let _ = update_vertex_on_edge(&v1.0, ufol, &e2.0, prec);
            }
            shared[i - 1] = Some(v1);
            self.analyzer.set_same_vertex(i as i32);
        }

        // Rebuild each edge once: first from previous junction, last from this.
        for k in 1..=nb {
            let prev = if k == 1 { nb } else { k - 1 };
            let first = shared[prev - 1]
                .clone()
                .or_else(|| vj[k - 1].clone())
                .or_else(|| first_vertex(&ef[k - 1]));
            let last = shared[k - 1]
                .clone()
                .or_else(|| vi[k - 1].clone())
                .or_else(|| last_vertex(&ef[k - 1]));
            let ne = copy_replace_vertices_with(
                &ef[k - 1],
                first.as_ref(),
                last.as_ref(),
            );
            self.analyzer.set_edge(k as i32, ne);
        }
        nbfix
    }
}
