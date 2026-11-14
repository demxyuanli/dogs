//! `ShapeAnalysis_WireVertex` (`ShapeAnalysis_WireVertex.cxx`).

use occt_core::gp::{GpPnt, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::Curve;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Vertex, Wire};
use crate::shhealing::shape_analysis_curve;
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::topo_tools::{edges_of_wire, is_same};

/// `ShapeAnalysis_WireVertex` (`ShapeAnalysis_WireVertex.hxx`).
#[derive(Clone)]
pub struct ShapeAnalysisWireVertex {
    edges: Vec<Edge>,
    stat: Vec<i32>,
    pos: Vec<GpXyz>,
    u_pre: Vec<f64>,
    u_fol: Vec<f64>,
    preci: f64,
    done: bool,
}

impl Default for ShapeAnalysisWireVertex {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisWireVertex {
    /// `ShapeAnalysis_WireVertex()` (`cxx:32-36`).
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            stat: Vec::new(),
            pos: Vec::new(),
            u_pre: Vec::new(),
            u_fol: Vec::new(),
            preci: CONFUSION,
            done: false,
        }
    }

    /// `Init(wire, preci)` (`cxx:40-43`).
    pub fn init_wire(&mut self, wire: &Wire, preci: f64) {
        self.init_edges(edges_of_wire(wire), preci);
    }

    /// `Init(sbwd, preci)` (`cxx:47-64`): `preci` is unused in OCCT body.
    pub fn init_edges(&mut self, edges: Vec<Edge>, _preci: f64) {
        let nb = edges.len();
        if nb == 0 {
            return;
        }
        self.done = false;
        self.edges = edges;
        self.stat = vec![0; nb];
        self.pos = vec![GpXyz::new(0.0, 0.0, 0.0); nb];
        self.u_pre = vec![0.0; nb];
        self.u_fol = vec![0.0; nb];
    }

    /// `Load(wire)` (`cxx:68-71`).
    pub fn load_wire(&mut self, wire: &Wire) {
        self.init_wire(wire, self.preci);
    }

    /// `Load(sbwd)` (`cxx:75-78`).
    pub fn load_edges(&mut self, edges: Vec<Edge>) {
        self.init_edges(edges, self.preci);
    }

    /// `SetPrecision(preci)` (`cxx:82-86`).
    pub fn set_precision(&mut self, preci: f64) {
        self.preci = preci;
        self.done = false;
    }

    /// `Analyze()` (`cxx:90-170`).
    pub fn analyze(&mut self) {
        if self.stat.is_empty() {
            return;
        }
        self.done = true;
        let nb = self.stat.len();
        for i in 1..=nb {
            let mut stat = -1;
            let j = if i == nb { 1 } else { i + 1 };
            let e1 = &self.edges[i - 1];
            let e2 = &self.edges[j - 1];
            let Some(v1) = last_vertex(e1) else {
                continue;
            };
            let Some(v2) = first_vertex(e2) else {
                continue;
            };
            let pv1 = BRepTool::vertex_point(&v1);
            let pv2 = BRepTool::vertex_point(&v2);
            let tol1 = BRepTool::vertex_tolerance(&v1);
            let tol2 = BRepTool::vertex_tolerance(&v2);
            let Some((c1, _cf, upre)) = curve3d(e1) else {
                continue;
            };
            let Some((c2, ufol, _cl)) = curve3d(e2) else {
                continue;
            };
            let p1 = c1.d0(upre);
            let p2 = c2.d0(ufol);
            let d1 = pv1.distance(&p1);
            let d2 = pv2.distance(&p2);
            let dd = pv1.distance(&pv2);
            if d1 <= tol1 && d2 <= tol2 && dd <= (tol1 + tol2) {
                stat = 1;
            } else if d1 <= self.preci && d2 <= self.preci && dd <= self.preci {
                stat = 2;
            }
            self.stat[i - 1] = -1;
            if stat > 0 && is_same(&v1.0, &v2.0) {
                stat = 0;
            }
            if stat >= 0 {
                self.stat[i - 1] = stat;
                continue;
            }

            let (_cf1, upre1) = BRepTool::edge_parameters(e1);
            let (ufol2, _cl2) = BRepTool::edge_parameters(e2);
            let (cf, _) = BRepTool::edge_parameters(e1);
            let (_, cl) = BRepTool::edge_parameters(e2);
            let dj1 = shape_analysis_curve::project_range(
                c1.as_ref(),
                &p2,
                self.preci,
                (cf + upre1) / 2.0,
                upre1,
                true,
            );
            let dj2 = shape_analysis_curve::project_range(
                c2.as_ref(),
                &p1,
                self.preci,
                ufol2,
                (ufol2 + cl) / 2.0,
                true,
            );
            if dj1.distance <= self.preci {
                self.set_start(i as i32, *dj1.point.xyz(), dj1.param);
            } else if dj2.distance <= self.preci {
                self.set_end(i as i32, *dj2.point.xyz(), dj2.param);
            }
        }
    }

    pub fn set_same_vertex(&mut self, num: i32) {
        self.set_stat(num, 0);
    }
    pub fn set_same_coords(&mut self, num: i32) {
        self.set_stat(num, 1);
    }
    pub fn set_close(&mut self, num: i32) {
        self.set_stat(num, 2);
    }

    /// `SetEnd` (`cxx:195-200`).
    pub fn set_end(&mut self, num: i32, pos: GpXyz, ufol: f64) {
        if let Some(i) = idx(num, self.stat.len()) {
            self.stat[i] = 3;
            self.pos[i] = pos;
            self.u_fol[i] = ufol;
        }
    }

    /// `SetStart` (`cxx:204-209`): OCCT writes `myUFol` (not `myUPre`).
    pub fn set_start(&mut self, num: i32, pos: GpXyz, upre: f64) {
        if let Some(i) = idx(num, self.stat.len()) {
            self.stat[i] = 4;
            self.pos[i] = pos;
            self.u_fol[i] = upre;
        }
    }

    /// `SetInters` (`cxx:213-222`).
    pub fn set_inters(&mut self, num: i32, pos: GpXyz, upre: f64, ufol: f64) {
        if let Some(i) = idx(num, self.stat.len()) {
            self.stat[i] = 5;
            self.pos[i] = pos;
            self.u_pre[i] = upre;
            self.u_fol[i] = ufol;
        }
    }

    pub fn set_disjoined(&mut self, num: i32) {
        self.set_stat(num, -1);
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn precision(&self) -> f64 {
        self.preci
    }
    pub fn nb_edges(&self) -> i32 {
        self.edges.len() as i32
    }
    pub fn edges(&self) -> &[Edge] {
        &self.edges
    }

    /// Replace edge `num` (1-based) after a fix rebuilds it.
    pub fn set_edge(&mut self, num: i32, edge: Edge) {
        if let Some(i) = idx(num, self.edges.len()) {
            self.edges[i] = edge;
        }
    }

    pub fn status(&self, num: i32) -> i32 {
        idx(num, self.stat.len()).map(|i| self.stat[i]).unwrap_or(0)
    }
    pub fn position(&self, num: i32) -> GpXyz {
        idx(num, self.pos.len())
            .map(|i| self.pos[i])
            .unwrap_or_else(|| GpXyz::new(0.0, 0.0, 0.0))
    }
    pub fn u_previous(&self, num: i32) -> f64 {
        idx(num, self.u_pre.len()).map(|i| self.u_pre[i]).unwrap_or(0.0)
    }
    pub fn u_following(&self, num: i32) -> f64 {
        idx(num, self.u_fol.len()).map(|i| self.u_fol[i]).unwrap_or(0.0)
    }

    /// `Data` (`cxx:291-297`).
    pub fn data(&self, num: i32) -> (i32, GpXyz, f64, f64) {
        (
            self.status(num),
            self.position(num),
            self.u_previous(num),
            self.u_following(num),
        )
    }

    /// `NextStatus` (`cxx:301-316`).
    pub fn next_status(&self, stat: i32, num: i32) -> i32 {
        let nb = self.stat.len() as i32;
        for i in (num + 1)..=nb {
            if self.status(i) == stat {
                return i;
            }
        }
        0
    }

    /// `NextCriter` (`cxx:320-338`).
    pub fn next_criter(&self, crit: i32, num: i32) -> i32 {
        let nb = self.stat.len() as i32;
        for i in (num + 1)..=nb {
            let stat = self.status(i);
            if (crit == -1 && stat < 0)
                || (crit == 0 && stat == 0)
                || (crit == 1 && stat > 0)
                || (crit == 2 && (0..=2).contains(&stat))
                || (crit == 3 && (stat == 1 || stat == 2))
                || (crit == 4 && stat > 2)
            {
                return i;
            }
        }
        0
    }

    fn set_stat(&mut self, num: i32, v: i32) {
        if let Some(i) = idx(num, self.stat.len()) {
            self.stat[i] = v;
        }
    }
}

fn idx(num: i32, len: usize) -> Option<usize> {
    if num < 1 || num as usize > len {
        None
    } else {
        Some((num - 1) as usize)
    }
}

fn curve3d(edge: &Edge) -> Option<(std::sync::Arc<dyn Curve>, f64, f64)> {
    let c = BRepTool::edge_curve(edge)?;
    let (f, l) = BRepTool::edge_parameters(edge);
    Some((c, f, l))
}

/// `ShapeAnalysis_Edge::Curve3d` first/last parameter pairing used above.
#[allow(dead_code)]
fn vertex_ends(edge: &Edge) -> (Option<Vertex>, Option<Vertex>) {
    (first_vertex(edge), last_vertex(edge))
}

/// Re-export for callers that need a point.
#[allow(dead_code)]
pub fn point_xyz(p: &GpPnt) -> GpXyz {
    *p.xyz()
}
