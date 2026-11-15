//! `ShapeUpgrade_WireDivide` (`ShapeUpgrade_WireDivide.cxx:66-917`).

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_lib_make_face::make_face_from_surface;
use crate::brep_lib_make_wire::MakeWire;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, TopoShape, Vertex, Wire};
use crate::shape_extend::{decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_curve::project_range;
use crate::shhealing::transfer_params::{copy_nm_vertex_edge, TransferParametersProj};
use crate::shhealing::wire_fix::{
    copy_pcurves, copy_replace_vertices_with, first_vertex, last_vertex,
};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::is_same;

use super::convert_curve2d_to_bezier::ConvertCurve2dToBezier;
use super::convert_curve3d_to_bezier::ConvertCurve3dToBezier;
use super::edge_divide::EdgeDivide;
use super::fix_small_curves::FixSmallCurves;
use super::split_curve2d::SplitCurve2d;
use super::split_curve3d::SplitCurve3d;
use super::tool::ShapeUpgradeTool;

/// `CorrectSplitValues` (`cxx:145-275`).
fn correct_split_values(
    orig3d: &[f64],
    orig2d: &[f64],
    new2d: &mut [f64],
    new3d: &mut [f64],
) {
    let preci = PCONFUSION;
    let len3d = orig3d.len();
    let len2d = orig2d.len();
    if new2d.len() != len3d || new3d.len() != len2d || len3d == 0 || len2d == 0 {
        return;
    }
    let mut fix_new2d = vec![false; len3d];
    let mut fix_new3d = vec![false; len2d];
    let last3d = orig3d[len3d - 1];
    let last2d = orig2d[len2d - 1];

    for i in 0..len3d {
        let par = new2d[i];
        let mut index = None;
        for (j, &v) in orig2d.iter().enumerate() {
            if (par - v).abs() < preci {
                index = Some(j);
                break;
            }
        }
        if let Some(index) = index {
            if !fix_new3d[index] {
                new2d[i] = orig2d[index];
                fix_new2d[i] = true;
                new3d[index] = orig3d[i];
                fix_new3d[index] = true;
            }
        }
    }

    for i in 0..len2d {
        let par = new3d[i];
        let mut index = None;
        for (j, &v) in orig3d.iter().enumerate() {
            if (par - v).abs() < preci {
                index = Some(j);
                break;
            }
        }
        if let Some(index) = index {
            if !fix_new2d[index] {
                new3d[i] = orig3d[index];
                fix_new3d[i] = true;
                new2d[index] = orig2d[i];
                fix_new2d[index] = true;
            }
        }
    }

    let dpreci = 2.0 * preci;
    for i in 0..len3d.saturating_sub(1) {
        let dist = new2d[i + 1] - new2d[i];
        if dist < preci {
            if fix_new2d[i + 1] {
                let tmp = new2d[i + 1];
                new2d[i + 1] = new2d[i] + dpreci;
                new2d[i] = tmp;
                fix_new2d[i] = true;
                fix_new2d[i + 1] = false;
            } else {
                new2d[i + 1] = new2d[i] + dpreci;
            }
        }
    }
    if new2d[len3d - 1] > last3d {
        let mut ind = len3d;
        while ind > 1 && !fix_new2d[ind - 1] {
            ind -= 1;
        }
        let mut last_fix = new2d[ind - 1];
        for i in (ind - 1..len3d).rev() {
            new2d[i] = last_fix;
            last_fix -= dpreci;
        }
    }

    for i in 0..len2d.saturating_sub(1) {
        let dist = new3d[i + 1] - new3d[i];
        if dist < preci {
            if fix_new3d[i + 1] {
                let tmp = new3d[i + 1];
                new3d[i + 1] = new3d[i] + dpreci;
                new3d[i] = tmp;
                fix_new3d[i] = true;
                fix_new3d[i + 1] = false;
            } else {
                new3d[i + 1] = new3d[i] + dpreci;
            }
        }
    }
    if new3d[len2d - 1] > last2d {
        let mut ind = len2d;
        while ind > 1 && !fix_new3d[ind - 1] {
            ind -= 1;
        }
        let mut last_fix = new3d[ind - 1];
        for i in (ind - 1..len2d).rev() {
            new3d[i] = last_fix;
            last_fix -= dpreci;
        }
    }
}

fn is_bounded3d(c: &dyn Curve) -> bool {
    c.is_geom_trimmed() || c.as_bspline_curve().is_some() || c.bezier_poles().is_some()
}

fn is_bounded2d(c: &dyn Curve2d) -> bool {
    c.trimmed_basis().is_some() || c.is_bspline2d() || c.is_bezier2d()
}

/// `ShapeUpgrade_WireDivide`.
pub struct WireDivide {
    tool: ShapeUpgradeTool,
    face: Option<Face>,
    wire: Option<Wire>,
    status: i32,
    edge_mode: i32,
    split_curve3d: SplitCurve3d,
    split_curve2d: SplitCurve2d,
    /// When set, `EdgeDivide` / `Build` use ConvertCurve3dToBezier (`cxx` handle).
    convert_curve3d: Option<ConvertCurve3dToBezier>,
    convert_curve2d: Option<ConvertCurve2dToBezier>,
    transfer: TransferParametersProj,
    edge_divide: EdgeDivide,
    fix_small: FixSmallCurves,
}

impl Default for WireDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl WireDivide {
    /// `ShapeUpgrade_WireDivide()` (`cxx:66-76`).
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            face: None,
            wire: None,
            status: 0,
            edge_mode: 2,
            split_curve3d: SplitCurve3d::new(),
            split_curve2d: SplitCurve2d::new(),
            convert_curve3d: None,
            convert_curve2d: None,
            transfer: TransferParametersProj::new(),
            edge_divide: EdgeDivide::new(),
            fix_small: FixSmallCurves::new(),
        }
    }

    /// `Init(W, F)` (`cxx:80-88`).
    pub fn init_wire_face(&mut self, w: &Wire, f: &Face) {
        self.wire = Some(w.clone());
        self.face = Some(f.clone());
        self.status = SHAPEEXTEND_OK;
    }

    /// `Init(W, S)` (`cxx:91-99`).
    pub fn init_wire_surface(&mut self, w: &Wire, s: Arc<dyn occt_geom::Surface>) {
        self.wire = Some(w.clone());
        self.face = Some(make_face_from_surface(s, CONFUSION));
        self.status = SHAPEEXTEND_OK;
    }

    /// `Load(W)` (`cxx:103-106`).
    pub fn load_wire(&mut self, w: &Wire) {
        self.wire = Some(w.clone());
    }

    /// `Load(E)` (`cxx:110-117`).
    pub fn load_edge(&mut self, e: &Edge) {
        let mut mw = MakeWire::new();
        if mw.add(e).is_ok() && mw.is_done() {
            self.load_wire(&mw.wire());
        }
    }

    /// `SetFace` (`cxx:121-124`).
    pub fn set_face(&mut self, f: Option<Face>) {
        self.face = f;
    }

    /// `SetSurface(S)` (`cxx:128-132`).
    pub fn set_surface(&mut self, s: Arc<dyn occt_geom::Surface>) {
        self.face = Some(make_face_from_surface(s, CONFUSION));
    }

    /// `SetSurface(S, L)` (`cxx:136-141`): location is applied on the face.
    pub fn set_surface_at(
        &mut self,
        s: Arc<dyn occt_geom::Surface>,
        loc: &occt_core::toploc::TopLocLocation,
    ) {
        let mut face = TopoBuilder::new().make_face_with_tolerance(s, &[], CONFUSION);
        face.0.set_location(loc);
        self.face = Some(face);
    }

    /// `SetEdgeMode` (`hxx`).
    pub fn set_edge_mode(&mut self, mode: i32) {
        self.edge_mode = mode;
    }

    pub fn set_split_curve3d_tool(&mut self, tool: SplitCurve3d) {
        self.split_curve3d = tool;
        self.convert_curve3d = None;
    }

    pub fn set_split_curve2d_tool(&mut self, tool: SplitCurve2d) {
        self.split_curve2d = tool;
        self.convert_curve2d = None;
    }

    /// Install `ShapeUpgrade_ConvertCurve3dToBezier` as the 3d split tool.
    pub fn set_convert_curve3d_tool(&mut self, tool: ConvertCurve3dToBezier) {
        self.convert_curve3d = Some(tool);
    }

    /// Install `ShapeUpgrade_ConvertCurve2dToBezier` as the 2d split tool.
    pub fn set_convert_curve2d_tool(&mut self, tool: ConvertCurve2dToBezier) {
        self.convert_curve2d = Some(tool);
    }

    pub fn set_fix_small_curve_tool(&mut self, tool: FixSmallCurves) {
        self.fix_small = tool;
    }

    /// `SetTransferParamTool` (`ShapeUpgrade_WireDivide.cxx:966-970`).
    pub fn set_transfer_param_tool(&mut self, tool: TransferParametersProj) {
        self.transfer = tool;
    }

    /// `GetTransferParamTool` (`ShapeUpgrade_WireDivide.cxx:974-977`).
    pub fn get_transfer_param_tool(&self) -> &TransferParametersProj {
        &self.transfer
    }

    /// `SetEdgeDivideTool` (`ShapeUpgrade_WireDivide.hxx`).
    pub fn set_edge_divide_tool(&mut self, tool: EdgeDivide) {
        self.edge_divide = tool;
    }

    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.tool.set_context(ctx);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.tool.set_precision(preci);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.tool.set_min_tolerance(mintol);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.tool.set_max_tolerance(maxtol);
    }

    /// `Wire` (`cxx:907-910`).
    pub fn wire(&self) -> Option<&Wire> {
        self.wire.as_ref()
    }

    /// `Status` (`cxx:914-917`).
    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    /// `Perform` (`cxx:277-903`).
    pub fn perform(&mut self) {
        self.status = SHAPEEXTEND_OK;
        let Some(my_wire) = self.wire.clone() else {
            return;
        };
        let builder = TopoBuilder::new();
        let mut new_wire = Wire::new();
        let mut surf = self
            .face
            .as_ref()
            .and_then(BRepTool::face_surface);

        let mut is_split3d = true;
        match self.edge_mode {
            0 => {
                if self.face.is_some() {
                    is_split3d = false;
                }
            }
            1 => {
                if self.face.is_none() {
                    is_split3d = false;
                }
            }
            _ => {}
        }

        self.edge_divide.set_face(self.face.clone());
        if is_split3d {
            if let Some(conv) = self.convert_curve3d.clone() {
                self.edge_divide.set_convert_curve3d_tool(conv);
            } else {
                self.edge_divide
                    .set_split_curve3d_tool(self.split_curve3d.clone());
            }
        }
        if let Some(conv) = self.convert_curve2d.clone() {
            self.edge_divide.set_convert_curve2d_tool(conv);
        } else {
            self.edge_divide
                .set_split_curve2d_tool(self.split_curve2d.clone());
        }

        let children: Vec<TopoShape> = {
            let ts = my_wire.0.tshape.read().expect("poisoned TShape lock");
            ts.children.clone()
        };

        for child in &children {
            let mut ctx = self.tool.context().clone();
            let sh = ctx.apply(child);
            let edges: Vec<Edge> = {
                let ts = sh.tshape.read().expect("poisoned TShape lock");
                ts.children
                    .iter()
                    .filter(|c| c.is_edge())
                    .map(|c| Edge(c.clone()))
                    .chain(if sh.is_edge() {
                        Some(Edge(sh.clone())).into_iter()
                    } else {
                        None.into_iter()
                    })
                    .collect()
            };
            // When Apply returns an edge directly, walk it; when it returns a
            // wire/compound, walk edge children. Also explore nested via
            // TopExp-style: if `sh` itself is EDGE, use it once.
            let edge_list: Vec<Edge> = if sh.is_edge() {
                vec![Edge(sh)]
            } else {
                crate::topo_tools::edges_of(&sh)
            };

            for e in edge_list {
                let ori = e.0.orientation();
                if ori == Orientation::Internal || ori == Orientation::External {
                    builder.add_edge(&mut new_wire, &e);
                    continue;
                }

                if !self.edge_divide.compute(&e) {
                    builder.add_edge(&mut new_wire, &e);
                    continue;
                }

                self.transfer.set_max_tolerance(self.tool.max_tolerance());
                if let Some(face) = &self.face {
                    self.transfer.init(&e, face);
                } else {
                    // `Init(E, null face)` — base arm without pcurve projection.
                    self.transfer = TransferParametersProj::new();
                    // UNPORTED exact null-face Init path details beyond empty Proj:
                    // ShapeAnalysis_TransferParametersProj.cxx:69-87 with F.IsNull().
                    let mut base_face_opt: Option<Face> = None;
                    let _ = &mut base_face_opt;
                }
                let was_sr = self.transfer.is_same_range();

                let the_knots3d = self.edge_divide.knots3d().to_vec();
                let the_knots2d = self.edge_divide.knots2d().to_vec();

                let mut split_values2d: Vec<f64> = Vec::new();
                let mut split_values3d: Vec<f64> = Vec::new();
                if self.edge_divide.has_curve2d() && self.edge_divide.has_curve3d() {
                    split_values2d = self.transfer.perform(&the_knots3d, true);
                    split_values3d = self.transfer.perform(&the_knots2d, false);
                    correct_split_values(
                        &the_knots3d,
                        &the_knots2d,
                        &mut split_values2d,
                        &mut split_values3d,
                    );
                }

                // Rebuild split tools from edge_divide state after Compute.
                let mut split3d = self.edge_divide.get_split_curve3d_tool().clone();
                let mut split2d = self.edge_divide.get_split_curve2d_tool().clone();
                let mut conv3d = self.edge_divide.convert_curve3d_tool_mut().cloned();
                let mut conv2d = self.edge_divide.convert_curve2d_tool_mut().cloned();

                let mut knots2d = the_knots2d.clone();
                let mut knots3d = the_knots3d.clone();

                if self.edge_divide.has_curve2d() {
                    if !the_knots3d.is_empty() && split_values2d.len() >= 2 {
                        let mut mid = split_values2d.clone();
                        mid.remove(0);
                        mid.pop();
                        if let Some(c) = &mut conv2d {
                            c.set_split_values(&mid);
                        } else {
                            split2d.set_split_values(&mid);
                        }
                    }
                    if let Some(c) = &mut conv2d {
                        c.build(true);
                        knots2d = c.split_values().to_vec();
                        split2d = c.clone_split_tool();
                    } else {
                        split2d.build(true);
                        knots2d = split2d.split_values().to_vec();
                    }
                }
                if self.edge_divide.has_curve3d() {
                    if !the_knots2d.is_empty() && split_values3d.len() >= 2 {
                        let mut mid = split_values3d.clone();
                        mid.remove(0);
                        mid.pop();
                        if let Some(c) = &mut conv3d {
                            c.set_split_values(&mid);
                        } else {
                            split3d.set_split_values(&mid);
                        }
                    }
                    if let Some(c) = &mut conv3d {
                        c.build(true);
                        knots3d = c.split_values().to_vec();
                        split3d = c.clone_split_tool();
                    } else {
                        split3d.build(true);
                        knots3d = split3d.split_values().to_vec();
                    }
                }

                let mut is_seam = self
                    .face
                    .as_ref()
                    .map(|f| BRepTool::is_closed_edge_face(&e, f))
                    .unwrap_or(false);
                let segments2d: Vec<Arc<dyn Curve2d>> = if self.edge_divide.has_curve2d() {
                    if let Some(c) = &conv2d {
                        c.get_curves().to_vec()
                    } else {
                        split2d.get_curves().to_vec()
                    }
                } else {
                    Vec::new()
                };
                let mut segments2d_r: Vec<Arc<dyn Curve2d>> = Vec::new();
                if is_seam {
                    if let Some(face) = &self.face {
                        let mut erev = e.clone();
                        erev.0.reverse();
                        if let Some((c2, f2, l2)) =
                            curve_on_surface_oriented(&erev, face, false)
                        {
                            let mut sp = SplitCurve2d::new();
                            sp.init(c2, f2, l2);
                            if !knots2d.is_empty() {
                                sp.set_split_values(&knots2d);
                            }
                            sp.perform(true);
                            let rev_knots = sp.split_values();
                            if rev_knots.len() != knots2d.len() {
                                is_seam = false;
                            } else {
                                segments2d_r = sp.get_curves().to_vec();
                            }
                        } else {
                            is_seam = false;
                        }
                    }
                }

                let v1o = first_vertex(&e);
                let v2o = last_vertex(&e);
                let is_forward = e.0.orientation() == Orientation::Forward;
                let tol_edge = BRepTool::edge_tolerance(&e);
                let is_deg = BRepTool::is_degenerated(&e);

                let Some(v1o) = v1o else {
                    builder.add_edge(&mut new_wire, &e);
                    continue;
                };
                let Some(v2o) = v2o else {
                    builder.add_edge(&mut new_wire, &e);
                    continue;
                };

                let mut v1 = Vertex::wrap(v1o.0.empty_copied()).unwrap_or_else(|| v1o.clone());
                {
                    let reg = GeometryRegistry::global();
                    if let Some(g) = reg.vertex_geom(&v1o.0) {
                        reg.set_vertex(&v1.0, g);
                    }
                }
                self.tool.context_mut().replace(&v1o.0, &v1.0);
                let mut v2 = if is_same(&v1o.0, &v2o.0) {
                    let mut v = v1.clone();
                    v.0.set_orientation(v2o.0.orientation());
                    v
                } else {
                    let mut v = Vertex::wrap(v2o.0.empty_copied()).unwrap_or_else(|| v2o.clone());
                    let reg = GeometryRegistry::global();
                    if let Some(g) = reg.vertex_geom(&v2o.0) {
                        reg.set_vertex(&v.0, g);
                    }
                    self.tool.context_mut().replace(&v2o.0, &v.0);
                    v
                };

                let mut af = 0.0;
                let mut al = 0.0;
                let mut c3d: Option<Arc<dyn Curve>> = None;
                if self.edge_divide.has_curve3d() {
                    if let Some((c, a, b)) = BRepTool::edge_curve(&e)
                        .map(|c| {
                            let (a, b) = BRepTool::edge_parameters(&e);
                            (c, a, b)
                        })
                    {
                        c3d = Some(c);
                        af = a;
                        al = b;
                    }
                } else if self.edge_divide.has_curve2d() {
                    if let (Some(face), Some((c2d, a, b))) = (
                        &self.face,
                        self.face
                            .as_ref()
                            .and_then(|f| curve_on_surface_oriented(&e, f, false)),
                    ) {
                        let _ = (face, c2d);
                        af = a;
                        al = b;
                    }
                }

                // NM vertices: collect INTERNAL/EXTERNAL children (`cxx:489-512`).
                let mut nm: Vec<(Vertex, f64)> = Vec::new();
                {
                    let children = e
                        .0
                        .tshape
                        .read()
                        .expect("poisoned")
                        .children
                        .clone();
                    for ch in children {
                        if matches!(
                            ch.orientation(),
                            Orientation::Internal | Orientation::External
                        ) {
                            if let Some(v) = Vertex::wrap(ch) {
                                let p = BRepTool::vertex_point(&v);
                                let ppar = if let Some(c) = &c3d {
                                    project_range(c.as_ref(), &p, self.tool.precision(), af, al, false)
                                        .param
                                } else {
                                    0.0
                                };
                                nm.push((v, ppar));
                            }
                        }
                    }
                }

                let segments3d: Vec<Arc<dyn Curve>> = if self.edge_divide.has_curve3d() {
                    if let Some(c) = &conv3d {
                        c.get_curves().to_vec()
                    } else {
                        split3d.get_curves().to_vec()
                    }
                } else {
                    Vec::new()
                };

                let mut nbc = 0usize;
                if !segments3d.is_empty() {
                    nbc = segments3d.len();
                    if !segments2d.is_empty() {
                        nbc = nbc.min(segments2d.len());
                    }
                } else if !segments2d.is_empty() {
                    nbc = segments2d.len();
                }

                let done3d = conv3d
                    .as_ref()
                    .map(|c| c.status(SHAPEEXTEND_DONE))
                    .unwrap_or_else(|| split3d.status(SHAPEEXTEND_DONE));
                let done2d = conv2d
                    .as_ref()
                    .map(|c| c.status(SHAPEEXTEND_DONE))
                    .unwrap_or_else(|| split2d.status(SHAPEEXTEND_DONE));
                if nbc <= 1 && !done3d && !done2d {
                    builder.add_edge(&mut new_wire, &e);
                    continue;
                }

                self.status |= SHAPEEXTEND_DONE1;

                let mut res_wire = Wire::new();
                let mut num_e = 0i32;
                let mut pnt_v1 = BRepTool::vertex_point(&v1);

                self.fix_small
                    .set_min_tolerance(self.tool.min_tolerance());
                self.fix_small.init(&e, self.face.as_ref());
                self.fix_small
                    .set_split_curve3d_tool(split3d.clone());
                self.fix_small
                    .set_split_curve2d_tool(split2d.clone());
                self.fix_small
                    .set_precision(self.tool.min_tolerance());

                let mut sav_num = 0usize;
                let mut sav_parf = 0.0;
                let mut small = 0i32;

                for icurv in 1..=nbc {
                    let mut the_new_curve3d = segments3d.get(icurv - 1).cloned();
                    let mut the_new_pcurve1 = segments2d.get(icurv - 1).cloned();
                    let mut rev_pcurve = if is_seam {
                        segments2d_r.get(icurv - 1).cloned()
                    } else {
                        None
                    };

                    let mut v_mid = Vertex::new();
                    if icurv <= nbc && nbc != 1 && !is_deg {
                        let (par, parf, p, p1, pm) = if let Some(ref c3) = the_new_curve3d {
                            let (par, parf) = if is_bounded3d(c3.as_ref()) {
                                (c3.last_parameter(), c3.first_parameter())
                            } else {
                                (knots3d[icurv], knots3d[icurv - 1])
                            };
                            let p = c3.d0(par);
                            let p1 = c3.d0(parf);
                            let pm = c3.d0((parf + par) / 2.0);
                            (par, parf, p, p1, pm)
                        } else {
                            if surf.is_none() {
                                if let Some(face) = &self.face {
                                    surf = BRepTool::face_surface(face);
                                }
                            }
                            let Some(ref pc) = the_new_pcurve1 else {
                                break;
                            };
                            let (par, parf) = if is_bounded2d(pc.as_ref()) {
                                (pc.last_parameter(), pc.first_parameter())
                            } else {
                                (knots2d[icurv], knots2d[icurv - 1])
                            };
                            let Some(ref s) = surf else {
                                break;
                            };
                            let p2d = pc.d0(par);
                            let p2df = pc.d0(parf);
                            let p2dm = pc.d0((parf + par) / 2.0);
                            let p = s.d0(p2d.x(), p2d.y());
                            let p1 = s.d0(p2df.x(), p2df.y());
                            let pm = s.d0(p2dm.x(), p2dm.y());
                            (par, parf, p, p1, pm)
                        };

                        if p.distance(&pnt_v1) < self.tool.min_tolerance()
                            && p.distance(&pm) < self.tool.min_tolerance()
                            && self.face.is_some()
                        {
                            if small == 0 {
                                sav_parf = parf;
                                sav_num = icurv;
                            }
                            small += 1;
                            if icurv == nbc {
                                let mut vvv = v1.clone();
                                vvv.0.set_orientation(v2.0.orientation());
                                self.tool.context_mut().replace(&v2.0, &vvv.0);
                            }
                            continue;
                        }
                        if small != 0 {
                            if p.distance(&p1) > self.tool.min_tolerance()
                                || p.distance(&pm) > self.tool.min_tolerance()
                            {
                                let pmid = GpPnt::new(
                                    0.5 * (pnt_v1.x() + p1.x()),
                                    0.5 * (pnt_v1.y() + p1.y()),
                                    0.5 * (pnt_v1.z() + p1.z()),
                                );
                                v1.set_point(pmid);
                            } else {
                                let mut atmp = the_new_curve3d.clone();
                                let mut atmp2d = the_new_pcurve1.clone();
                                let mut atmp_r = rev_pcurve.clone();
                                let mut sf = sav_parf;
                                let mut sl = par;
                                if self.fix_small.approx(
                                    &mut atmp, &mut atmp2d, &mut atmp_r, &mut sf, &mut sl,
                                ) {
                                    the_new_curve3d = atmp;
                                    the_new_pcurve1 = atmp2d;
                                    rev_pcurve = atmp_r;
                                } else {
                                    let pmid = GpPnt::new(
                                        0.5 * (pnt_v1.x() + p1.x()),
                                        0.5 * (pnt_v1.y() + p1.y()),
                                        0.5 * (pnt_v1.z() + p1.z()),
                                    );
                                    v1.set_point(pmid);
                                }
                            }
                            small = 0;
                        }
                        if icurv != nbc {
                            v_mid = builder.make_vertex(p, tol_edge);
                            pnt_v1 = p;
                        } else {
                            v_mid = v2.clone();
                        }
                    }

                    let mut new_edge = if is_forward {
                        v1.0.set_orientation(Orientation::Forward);
                        v_mid.0.set_orientation(Orientation::Reversed);
                        copy_replace_vertices_with(&e, Some(&v1), Some(&v_mid))
                    } else {
                        v1.0.set_orientation(Orientation::Reversed);
                        v_mid.0.set_orientation(Orientation::Forward);
                        copy_replace_vertices_with(&e, Some(&v_mid), Some(&v1))
                    };
                    copy_pcurves(&new_edge, &e);
                    let reg = GeometryRegistry::global();
                    if let Some(c3) = &the_new_curve3d {
                        reg.set_edge_curve3d(&new_edge.0, c3.clone(), 0.0);
                    } else if is_deg {
                        reg.set_degenerated(&new_edge.0, true);
                    }

                    if sav_num == 0 {
                        sav_num = icurv;
                    }
                    let (mut f3d, mut l3d) = (0.0, 0.0);
                    let mut sr_new = true;
                    if let Some(ref c3) = the_new_curve3d {
                        if is_bounded3d(c3.as_ref()) {
                            f3d = c3.first_parameter();
                            l3d = c3.last_parameter();
                            sr_new = f3d == knots3d[sav_num - 1] && l3d == knots3d[icurv];
                        } else {
                            f3d = knots3d[sav_num - 1];
                            l3d = knots3d[icurv];
                            sr_new = true;
                        }
                    }

                    let (mut f2d, mut l2d) = (0.0, 0.0);
                    if let Some(ref pc) = the_new_pcurve1 {
                        if is_bounded2d(pc.as_ref()) {
                            f2d = pc.first_parameter();
                            l2d = pc.last_parameter();
                            sr_new &= f2d == knots2d[sav_num - 1] && l2d == knots2d[icurv];
                        } else {
                            f2d = knots2d[sav_num - 1];
                            l2d = knots2d[icurv];
                        }
                    }

                    if the_new_curve3d.is_some() {
                        self.transfer.transfer_range(
                            &mut new_edge,
                            knots3d[sav_num - 1],
                            knots3d[icurv],
                            false,
                        );
                    } else {
                        self.transfer.transfer_range(
                            &mut new_edge,
                            knots2d[sav_num - 1],
                            knots2d[icurv],
                            true,
                        );
                    }
                    sav_num = 0;

                    if let Some(face) = &self.face {
                        if let Some(surf) = BRepTool::face_surface(face) {
                            if is_seam {
                                let (c1, c2) = if new_edge.0.orientation() == Orientation::Forward {
                                    (the_new_pcurve1.clone(), rev_pcurve.clone())
                                } else {
                                    (rev_pcurve.clone(), the_new_pcurve1.clone())
                                };
                                if let (Some(a), Some(b)) = (c1, c2) {
                                    reg.set_edge_pcurves_on_surface(
                                        &new_edge.0,
                                        &surf,
                                        vec![a, b],
                                        0.0,
                                    );
                                }
                            } else if let Some(pc) = &the_new_pcurve1 {
                                reg.update_edge_pcurve_on_surface(
                                    &new_edge.0,
                                    &surf,
                                    Some(pc.clone()),
                                    0.0,
                                );
                            }
                        }
                    }

                    if the_new_curve3d.is_some() {
                        crate::shhealing::ShapeBuildEdge.set_range3d(&new_edge, f3d, l3d);
                    }
                    if the_new_pcurve1.is_some() {
                        if let Some(face) = &self.face {
                            let key = GeometryRegistry::shape_key(&face.0);
                            reg.set_pcurve_range(&new_edge.0, key, f2d, l2d);
                        }
                    }
                    if (!was_sr || !sr_new) && !BRepTool::is_degenerated(&new_edge) {
                        reg.set_same_range(&new_edge.0, false);
                    }

                    // `cxx:844-874`: CopyNMVertex onto each new edge segment.
                    let afpar = if self.edge_divide.has_curve3d() {
                        f3d
                    } else {
                        f2d
                    };
                    let alpar = if self.edge_divide.has_curve3d() {
                        l3d
                    } else {
                        l2d
                    };
                    let mut n = 0usize;
                    while n < nm.len() {
                        let (a_vold, apar) = (nm[n].0.clone(), nm[n].1);
                        if let Some(a_nm) = copy_nm_vertex_edge(&a_vold, &new_edge, &e) {
                            self.tool.context_mut().replace(&a_vold.0, &a_nm.0);
                            if (apar - afpar).abs() <= PCONFUSION {
                                // `cxx:854-856`: coincide with V1.
                                self.tool.context_mut().replace(&a_nm.0, &v1.0);
                            } else if (apar - alpar).abs() <= PCONFUSION {
                                // `cxx:858-860`: coincide with V.
                                self.tool.context_mut().replace(&a_nm.0, &v_mid.0);
                            } else if apar > afpar && apar < alpar {
                                // `cxx:862-864`: interior NM vertex.
                                builder.add(&mut new_edge.0, &a_nm.0);
                            } else {
                                n += 1;
                                continue;
                            }
                            nm.remove(n);
                        } else {
                            n += 1;
                        }
                    }

                    builder.add_edge(&mut res_wire, &new_edge);
                    builder.add_edge(&mut new_wire, &new_edge);
                    num_e += 1;
                    v1 = v_mid;
                }

                if num_e > 0 {
                    res_wire.0.set_closed(BRepTool::is_closed(&res_wire.0));
                    self.tool.context_mut().replace(&e.0, &res_wire.0);
                } else {
                    self.tool.context().remove(&e.0);
                }
            }
        }

        if self.status(SHAPEEXTEND_DONE) {
            new_wire.0.set_closed(BRepTool::is_closed(&new_wire.0));
            let mut ctx = self.tool.context().clone();
            let mut applied = ctx.apply(&new_wire.0);
            applied.set_orientation(my_wire.0.orientation());
            self.wire = Wire::wrap(applied);
        }
    }
}
