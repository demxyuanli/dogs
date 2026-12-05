//! The lazy sub-shape builders of `BRepPrim_GWedge`.
//!
//! Source: `BRepPrim_GWedge.cxx:360-986` (OCCT 8.0.1) — `Shell`, `Face`,
//! `Wire`, `Edge`, `Vertex` — together with the `BRepPrim_Builder` calls they
//! make (`BRepPrim_Builder.cxx:52-229`).
//!
//! | OCCT method (`cxx`)  | Rust method                |
//! |----------------------|----------------------------|
//! | `Vertex` (`:1076`)   | [`GWedge::vertex`]         |
//! | `Edge` (`:901`)      | [`GWedge::edge`]           |
//! | `Wire` (`:673`)      | [`GWedge::wire`]           |
//! | `Face` (`:517`)      | [`GWedge::face`]           |
//! | `Shell` (`:360`)     | [`GWedge::shell`]          |
//!
//! `BRepPrim_Builder` is a thin wrapper over `BRep_Builder`; the port calls
//! [`TopoBuilder`] and [`GeometryRegistry`] with the same arguments:
//!
//! * `MakeVertex(V, P)` — `BRep_Builder::MakeVertex(V, P, Precision::Confusion())`
//!   (`BRepPrim_Builder.cxx:129-132`);
//! * `MakeEdge(E, L)` — `BRep_Builder::MakeEdge(E, new Geom_Line(L),
//!   Precision::Confusion())` (`BRepPrim_Builder.cxx:81-84`);
//! * `MakeFace(F, P)` — `BRep_Builder::MakeFace(F, new Geom_Plane(P),
//!   Precision::Confusion())` (`BRepPrim_Builder.cxx:59-62`);
//! * `MakeShell(S)` — `MakeShell(S); S.Closed(true);`
//!   (`BRepPrim_Builder.cxx:52-56`);
//! * `SetPCurve(E, F, L)` — `BRep_Builder::UpdateEdge(E, new Geom2d_Line(L), F,
//!   Precision::Confusion())` (`BRepPrim_Builder.cxx:95-98`);
//! * `AddEdgeVertex(E, V, P, direct)` — `VV.Reverse()` when `!direct`,
//!   `Add(E, VV)`, `UpdateVertex(VV, P, E, Precision::Confusion())`
//!   (`BRepPrim_Builder.cxx:141-153`);
//! * `AddWireEdge(W, E, direct)` — `EE.Reverse()` when `!direct`, `Add(W, EE)`
//!   (`BRepPrim_Builder.cxx:183-192`);
//! * `AddFaceWire` / `AddShellFace` — `Add(F, W)` / `Add(S, F)`
//!   (`BRepPrim_Builder.cxx:194-205`);
//! * `CompleteEdge` / `CompleteWire` / `CompleteFace` / `CompleteShell` —
//!   `BRepTools::Update(E/W/F/S)` plus `W.Closed(BRep_Tool::IsClosed(W))` /
//!   `S.Closed(BRep_Tool::IsClosed(S))` (`BRepPrim_Builder.cxx:207-229`).
//!
//! `BRepTools::Update` is a no-op for `TopoDS_Edge` and `TopoDS_Wire`
//! (`BRepTools.cxx:375`, `:379`), and for a face it is
//! `if (!F.Checked()) { UpdateFaceUVPoints(F); F.TShape()->Checked(true); }`
//! (`BRepTools.cxx:383-391`) — which only re-derives the cached UV endpoints
//! of the edge pcurves that `SetPCurve` has just written, so the port has no
//! state to reset. The `Closed` writes of `CompleteWire` / `CompleteShell` are
//! ported because `BRep_Tool::IsClosed` is a real query over the built
//! topology.
//!
//! The two-pcurve `SetPCurve(E, F, L1, L2)` arm
//! (`BRepPrim_Builder.cxx:101-119`) is **not** reachable here: every `GWedge`
//! face is a plane, and `Face` only ever calls the single-`gp_Lin2d` overload.
//! `MakeDegeneratedEdge` (`BRepPrim_Builder.cxx:73-78`) and the
//! `AddEdgeVertex(E, V, P1, P2)` / `SetParameters` overloads
//! (`BRepPrim_Builder.cxx:157-181`) belong to `BRepPrim_OneAxis`, not to
//! `GWedge`.

use std::sync::Arc;

use occt_core::elib::{clib, slib};
use occt_core::gp::{GpAx2d, GpDir2d, GpLin2d, GpPln, GpPnt2d};
use occt_core::precision::CONFUSION;
use occt_geom::{Curve, GeomLine, GeomPlane, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::Geom2dLine;

use crate::abs::Orientation;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, Shell, Vertex, Wire};
use crate::tgeometry::GeometryRegistry;

use super::direction::{num_dir2, Direction};
use super::GWedge;

impl GWedge {
    /// `Vertex(d1, d2, d3)` (`cxx:1076-1131`). `None` is the
    /// `Standard_DomainError` arm for a nonexistent vertex.
    pub fn vertex(&mut self, d1: Direction, d2: Direction, d3: Direction) -> Option<Vertex> {
        if !self.has_vertex(d1, d2, d3) {
            return None;
        }
        let i = super::num_dir3(d1, d2, d3)?;
        if !self.vertices_built[i] {
            // `myBuilder.MakeVertex(myVertices[i], Point(d1, d2, d3));`
            // (`cxx:1089`).
            let p = self.point(d1, d2, d3)?;
            self.vertices[i] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            self.propagate_vertex_aliases(i);
            self.vertices_built[i] = true;
        }
        self.vertices[i].clone()
    }

    /// The two alias blocks of `Vertex` (`cxx:1091-1124`): a collapsed
    /// `Z2Max == Z2Min` shares the vertex between the min and max Z, a collapsed
    /// `X2Max == X2Min` shares it between the min and max X.
    fn propagate_vertex_aliases(&mut self, i: usize) {
        // `if (Z2Max == Z2Min) { ... }` (`cxx:1091-1107`).
        if self.z2_max == self.z2_min {
            if i == 2 || i == 6 {
                self.vertices[3] = self.vertices[2].clone();
                self.vertices[7] = self.vertices[6].clone();
                self.vertices_built[3] = true;
                self.vertices_built[7] = true;
            } else if i == 3 || i == 7 {
                self.vertices[2] = self.vertices[3].clone();
                self.vertices[6] = self.vertices[7].clone();
                self.vertices_built[2] = true;
                self.vertices_built[6] = true;
            }
        }
        // `if (X2Max == X2Min) { ... }` (`cxx:1108-1124`).
        if self.x2_max == self.x2_min {
            if i == 2 || i == 3 {
                self.vertices[6] = self.vertices[2].clone();
                self.vertices[7] = self.vertices[3].clone();
                self.vertices_built[6] = true;
                self.vertices_built[7] = true;
            } else if i == 6 || i == 7 {
                self.vertices[2] = self.vertices[6].clone();
                self.vertices[3] = self.vertices[7].clone();
                self.vertices_built[2] = true;
                self.vertices_built[3] = true;
            }
        }
    }

    /// `Edge(d1, d2)` (`cxx:901-986`). `None` is the `Standard_DomainError`
    /// arm for a nonexistent edge.
    pub fn edge(&mut self, d1: Direction, d2: Direction) -> Option<Edge> {
        if !self.has_edge(d1, d2) {
            return None;
        }
        let i = num_dir2(d1, d2)?;
        if !self.edges_built[i] {
            // `switch (i / 4) { case 0: dd1 = ZMin; dd2 = ZMax; case 1: dd1 =
            // XMin; dd2 = XMax; case 2: dd1 = YMin; dd2 = YMax; }`
            // (`cxx:912-934`).
            let (dd1, dd2) = match i / 4 {
                0 => (Direction::ZMin, Direction::ZMax),
                1 => (Direction::XMin, Direction::XMax),
                _ => (Direction::YMin, Direction::YMax),
            };

            // `gp_Lin L = Line(d1, d2); myBuilder.MakeEdge(myEdges[i], L);`
            // (`cxx:937-938`).
            let l = self.line(d1, d2)?;
            let b = TopoBuilder::new();
            let curve: Arc<dyn Curve> = Arc::new(GeomLine::new(l));
            let mut e = b.make_edge(curve, 0.0, 0.0);
            let reg = GeometryRegistry::global();
            // `BRep_Builder::MakeEdge(E, C, Tol)` writes `Tol` as the edge
            // tolerance (`BRepPrim_Builder.cxx:81-84`).
            reg.set_edge_tolerance(&e.0, CONFUSION);

            // `if (HasVertex(d1, d2, dd2)) myBuilder.AddEdgeVertex(myEdges[i],
            // Vertex(d1, d2, dd2), ElCLib::Parameter(L, Point(d1, d2, dd2)),
            // false);` (`cxx:941-946`).
            if self.has_vertex(d1, d2, dd2) {
                if let (Some(v), Some(p)) = (self.vertex(d1, d2, dd2), self.point(d1, d2, dd2)) {
                    let vv = v.0.oriented(Orientation::Reversed);
                    b.add(&mut e.0, &vv);
                    let par = clib::line_parameter(&l, &p);
                    reg.set_vertex_parameter_on_edge(&e.0, &vv, par);
                }
            }
            // `if (HasVertex(d1, d2, dd1)) myBuilder.AddEdgeVertex(myEdges[i],
            // Vertex(d1, d2, dd1), ElCLib::Parameter(L, Point(d1, d2, dd1)),
            // true);` (`cxx:948-953`).
            if self.has_vertex(d1, d2, dd1) {
                if let (Some(v), Some(p)) = (self.vertex(d1, d2, dd1), self.point(d1, d2, dd1)) {
                    let vv = v.0.oriented(Orientation::Forward);
                    b.add(&mut e.0, &vv);
                    let par = clib::line_parameter(&l, &p);
                    reg.set_vertex_parameter_on_edge(&e.0, &vv, par);
                }
            }

            self.edges[i] = Some(e);
            self.propagate_edge_aliases(i);
            // `myBuilder.CompleteEdge(myEdges[i]); EdgesBuilt[i] = true;`
            // (`cxx:982-983`) — `BRepTools::Update(TopoDS_Edge)` is empty
            // (`BRepTools.cxx:375`).
            self.edges_built[i] = true;
        }
        self.edges[i].clone()
    }

    /// The two alias blocks of `Edge` (`cxx:955-979`): a collapsed
    /// `Z2Max == Z2Min` shares edge 6 with 7, a collapsed `X2Max == X2Min`
    /// shares edge 1 with 3.
    fn propagate_edge_aliases(&mut self, i: usize) {
        // `if (Z2Max == Z2Min) { ... }` (`cxx:955-966`).
        if self.z2_max == self.z2_min {
            if i == 6 {
                self.edges[7] = self.edges[6].clone();
                self.edges_built[7] = true;
            } else if i == 7 {
                self.edges[6] = self.edges[7].clone();
                self.edges_built[6] = true;
            }
        }
        // `if (X2Max == X2Min) { ... }` (`cxx:967-979`).
        if self.x2_max == self.x2_min {
            if i == 1 {
                self.edges[3] = self.edges[1].clone();
                self.edges_built[3] = true;
            } else if i == 3 {
                self.edges[1] = self.edges[3].clone();
                self.edges_built[1] = true;
            }
        }
    }

    /// `Wire(d1)` (`cxx:673-736`).
    pub fn wire(&mut self, d1: Direction) -> Option<Wire> {
        let i = super::num_dir1(d1);
        if !self.wires_built[i] {
            let (dd1, dd2, dd3, dd4) = Self::wire_dirs(i);
            // `myBuilder.MakeWire(myWires[i]);` (`cxx:712`).
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            // `if (HasEdge(d1, dd4)) myBuilder.AddWireEdge(myWires[i],
            // Edge(d1, dd4), false);` (`cxx:714-717`).
            if self.has_edge(d1, dd4) {
                if let Some(e) = self.edge(d1, dd4) {
                    b.add(&mut w.0, &e.0.oriented(Orientation::Reversed));
                }
            }
            // `if (HasEdge(d1, dd3)) ... false;` (`cxx:718-721`).
            if self.has_edge(d1, dd3) {
                if let Some(e) = self.edge(d1, dd3) {
                    b.add(&mut w.0, &e.0.oriented(Orientation::Reversed));
                }
            }
            // `if (HasEdge(d1, dd2)) ... true;` (`cxx:722-725`).
            if self.has_edge(d1, dd2) {
                if let Some(e) = self.edge(d1, dd2) {
                    b.add(&mut w.0, &e.0.oriented(Orientation::Forward));
                }
            }
            // `if (HasEdge(d1, dd1)) ... true;` (`cxx:726-729`).
            if self.has_edge(d1, dd1) {
                if let Some(e) = self.edge(d1, dd1) {
                    b.add(&mut w.0, &e.0.oriented(Orientation::Forward));
                }
            }
            // `myBuilder.CompleteWire(myWires[i]); WiresBuilt[i] = true;`
            // (`cxx:731-732`) — `W.Closed(BRep_Tool::IsClosed(W))`
            // (`BRepPrim_Builder.cxx:219`).
            w.0.set_closed(BRepTool::is_closed(&w.0));
            self.wires[i] = Some(w);
            self.wires_built[i] = true;
        }
        self.wires[i].clone()
    }

    /// `Face(d1)` (`cxx:517-619`).
    pub fn face(&mut self, d1: Direction) -> Option<Face> {
        let i = super::num_dir1(d1);
        if !self.faces_built[i] {
            // `gp_Pln P = Plane(d1); myBuilder.MakeFace(myFaces[i], P);`
            // (`cxx:522-523`).
            let p = self.plane(d1);
            let b = TopoBuilder::new();
            let surface: Arc<dyn Surface> = Arc::new(GeomPlane::new(p.clone()));
            let mut f = b.make_face_with_tolerance(surface, &[], CONFUSION);
            // `if (HasWire(d1)) myBuilder.AddFaceWire(myFaces[i], Wire(d1));`
            // (`cxx:524-527`).
            if self.has_wire(d1) {
                if let Some(w) = self.wire(d1) {
                    b.add(&mut f.0, &w.0);
                }
            }
            // `if (i % 2 == 0) myBuilder.ReverseFace(myFaces[i]);`
            // (`cxx:528-531`).
            if i % 2 == 0 {
                f.0.reverse();
            }

            self.faces[i] = Some(f);
            // The pcurve block (`cxx:533-614`) runs after the face exists, so
            // the stored face is the one `UpdateEdge` keys the pcurves on.
            self.set_face_pcurves(d1, i, &p);
            // `myBuilder.CompleteFace(myFaces[i]); FacesBuilt[i] = true;`
            // (`cxx:615-616`).
            self.faces_built[i] = true;
        }
        self.faces[i].clone()
    }

    /// The pcurve block of `Face` (`cxx:533-614`): four
    /// `BRepPrim_Builder::SetPCurve(E, F, gp_Lin2d)` calls, one per neighbour
    /// direction of the face, in the `dd4, dd3, dd2, dd1` order.
    ///
    /// `myEdges[BRepPrim_Wedge_NumDir2(d1, dd)]` is read directly (`cxx:578`,
    /// `:588`, `:598`, `:608`) rather than through `Edge(d1, dd)`, so an edge
    /// that the alias blocks of `Edge` already shared is the one written here
    /// — the port does the same by reading `self.edges[..]` instead of calling
    /// [`Self::edge`].
    fn set_face_pcurves(&mut self, d1: Direction, i: usize, p: &GpPln) {
        // `switch (i / 2) { ... }` (`cxx:537-564`).
        let (dd1, dd2, dd3, dd4) = match i / 2 {
            // `case 0:` XMin XMax (`cxx:543-549`).
            0 => (Direction::ZMin, Direction::YMax, Direction::ZMax, Direction::YMin),
            // `case 1:` YMin YMax (`cxx:551-557`).
            1 => (Direction::XMin, Direction::ZMax, Direction::XMax, Direction::ZMin),
            // `case 2:` ZMin ZMax (`cxx:559-563`).
            _ => (Direction::YMin, Direction::XMax, Direction::YMax, Direction::XMin),
        };
        let dx = *p.x_axis().direction();
        let dy = *p.y_axis().direction();
        let reg = GeometryRegistry::global();
        let Some(face) = self.faces[i].clone() else {
            return;
        };
        let face_key = GeometryRegistry::shape_key(&face.0);
        for dd in [dd4, dd3, dd2, dd1] {
            if !self.has_edge(d1, dd) {
                continue;
            }
            let Some(l) = self.line(d1, dd) else { continue };
            let Some(ei) = num_dir2(d1, dd) else { continue };
            let Some(edge) = self.edges[ei].clone() else {
                continue;
            };
            // `ElSLib::Parameters(P, L.Location(), U, V);` (`cxx:574`).
            let (u, v) = slib::plane_parameters(&p.pos, &l.location());
            // `DU = L.Direction() * DX; DV = L.Direction() * DY;` (`cxx:575-576`).
            let du = l.direction().dot(&dx);
            let dv = l.direction().dot(&dy);
            // `gp_Lin2d(gp_Pnt2d(U, V), gp_Dir2d(DU, DV))` (`cxx:578-579`).
            let Ok(dir2d) = GpDir2d::new(du, dv) else {
                continue;
            };
            let lin2d = GpLin2d::new(GpAx2d::new(GpPnt2d::new(u, v), dir2d));
            // `myBuilder.SetPCurve(edge, face, gp_Lin2d(...))`
            // (`cxx:577-579`).
            let c2d: Arc<dyn Curve2d> = Arc::new(Geom2dLine::new(lin2d.pos));
            reg.set_edge_pcurve(&edge.0, face_key, c2d);
        }
    }

    /// `Shell()` (`cxx:360-398`). `None` is the `Standard_DomainError` arm for
    /// a degenerated shape.
    pub fn shell(&mut self) -> Option<Shell> {
        if self.is_degenerated_shape() {
            return None;
        }
        if !self.shell_built {
            // `myBuilder.MakeShell(myShell);` (`cxx:364`) —
            // `MakeShell(S); S.Closed(true);` (`BRepPrim_Builder.cxx:52-56`).
            let b = TopoBuilder::new();
            let mut sh = b.make_shell(&[]);
            sh.0.set_closed(true);
            // The six `HasFace` / `AddShellFace` arms in the `XMin, XMax, YMin,
            // YMax, ZMin, ZMax` order of `cxx:366-391`.
            for d in [
                Direction::XMin,
                Direction::XMax,
                Direction::YMin,
                Direction::YMax,
                Direction::ZMin,
                Direction::ZMax,
            ] {
                if self.has_face(d) {
                    if let Some(f) = self.face(d) {
                        b.add(&mut sh.0, &f.0);
                    }
                }
            }
            // `myShell.Closed(BRep_Tool::IsClosed(myShell));
            // myBuilder.CompleteShell(myShell); ShellBuilt = true;`
            // (`cxx:393-395`) — `CompleteShell` repeats the same
            // `S.Closed(BRep_Tool::IsClosed(S))` write
            // (`BRepPrim_Builder.cxx:235-238`).
            sh.0.set_closed(BRepTool::is_closed(&sh.0));
            self.shell = Some(sh);
            self.shell_built = true;
        }
        self.shell.clone()
    }
}
