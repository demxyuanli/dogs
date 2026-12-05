//! The five faces and the shell of `BRepPrim_OneAxis`.
//!
//! Source: `BRepPrim_OneAxis.cxx:338-657` (OCCT 8.0.1). `MakeFace(F, gp_Pln)`
//! is `BRepPrim_Builder::MakeFace` (`BRepPrim_Builder.cxx:58-61`):
//! `MakeFace(F, new Geom_Plane(P), Precision::Confusion())`.
//!
//! `None` is the `Standard_DomainError` arm of a `Raise_if`.

use std::sync::Arc;

use occt_core::gp::{GpAx2, GpAx22d, GpAx2d, GpAx3, GpCirc2d, GpDir2d, GpLin2d, GpPln, GpPnt2d, GpVec};
use occt_core::precision::CONFUSION;
use occt_geom::{GeomPlane, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::{Geom2dCircle, Geom2dLine};

use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Face, Shell};
use crate::tgeometry::GeometryRegistry;

use super::{
    OneAxis, EAXIS, EBOTEND, EBOTSTART, EBOTTOM, EEND, ETOP, ETOPEND, ETOPSTART, ESTART,
    FBOTTOM, FEND, FLATERAL, FSTART, FTOP, PCURVE_OFFSET_FACTOR,
};

impl OneAxis {
    /// `Shell()` (`cxx:338-364`).
    pub fn shell(&mut self) -> Shell {
        if !self.shell_built {
            // `MakeShell(S); S.Closed(true);` (`BRepPrim_Builder.cxx:52-56`).
            let b = TopoBuilder::new();
            let mut sh = b.make_shell(&[]);
            sh.0.set_closed(true);
            b.add(&mut sh.0, &self.lateral_face().0);
            if self.has_top() {
                if let Some(f) = self.top_face() {
                    b.add(&mut sh.0, &f.0);
                }
            }
            if self.has_bottom() {
                if let Some(f) = self.bottom_face() {
                    b.add(&mut sh.0, &f.0);
                }
            }
            if self.has_sides() {
                if let Some(f) = self.start_face() {
                    b.add(&mut sh.0, &f.0);
                }
                if let Some(f) = self.end_face() {
                    b.add(&mut sh.0, &f.0);
                }
            }
            // `myShell.Closed(BRep_Tool::IsClosed(myShell));
            // myBuilder.CompleteShell(myShell); ShellBuilt = true;`
            // (`cxx:359-361`) — `CompleteShell` repeats the same write
            // (`BRepPrim_Builder.cxx:235-238`).
            sh.0.set_closed(BRepTool::is_closed(&sh.0));
            self.shell = Some(sh);
            self.shell_built = true;
        }
        self.shell.clone().unwrap_or_else(Shell::new)
    }

    /// `LateralFace()` (`cxx:367-444`).
    pub fn lateral_face(&mut self) -> Face {
        if !self.faces_built[FLATERAL] {
            let meridian = self.meridian.clone();
            let axes = self.axes;
            let mut f = meridian.make_empty_lateral_face(&axes);
            let face_key = GeometryRegistry::shape_key(&f.0);

            // `AddFaceWire(myFaces[FLATERAL], LateralWire())` — or the two
            // halves for a doubly infinite meridian (`cxx:378-384`).
            let b = TopoBuilder::new();
            if self.v_max_infinite() && self.v_min_infinite() {
                let w = self.lateral_start_wire();
                b.add(&mut f.0, &w.0);
                let w = self.lateral_end_wire();
                b.add(&mut f.0, &w.0);
            } else {
                let w = self.lateral_wire();
                b.add(&mut f.0, &w.0);
            }
            self.faces[FLATERAL] = Some(f);

            let x_dir = Self::x_dir2d();
            let y_dir = Self::y_dir2d();
            if self.meridian_closed() {
                // closed edge (`cxx:389-395`).
                let l1 = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, self.v_min), x_dir));
                let l2 = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, self.v_max), x_dir));
                self.pc2(ETOP, face_key, l1, l2);
            } else {
                if !self.v_max_infinite() {
                    let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, self.v_max), x_dir));
                    self.pc1(ETOP, face_key, l);
                    if !self.has_sides() || self.meridian_on_axis(self.v_max) {
                        // closed edge set parameters (`cxx:404-407`). OCCT also
                        // evaluates `TopEndVertex()` (unused by
                        // `SetParameters`), which builds the vertex.
                        self.top_end_vertex();
                        self.set_edge_parameters(ETOP, 0.0, self.angle);
                    }
                }
                if !self.v_min_infinite() {
                    let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, self.v_min), x_dir));
                    self.pc1(EBOTTOM, face_key, l);
                    if !self.has_sides() || self.meridian_on_axis(self.v_min) {
                        // `cxx:417-419`, with the same `BottomEndVertex()`
                        // build side effect.
                        self.bottom_end_vertex();
                        self.set_edge_parameters(EBOTTOM, 0.0, self.angle);
                    }
                }
            }
            if self.has_sides() {
                let l = GpLin2d::new(GpAx2d::new(
                    GpPnt2d::new(0.0, -self.meridian_offset),
                    y_dir,
                ));
                self.pc1(ESTART, face_key, l);
                let l = GpLin2d::new(GpAx2d::new(
                    GpPnt2d::new(self.angle, -self.meridian_offset),
                    y_dir,
                ));
                self.pc1(EEND, face_key, l);
            } else {
                // closed edge (`cxx:434-438`).
                let l1 = GpLin2d::new(GpAx2d::new(
                    GpPnt2d::new(self.angle, -self.meridian_offset),
                    y_dir,
                ));
                let l2 = GpLin2d::new(GpAx2d::new(
                    GpPnt2d::new(0.0, -self.meridian_offset),
                    y_dir,
                ));
                self.pc2(ESTART, face_key, l1, l2);
            }
            self.faces_built[FLATERAL] = true;
        }
        self.faces[FLATERAL].clone().unwrap_or_else(Face::new)
    }

    /// `TopFace()` (`cxx:448-483`).
    pub fn top_face(&mut self) -> Option<Face> {
        if !self.faces_built[FTOP] {
            if !self.has_top() {
                return None;
            }
            let mp = self.meridian_value(self.v_max);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let ax3 = GpAx3::from_point_dir_x(p, self.axes.direction(), self.axes.x_direction())
                .unwrap_or_default();
            let mut f = Self::make_planar_face(&ax3);
            let face_key = GeometryRegistry::shape_key(&f.0);
            let w = self.top_wire()?;
            TopoBuilder::new().add(&mut f.0, &w.0);
            self.faces[FTOP] = Some(f);

            let circ = GpCirc2d::new(GpAx22d::from_xdir(GpPnt2d::new(0.0, 0.0), Self::x_dir2d()), mp.x());
            self.pc1_circ(ETOP, face_key, circ);
            if self.has_sides() {
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), Self::x_dir2d()));
                self.pc1(ETOPSTART, face_key, l);
                if let Ok(d) = GpDir2d::new(self.angle.cos(), self.angle.sin()) {
                    let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), d));
                    self.pc1(ETOPEND, face_key, l);
                }
            }
            self.faces_built[FTOP] = true;
        }
        self.faces[FTOP].clone()
    }

    /// `BottomFace()` (`cxx:487-525`).
    pub fn bottom_face(&mut self) -> Option<Face> {
        if !self.faces_built[FBOTTOM] {
            if !self.has_bottom() {
                return None;
            }
            let mp = self.meridian_value(self.v_min);
            let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
            let p = self.axes.location().translated_vec(&shift);
            let ax3 = GpAx3::from_point_dir_x(p, self.axes.direction(), self.axes.x_direction())
                .unwrap_or_default();
            let mut f = Self::make_planar_face(&ax3);
            // `myBuilder.ReverseFace(myFaces[FBOTTOM]);` (`cxx:502`).
            f.0.reverse();
            let face_key = GeometryRegistry::shape_key(&f.0);
            let w = self.bottom_wire()?;
            TopoBuilder::new().add(&mut f.0, &w.0);
            self.faces[FBOTTOM] = Some(f);

            let circ = GpCirc2d::new(GpAx22d::from_xdir(GpPnt2d::new(0.0, 0.0), Self::x_dir2d()), mp.x());
            self.pc1_circ(EBOTTOM, face_key, circ);
            if self.has_sides() {
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), Self::x_dir2d()));
                self.pc1(EBOTSTART, face_key, l);
                if let Ok(d) = GpDir2d::new(self.angle.cos(), self.angle.sin()) {
                    let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), d));
                    self.pc1(EBOTEND, face_key, l);
                }
            }
            self.faces_built[FBOTTOM] = true;
        }
        self.faces[FBOTTOM].clone()
    }

    /// `StartFace()` (`cxx:529-591`).
    pub fn start_face(&mut self) -> Option<Face> {
        if !self.faces_built[FSTART] {
            if !self.has_sides() {
                return None;
            }
            let loc = self.axes.location();
            let y_rev = self.axes.y_direction().reversed();
            let ax2 = GpAx2::new(loc, y_rev, *self.axes.x_direction()).ok()?;
            let mut f = Self::make_planar_face(&ax2.to_ax3());
            // `if (isHeightInverted() || (areHeightsEqual() && !MeridianClosed()))
            //    ReverseFace(myFaces[FSTART]);` (`cxx:547-550`).
            if self.is_height_inverted() || (self.are_heights_equal() && !self.meridian_closed()) {
                f.0.reverse();
            }
            let face_key = GeometryRegistry::shape_key(&f.0);
            if self.v_max_infinite() && self.v_min_infinite() {
                let w = self.axis_start_wire()?;
                TopoBuilder::new().add(&mut f.0, &w.0);
            }
            let w = self.start_wire()?;
            TopoBuilder::new().add(&mut f.0, &w.0);
            self.faces[FSTART] = Some(f);

            // `SetMeridianPCurve(myEdges[ESTART], myFaces[FSTART]);` (`cxx:559`).
            self.meridian_pcurve(ESTART, FSTART);

            if self.edges_built[EAXIS] && !self.are_heights_equal() {
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), Self::y_dir2d()));
                self.pc1(EAXIS, face_key, l);
            }
            // `aPCurveOffset = areHeightsEqual() ? Confusion*10 : 0`
            // (`cxx:569-570`).
            let off = if self.are_heights_equal() {
                CONFUSION * PCURVE_OFFSET_FACTOR
            } else {
                0.0
            };
            if self.edges_built[ETOPSTART] {
                let y = self.meridian_value(self.v_max).y() + off;
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, y), Self::x_dir2d()));
                self.pc1(ETOPSTART, face_key, l);
            }
            if self.edges_built[EBOTSTART] {
                let y = self.meridian_value(self.v_min).y() - off;
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, y), Self::x_dir2d()));
                self.pc1(EBOTSTART, face_key, l);
            }
            self.faces_built[FSTART] = true;
        }
        self.faces[FSTART].clone()
    }

    /// `EndFace()` (`cxx:595-657`).
    pub fn end_face(&mut self) -> Option<Face> {
        if !self.faces_built[FEND] {
            if !self.has_sides() {
                return None;
            }
            let loc = self.axes.location();
            let y_rev = self.axes.y_direction().reversed();
            let mut ax2 = GpAx2::new(loc, y_rev, *self.axes.x_direction()).ok()?;
            // `axes.Rotate(myAxes.Axis(), myAngle);` (`cxx:607`).
            ax2.rotate(self.axes.axis(), self.angle);
            let mut f = Self::make_planar_face(&ax2.to_ax3());
            // `if (!isHeightInverted() && (!areHeightsEqual() || MeridianClosed()))
            //    ReverseFace(myFaces[FEND]);` (`cxx:612-615`).
            if !self.is_height_inverted() && (!self.are_heights_equal() || self.meridian_closed()) {
                f.0.reverse();
            }
            let face_key = GeometryRegistry::shape_key(&f.0);
            if self.v_max_infinite() && self.v_min_infinite() {
                let w = self.axis_end_wire()?;
                TopoBuilder::new().add(&mut f.0, &w.0);
            }
            let w = self.end_wire()?;
            TopoBuilder::new().add(&mut f.0, &w.0);
            self.faces[FEND] = Some(f);

            self.meridian_pcurve(EEND, FEND);

            if self.edges_built[EAXIS] && !self.are_heights_equal() {
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, 0.0), Self::y_dir2d()));
                self.pc1(EAXIS, face_key, l);
            }
            let off = if self.are_heights_equal() {
                CONFUSION * PCURVE_OFFSET_FACTOR
            } else {
                0.0
            };
            if self.edges_built[ETOPEND] {
                let y = self.meridian_value(self.v_max).y() + off;
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, y), Self::x_dir2d()));
                self.pc1(ETOPEND, face_key, l);
            }
            if self.edges_built[EBOTEND] {
                let y = self.meridian_value(self.v_min).y() - off;
                let l = GpLin2d::new(GpAx2d::new(GpPnt2d::new(0.0, y), Self::x_dir2d()));
                self.pc1(EBOTEND, face_key, l);
            }
            self.faces_built[FEND] = true;
        }
        self.faces[FEND].clone()
    }

    /// `BRepPrim_Builder::MakeFace(F, P)` (`BRepPrim_Builder.cxx:58-61`).
    fn make_planar_face(ax3: &GpAx3) -> Face {
        let surface: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::new(*ax3)));
        TopoBuilder::new().make_face_with_tolerance(surface, &[], CONFUSION)
    }

    /// `myBuilder.SetPCurve(E, F, gp_Lin2d)` (`BRepPrim_Builder.cxx:94-97`).
    fn pc1(&self, idx: usize, face_key: usize, l: GpLin2d) {
        let Some(e) = self.edges[idx].as_ref() else {
            return;
        };
        let c2d: Arc<dyn Curve2d> = Arc::new(Geom2dLine::new(l.pos));
        GeometryRegistry::global().set_edge_pcurve(&e.0, face_key, c2d);
    }

    /// `myBuilder.SetPCurve(E, F, gp_Circ2d)` (`BRepPrim_Builder.cxx:123-126`).
    fn pc1_circ(&self, idx: usize, face_key: usize, c: GpCirc2d) {
        let Some(e) = self.edges[idx].as_ref() else {
            return;
        };
        let c2d: Arc<dyn Curve2d> = Arc::new(Geom2dCircle::new(c));
        GeometryRegistry::global().set_edge_pcurve(&e.0, face_key, c2d);
    }

    /// `myBuilder.SetPCurve(E, F, gp_Lin2d L1, gp_Lin2d L2)`
    /// (`BRepPrim_Builder.cxx:101-118`): the seam form, on `E.Oriented(FORWARD)`.
    fn pc2(&self, idx: usize, face_key: usize, l1: GpLin2d, l2: GpLin2d) {
        let Some(e) = self.edges[idx].as_ref() else {
            return;
        };
        let curves: Vec<Arc<dyn Curve2d>> = vec![
            Arc::new(Geom2dLine::new(l1.pos)),
            Arc::new(Geom2dLine::new(l2.pos)),
        ];
        GeometryRegistry::global().set_edge_pcurves(&e.0, face_key, curves);
    }

    /// `myBuilder.SetParameters(E, V, P1, P2)` (`BRepPrim_Builder.cxx:172-179`):
    /// `Range(E, P1, P2)`.
    fn set_edge_parameters(&self, idx: usize, p1: f64, p2: f64) {
        let Some(e) = self.edges[idx].as_ref() else {
            return;
        };
        GeometryRegistry::global().set_edge_range(&e.0, p1, p2);
    }

    /// `SetMeridianPCurve(myEdges[i], myFaces[j])` (`cxx:559`, `:624`).
    fn meridian_pcurve(&self, edge_idx: usize, face_idx: usize) {
        let (Some(e), Some(f)) = (self.edges[edge_idx].as_ref(), self.faces[face_idx].as_ref())
        else {
            return;
        };
        let meridian = self.meridian.clone();
        let axes = self.axes;
        meridian.set_meridian_pcurve(e, f, &axes);
    }
}
