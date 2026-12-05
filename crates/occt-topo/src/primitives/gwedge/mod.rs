//! `BRepPrim_GWedge` — the generalized wedge primitive.
//!
//! Source: `ModelingAlgorithms/TKPrim/BRepPrim/BRepPrim_GWedge.cxx` (1137
//! lines) and `.hxx` (241 lines), OCCT 8.0.1.
//!
//! A wedge is defined by an axis system plus the coordinates of its two
//! rectangular faces parallel to the ZX plane (the `YMin` and `YMax` faces):
//! `XMin/XMax/ZMin/ZMax` for the `YMin` face, `X2Min/X2Max/Z2Min/Z2Max` for the
//! `YMax` face. A box has `Z2Min == ZMin`, `Z2Max == ZMax`, `X2Min == XMin`,
//! `X2Max == XMax`; a STEP right angular wedge has `X2Min == X2Max == ltx`.
//!
//! The class is lazy: every sub-shape is built on first request and cached in
//! `myVertices[8]` / `myEdges[12]` / `myWires[6]` / `myFaces[6]` with a
//! matching `*Built` flag. A direction can be opened (`Open`), which makes the
//! face, its wire, its edges and its vertices nonexistent.
//!
//! | OCCT method (`cxx`)             | Rust method                          |
//! |---------------------------------|--------------------------------------|
//! | constructors (`:154-267`)       | [`GWedge::default`] / [`GWedge::new_box`] / [`GWedge::new_right_angular`] / [`GWedge::with_all`] |
//! | `Axes` / `Get*` (`:277-327`)    | [`GWedge::axes`] / [`GWedge::x_min`] … |
//! | `Open` / `Close` (`:331-344`)   | [`GWedge::open`] / [`GWedge::close`] |
//! | `IsInfinite` (`:353`)           | [`GWedge::is_infinite`]              |
//! | `HasFace` (`:406`)              | [`GWedge::has_face`]                 |
//! | `Plane` (`:418`)                | [`GWedge::plane`]                    |
//! | `HasWire` (`:625`)              | [`GWedge::has_wire`]                 |
//! | `HasEdge` (`:742`)              | [`GWedge::has_edge`]                 |
//! | `Line` (`:758`)                 | [`GWedge::line`]                     |
//! | `HasVertex` (`:993`)            | [`GWedge::has_vertex`]               |
//! | `Point` (`:1003`)               | [`GWedge::point`]                    |
//! | `IsDegeneratedShape` (`:1136`)  | [`GWedge::is_degenerated_shape`]     |
//!
//! The sub-shape builders (`Vertex`, `Edge`, `Wire`, `Face`, `Shell`) live in
//! [`build`](super::build); the index tables in
//! [`direction`](super::direction).
//!
//! # Deviations
//!
//! * `myBuilder` (`BRepPrim_Builder`) is a thin wrapper over `BRep_Builder`.
//!   The port calls [`TopoBuilder`] + [`GeometryRegistry`] directly with the
//!   same arguments `BRepPrim_Builder.cxx` passes (tolerance
//!   `Precision::Confusion()`, `Closed(true)` on a new shell).
//! * `BRepPrim_Wedge_NumDir2` / `NumDir3` `throw Standard_DomainError` for
//!   directions of the same axis; the port returns `None` and the callers map it
//!   to the same refusal.
//! * `gp_Dir(vec)` for a zero vector throws in OCCT; the port's
//!   `GpDir::from_vec` returns `Err`, which is surfaced as the same refusal.
//!   The zero vector only arises for a degenerate `Line`, which `HasEdge`
//!   already excludes.
//! * `Line`'s `D = gp_Vec(...)` arms (`cxx:853-885`) assign a `gp_Vec` to a
//!   `gp_Dir`, which normalizes it; the port goes through `GpDir::from_vec`,
//!   which normalizes the same way.

mod build;
mod direction;

pub use direction::{num_dir1, num_dir2, num_dir3, Direction};

use direction::{wedge_check, WedgeInit, NBEDGES, NBFACES, NBVERTICES};
use occt_core::gp::{GpAx1, GpAx2, GpAx3, GpDir, GpLin, GpPln, GpPnt, GpVec};
use occt_core::precision::CONFUSION;

use crate::shape::{Edge, Face, Shell, Vertex, Wire};

/// `BRepPrim_GWedge` (`BRepPrim_GWedge.hxx:57-239`).
#[derive(Debug, Clone)]
pub struct GWedge {
    /// `myAxes` (`hxx:218`).
    axes: GpAx2,
    /// `XMin` (`hxx:219`).
    x_min: f64,
    /// `XMax` (`hxx:220`).
    x_max: f64,
    /// `YMin` (`hxx:221`).
    y_min: f64,
    /// `YMax` (`hxx:222`).
    y_max: f64,
    /// `ZMin` (`hxx:223`).
    z_min: f64,
    /// `ZMax` (`hxx:224`).
    z_max: f64,
    /// `Z2Min` (`hxx:225`).
    z2_min: f64,
    /// `Z2Max` (`hxx:226`).
    z2_max: f64,
    /// `X2Min` (`hxx:227`).
    x2_min: f64,
    /// `X2Max` (`hxx:228`).
    x2_max: f64,
    /// `myShell` (`hxx:229`).
    shell: Option<Shell>,
    /// `ShellBuilt` (`hxx:230`).
    shell_built: bool,
    /// `myVertices[8]` (`hxx:231`).
    vertices: [Option<Vertex>; NBVERTICES],
    /// `VerticesBuilt[8]` (`hxx:232`).
    vertices_built: [bool; NBVERTICES],
    /// `myEdges[12]` (`hxx:233`).
    edges: [Option<Edge>; NBEDGES],
    /// `EdgesBuilt[12]` (`hxx:234`).
    edges_built: [bool; NBEDGES],
    /// `myWires[6]` (`hxx:235`).
    wires: [Option<Wire>; NBFACES],
    /// `WiresBuilt[6]` (`hxx:236`).
    wires_built: [bool; NBFACES],
    /// `myFaces[6]` (`hxx:237`).
    faces: [Option<Face>; NBFACES],
    /// `FacesBuilt[6]` (`hxx:238`).
    faces_built: [bool; NBFACES],
    /// `myInfinite[6]` (`hxx:239`).
    infinite: [bool; NBFACES],
}

impl Default for GWedge {
    /// Default constructor (`BRepPrim_GWedge.cxx:154-171`): every coordinate 0,
    /// every direction closed, nothing built.
    fn default() -> Self {
        Self::with_all(GpAx2::default(), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    }
}

impl GWedge {
    /// `BRepPrim_GWedge(B, Axes, dx, dy, dz)` (`BRepPrim_GWedge.cxx:175-199`):
    /// `XMin = YMin = ZMin = Z2Min = X2Min = 0`, `XMax = dx`, `YMax = dy`,
    /// `ZMax = Z2Max = dz`, `X2Max = dx` — a box.
    pub fn new_box(axes: GpAx2, dx: f64, dy: f64, dz: f64) -> Self {
        Self::with_all(axes, 0.0, 0.0, 0.0, 0.0, 0.0, dx, dy, dz, dz, dx)
    }

    /// `BRepPrim_GWedge(B, Axes, dx, dy, dz, ltx)`
    /// (`BRepPrim_GWedge.cxx:203-231`): the box coordinates with
    /// `X2Max = ltx` — a STEP right angular wedge.
    pub fn new_right_angular(axes: GpAx2, dx: f64, dy: f64, dz: f64, ltx: f64) -> Self {
        Self::with_all(axes, 0.0, 0.0, 0.0, 0.0, 0.0, dx, dy, dz, dz, ltx)
    }

    /// `BRepPrim_GWedge(B, Axes, xmin, ymin, zmin, z2min, x2min, xmax, ymax,
    /// zmax, z2max, x2max)` (`BRepPrim_GWedge.cxx:235-267`): all fields set.
    #[allow(clippy::too_many_arguments)]
    pub fn with_all(
        axes: GpAx2,
        xmin: f64,
        ymin: f64,
        zmin: f64,
        z2min: f64,
        x2min: f64,
        xmax: f64,
        ymax: f64,
        zmax: f64,
        z2max: f64,
        x2max: f64,
    ) -> Self {
        let init = WedgeInit::new();
        Self {
            axes,
            x_min: xmin,
            x_max: xmax,
            y_min: ymin,
            y_max: ymax,
            z_min: zmin,
            z_max: zmax,
            z2_min: z2min,
            z2_max: z2max,
            x2_min: x2min,
            x2_max: x2max,
            shell: None,
            shell_built: init.shell_built,
            vertices: Default::default(),
            vertices_built: init.vertices_built,
            edges: Default::default(),
            edges_built: init.edges_built,
            wires: Default::default(),
            wires_built: init.wires_built,
            faces: Default::default(),
            faces_built: init.faces_built,
            infinite: [false; NBFACES],
        }
    }

    /// `Axes()` (`cxx:277-280`).
    pub fn axes(&self) -> &GpAx2 {
        &self.axes
    }

    /// `GetXMin()` (`cxx:282-285`).
    pub fn x_min(&self) -> f64 {
        self.x_min
    }
    /// `GetYMin()` (`cxx:287-290`).
    pub fn y_min(&self) -> f64 {
        self.y_min
    }
    /// `GetZMin()` (`cxx:292-295`).
    pub fn z_min(&self) -> f64 {
        self.z_min
    }
    /// `GetZ2Min()` (`cxx:297-300`).
    pub fn z2_min(&self) -> f64 {
        self.z2_min
    }
    /// `GetX2Min()` (`cxx:302-305`).
    pub fn x2_min(&self) -> f64 {
        self.x2_min
    }
    /// `GetXMax()` (`cxx:307-310`).
    pub fn x_max(&self) -> f64 {
        self.x_max
    }
    /// `GetYMax()` (`cxx:312-315`).
    pub fn y_max(&self) -> f64 {
        self.y_max
    }
    /// `GetZMax()` (`cxx:317-320`).
    pub fn z_max(&self) -> f64 {
        self.z_max
    }
    /// `GetZ2Max()` (`cxx:322-325`).
    pub fn z2_max(&self) -> f64 {
        self.z2_max
    }
    /// `GetX2Max()` (`cxx:327-330`).
    pub fn x2_max(&self) -> f64 {
        self.x2_max
    }

    /// `Open(d1)` (`cxx:331-335`) — opens the wedge in the `d1` direction.
    /// Returns `false` (the `Standard_DomainError` of `BRepPrim_Wedge_Check`)
    /// when something was already built.
    pub fn open(&mut self, d1: Direction) -> bool {
        if wedge_check(
            &self.vertices_built,
            &self.edges_built,
            &self.wires_built,
            &self.faces_built,
        ) {
            return false;
        }
        self.infinite[num_dir1(d1)] = true;
        true
    }

    /// `Close(d1)` (`cxx:338-344`) — closes the wedge in the `d1` direction.
    pub fn close(&mut self, d1: Direction) -> bool {
        if wedge_check(
            &self.vertices_built,
            &self.edges_built,
            &self.wires_built,
            &self.faces_built,
        ) {
            return false;
        }
        self.infinite[num_dir1(d1)] = false;
        true
    }

    /// `IsInfinite(d1)` (`cxx:353-356`).
    pub fn is_infinite(&self, d1: Direction) -> bool {
        self.infinite[num_dir1(d1)]
    }

    /// `HasFace(d1)` (`cxx:406-413`).
    pub fn has_face(&self, d1: Direction) -> bool {
        let mut state = !self.infinite[num_dir1(d1)];
        if d1 == Direction::YMax {
            state = state && (self.z2_max != self.z2_min) && (self.x2_max != self.x2_min);
        }
        state
    }

    /// `HasWire(d1)` (`cxx:625-666`).
    pub fn has_wire(&self, d1: Direction) -> bool {
        let i = num_dir1(d1);
        if self.infinite[i] {
            return false;
        }
        let (dd1, dd2, dd3, dd4) = Self::wire_dirs(i);
        self.has_edge(d1, dd1)
            || self.has_edge(d1, dd2)
            || self.has_edge(d1, dd3)
            || self.has_edge(d1, dd4)
    }

    /// The four neighbour directions of the face in direction index `i`, used
    /// by `HasWire` (`cxx:633-660`) and `Wire` (`cxx:681-710`). Every `i / 2`
    /// case overwrites all four.
    pub(super) fn wire_dirs(i: usize) -> (Direction, Direction, Direction, Direction) {
        match i / 2 {
            // `case 0:` XMin XMax (`cxx:638-643`).
            0 => (Direction::ZMin, Direction::YMax, Direction::ZMax, Direction::YMin),
            // `case 1:` YMin YMax (`cxx:645-650`).
            1 => (Direction::XMin, Direction::ZMax, Direction::XMax, Direction::ZMin),
            // `case 2:` ZMin ZMax (`cxx:652-657`).
            _ => (Direction::YMin, Direction::XMax, Direction::YMax, Direction::XMin),
        }
    }

    /// `HasEdge(d1, d2)` (`cxx:742-753`).
    pub fn has_edge(&self, d1: Direction, d2: Direction) -> bool {
        let mut state = !(self.infinite[num_dir1(d1)] || self.infinite[num_dir1(d2)]);
        let Some(i) = num_dir2(d1, d2) else {
            return false;
        };
        if i == 6 || i == 7 {
            state = state && (self.x2_max != self.x2_min);
        } else if i == 1 || i == 3 {
            state = state && (self.z2_max != self.z2_min);
        }
        state
    }

    /// `HasVertex(d1, d2, d3)` (`cxx:993-998`).
    pub fn has_vertex(&self, d1: Direction, d2: Direction, d3: Direction) -> bool {
        !(self.infinite[num_dir1(d1)]
            || self.infinite[num_dir1(d2)]
            || self.infinite[num_dir1(d3)])
    }

    /// `IsDegeneratedShape()` (`cxx:1136-1139`).
    pub fn is_degenerated_shape(&self) -> bool {
        (self.x_max - self.x_min <= CONFUSION)
            || (self.y_max - self.y_min <= CONFUSION)
            || (self.z_max - self.z_min <= CONFUSION)
            || (self.z2_max - self.z2_min < 0.0)
            || (self.x2_max - self.x2_min < 0.0)
    }

    /// `Point(d1, d2, d3)` (`cxx:1003-1071`). `None` is the
    /// `Standard_DomainError` arm for a nonexistent vertex.
    pub fn point(&self, d1: Direction, d2: Direction, d3: Direction) -> Option<GpPnt> {
        if !self.has_vertex(d1, d2, d3) {
            return None;
        }
        let i = num_dir3(d1, d2, d3)?;
        let (x, y, z) = match i {
            // `case 0:` (`cxx:1017-1021`).
            0 => (self.x_min, self.y_min, self.z_min),
            // `case 1:` (`cxx:1023-1027`).
            1 => (self.x_min, self.y_min, self.z_max),
            // `case 2:` (`cxx:1029-1033`).
            2 => (self.x2_min, self.y_max, self.z2_min),
            // `case 3:` (`cxx:1035-1039`).
            3 => (self.x2_min, self.y_max, self.z2_max),
            // `case 4:` (`cxx:1041-1045`).
            4 => (self.x_max, self.y_min, self.z_min),
            // `case 5:` (`cxx:1047-1051`).
            5 => (self.x_max, self.y_min, self.z_max),
            // `case 6:` (`cxx:1053-1057`).
            6 => (self.x2_max, self.y_max, self.z2_min),
            // `case 7:` (`cxx:1059-1063`).
            _ => (self.x2_max, self.y_max, self.z2_max),
        };
        Some(self.locate(x, y, z))
    }

    /// `gp_Pnt P = myAxes.Location(); P.Translate(X * VX); P.Translate(Y * VY);
    /// P.Translate(Z * VZ);` — the tail shared by `Point` (`cxx:1065-1070`),
    /// `Line` (`cxx:891-893`) and `Plane` (`cxx:505-510`).
    pub(super) fn locate(&self, x: f64, y: f64, z: f64) -> GpPnt {
        let mut p = self.axes.location();
        p.translate_vec(&GpVec::from_xyz(self.axes.x_direction().xyz()).multiplied_scalar(x));
        p.translate_vec(&GpVec::from_xyz(self.axes.y_direction().xyz()).multiplied_scalar(y));
        p.translate_vec(&GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(z));
        p
    }

    /// `Line(d1, d2)` (`cxx:758-894`). `None` is the `Standard_DomainError`
    /// arm for a nonexistent edge.
    pub fn line(&self, d1: Direction, d2: Direction) -> Option<GpLin> {
        if !self.has_edge(d1, d2) {
            return None;
        }
        let i = num_dir2(d1, d2)?;

        // `gp_Vec VX = myAxes.XDirection(); VY; VZ;` (`cxx:770-772`).
        let vx = GpVec::from_xyz(self.axes.x_direction().xyz());
        let vy = GpVec::from_xyz(self.axes.y_direction().xyz());
        let vz = GpVec::from_xyz(self.axes.direction().xyz());

        // `switch (i / 4) { case 0: D = myAxes.Direction(); case 1: D =
        // myAxes.XDirection(); case 2: D = myAxes.YDirection(); }`
        // (`cxx:775-787`).
        let mut d = match i / 4 {
            0 => self.axes.direction(),
            1 => *self.axes.x_direction(),
            _ => *self.axes.y_direction(),
        };

        let (x, y, z) = match i {
            // `case 0:` XMin YMin (`cxx:792-797`).
            0 => (self.x_min, self.y_min, self.z_min),
            // `case 1:` XMin YMax (`cxx:799-804`).
            1 => (self.x2_min, self.y_max, self.z2_min),
            // `case 2:` XMax YMin (`cxx:806-811`).
            2 => (self.x_max, self.y_min, self.z_min),
            // `case 3:` XMax YMax (`cxx:813-818`).
            3 => (self.x2_max, self.y_max, self.z2_min),
            // `case 4:` YMin ZMin (`cxx:820-825`).
            4 => (self.x_min, self.y_min, self.z_min),
            // `case 5:` YMin ZMax (`cxx:827-832`).
            5 => (self.x_min, self.y_min, self.z_max),
            // `case 6:` YMax ZMin (`cxx:834-839`).
            6 => (self.x2_min, self.y_max, self.z2_min),
            // `case 7:` YMax ZMax (`cxx:841-846`).
            7 => (self.x2_min, self.y_max, self.z2_max),
            // `case 8:` ZMin XMin (`cxx:848-856`).
            8 => {
                let v = Self::slanted(
                    &vx,
                    &vy,
                    &vz,
                    self.x2_min - self.x_min,
                    self.y_max - self.y_min,
                    self.z2_min - self.z_min,
                    (self.x_min != self.x2_min) || (self.z_min != self.z2_min),
                );
                if let Some(dir) = v {
                    d = dir;
                }
                (self.x_min, self.y_min, self.z_min)
            }
            // `case 9:` ZMax XMin (`cxx:858-866`).
            9 => {
                let v = Self::slanted(
                    &vx,
                    &vy,
                    &vz,
                    self.x2_min - self.x_min,
                    self.y_max - self.y_min,
                    self.z2_max - self.z_max,
                    (self.x_min != self.x2_min) || (self.z_max != self.z2_max),
                );
                if let Some(dir) = v {
                    d = dir;
                }
                (self.x_min, self.y_min, self.z_max)
            }
            // `case 10:` ZMin XMax (`cxx:868-876`).
            10 => {
                let v = Self::slanted(
                    &vx,
                    &vy,
                    &vz,
                    self.x2_max - self.x_max,
                    self.y_max - self.y_min,
                    self.z2_min - self.z_min,
                    (self.x_max != self.x2_max) || (self.z_min != self.z2_min),
                );
                if let Some(dir) = v {
                    d = dir;
                }
                (self.x_max, self.y_min, self.z_min)
            }
            // `case 11:` ZMax XMax (`cxx:878-886`).
            _ => {
                let v = Self::slanted(
                    &vx,
                    &vy,
                    &vz,
                    self.x2_max - self.x_max,
                    self.y_max - self.y_min,
                    self.z2_max - self.z_max,
                    (self.x_max != self.x2_max) || (self.z_max != self.z2_max),
                );
                if let Some(dir) = v {
                    d = dir;
                }
                (self.x_max, self.y_min, self.z_max)
            }
        };

        // `return gp_Lin(gp_Ax1(P, D));` (`cxx:893`).
        Some(GpLin::new(GpAx1::new(self.locate(x, y, z), d)))
    }

    /// `D = gp_Vec(a * VX + b * VY + c * VZ)` guarded by `cond` — the four
    /// slanted-edge arms of `Line` (`cxx:853-885`). `gp_Vec` assigned to a
    /// `gp_Dir` normalizes it.
    fn slanted(
        vx: &GpVec,
        vy: &GpVec,
        vz: &GpVec,
        a: f64,
        b: f64,
        c: f64,
        cond: bool,
    ) -> Option<GpDir> {
        if !cond {
            return None;
        }
        let v = vx
            .multiplied_scalar(a)
            .added(&vy.multiplied_scalar(b))
            .added(&vz.multiplied_scalar(c));
        GpDir::from_vec(&v).ok()
    }

    /// `Plane(d1)` (`cxx:418-511`).
    pub fn plane(&self, d1: Direction) -> GpPln {
        let i = num_dir1(d1);

        // `gp_Vec VX = myAxes.XDirection(); VY; VZ;` (`cxx:423-425`).
        let vx = GpVec::from_xyz(self.axes.x_direction().xyz());
        let vy = GpVec::from_xyz(self.axes.y_direction().xyz());
        let vz = GpVec::from_xyz(self.axes.direction().xyz());

        // `switch (i / 2) { case 0: D = myAxes.XDirection(); case 1: D =
        // myAxes.YDirection(); case 2: D = myAxes.Direction(); }`
        // (`cxx:427-442`).
        let mut d = match i / 2 {
            0 => *self.axes.x_direction(),
            1 => *self.axes.y_direction(),
            _ => self.axes.direction(),
        };

        let (x, y, z) = match i {
            // `case 0:` XMin (`cxx:446-456`).
            0 => {
                if self.x2_min != self.x_min {
                    let v = vx
                        .multiplied_scalar(self.y_max - self.y_min)
                        .added(&vy.multiplied_scalar(self.x_min - self.x2_min));
                    if let Ok(dir) = GpDir::from_vec(&v) {
                        d = dir;
                    }
                }
                (self.x_min, self.y_min, self.z_min)
            }
            // `case 1:` XMax (`cxx:458-468`).
            1 => {
                if self.x2_max != self.x_max {
                    let v = vx
                        .multiplied_scalar(self.y_max - self.y_min)
                        .added(&vy.multiplied_scalar(self.x_max - self.x2_max));
                    if let Ok(dir) = GpDir::from_vec(&v) {
                        d = dir;
                    }
                }
                (self.x_max, self.y_min, self.z_min)
            }
            // `case 2:` YMin (`cxx:470-475`).
            2 => (self.x_min, self.y_min, self.z_min),
            // `case 3:` YMax (`cxx:477-482`).
            3 => (self.x_min, self.y_max, self.z_min),
            // `case 4:` ZMin (`cxx:484-494`).
            4 => {
                if self.z2_min != self.z_min {
                    let v = vz
                        .multiplied_scalar(self.y_max - self.y_min)
                        .added(&vy.multiplied_scalar(self.z_min - self.z2_min));
                    if let Ok(dir) = GpDir::from_vec(&v) {
                        d = dir;
                    }
                }
                (self.x_min, self.y_min, self.z_min)
            }
            // `case 5:` ZMax (`cxx:496-506`).
            _ => {
                if self.z2_max != self.z_max {
                    let v = vz
                        .multiplied_scalar(self.y_max - self.y_min)
                        .added(&vy.multiplied_scalar(self.z_max - self.z2_max));
                    if let Ok(dir) = GpDir::from_vec(&v) {
                        d = dir;
                    }
                }
                (self.x_min, self.y_min, self.z_max)
            }
        };

        // `gp_Pln plane(P, D); return plane;` (`cxx:510-511`) — the
        // `gp_Pln(gp_Pnt, gp_Dir)` constructor, whose X axis comes from the
        // branch table of `gp_Pln.cxx:35-83`, not from an arbitrary
        // perpendicular direction. It is load-bearing: `Face` reads
        // `P.XAxis().Direction()` / `P.YAxis().Direction()` (`cxx:568-569`) to
        // build every pcurve of the face.
        GpPln::new(GpAx3::from_point_dir(self.locate(x, y, z), d).unwrap_or_default())
    }
}
