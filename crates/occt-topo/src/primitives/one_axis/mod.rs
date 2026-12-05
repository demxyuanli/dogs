//! `BRepPrim_OneAxis` — the base algorithm of every revolution primitive.
//!
//! Source: `ModelingAlgorithms/TKPrim/BRepPrim/BRepPrim_OneAxis.cxx` (1550
//! lines) / `.hxx` (295 lines), OCCT 8.0.1.
//!
//! The revolution body is described by a coordinate system (`gp_Ax2`, Z is the
//! rotation axis), an `Angle` around that axis, and a `VMin`/`VMax` parameter
//! range on a *meridian* curve supplied by the concrete subclass. Every
//! sub-shape is built lazily and cached, exactly like `BRepPrim_GWedge`.
//!
//! | OCCT (`cxx`)                          | Rust                              |
//! |---------------------------------------|-----------------------------------|
//! | ctor (`:135-167`)                     | [`OneAxis::new`]                  |
//! | `SetMeridianOffset` (`:174`)          | [`OneAxis::set_meridian_offset`]  |
//! | `Axes`/`Angle`/`VMin`/`VMax` (`:184-227`) | [`OneAxis::axes`] … [`OneAxis::set_v_max`] |
//! | `MeridianOnAxis` (`:230`)             | [`OneAxis::meridian_on_axis`]     |
//! | `MeridianClosed` (`:236`)             | [`OneAxis::meridian_closed`]      |
//! | `VMaxInfinite`/`VMinInfinite` (`:252`,`:258`) | [`OneAxis::v_max_infinite`] / [`OneAxis::v_min_infinite`] |
//! | `isHeightInverted` (`:264`)           | [`OneAxis::is_height_inverted`]   |
//! | `areHeightsEqual` (`:280`)            | [`OneAxis::are_heights_equal`]    |
//! | `HasTop`/`HasBottom`/`HasSides` (`:292`,`:312`,`:332`) | [`OneAxis::has_top`] / [`OneAxis::has_bottom`] / [`OneAxis::has_sides`] |
//! | `Shell` (`:338`)                      | [`faces::shell`]                  |
//! | `LateralFace` … `EndFace` (`:367-657`) | [`faces`]                        |
//! | `LateralWire` … `AxisEndWire` (`:660-913`) | [`wires`]                    |
//! | `AxisEdge` … `BottomEdge` (`:920-1284`) | [`edges`]                        |
//! | `AxisTopVertex` … `BottomEndVertex` (`:1286-1537`) | [`vertices`]         |
//!
//! The four deferred hooks (`MakeEmptyLateralFace`,
//! `MakeEmptyMeridianEdge`, `SetMeridianPCurve`, `MeridianValue`,
//! `hxx:91-109`) are [`OneAxisMeridian`] in the port; the concrete
//! `BRepPrim_Revolution` is [`super::revolution`].
//!
//! # Deviations
//!
//! * The `BRepPrim_OneAxis_Check` guard of the four setters
//!   (`cxx:96-129`) throws `Standard_DomainError` when anything was built; the
//!   port's setters return `false` for that arm, the same convention
//!   [`crate::primitives::gwedge::GWedge::open`] uses.
//! * `BRepPrim_Builder::SetPCurve(E, F, L1, L2)` (`BRepPrim_Builder.cxx:101-119`)
//!   ends with `myBuilder.Continuity(E, F, F, GeomAbs_CN)`. `dogs` has no
//!   builder-side continuity write for an edge pcurve, so that call is
//!   **UNPORTED**; it only records the C2 continuity flag, which no geometric
//!   query in this crate reads back.
//! * `myMeridianOffset` is written by `SetMeridianOffset` (`hxx:72`) and read by
//!   the meridian-edge parameters and the lateral pcurves; the port keeps it in
//!   the same field.

mod edges;
mod faces;
mod vertices;
mod wires;

use std::sync::Arc;

use occt_core::gp::{GpAx2, GpDir2d, GpPnt2d};
use occt_core::precision::{Precision, ANGULAR, CONFUSION};

use crate::shape::{Edge, Face, Shell, Vertex, Wire};

/// `VertexIndex` (`cxx:41-51`).
pub(crate) const VAXISTOP: usize = 0;
pub(crate) const VAXISBOT: usize = 1;
pub(crate) const VTOPSTART: usize = 2;
pub(crate) const VTOPEND: usize = 3;
pub(crate) const VBOTSTART: usize = 4;
pub(crate) const VBOTEND: usize = 5;
pub(crate) const NBVERTICES: usize = 6;

/// `EdgeIndex` (`cxx:54-66`).
pub(crate) const EAXIS: usize = 0;
pub(crate) const ESTART: usize = 1;
pub(crate) const EEND: usize = 2;
pub(crate) const ETOPSTART: usize = 3;
pub(crate) const ETOPEND: usize = 4;
pub(crate) const EBOTSTART: usize = 5;
pub(crate) const EBOTEND: usize = 6;
pub(crate) const ETOP: usize = 7;
pub(crate) const EBOTTOM: usize = 8;
pub(crate) const NBEDGES: usize = 9;

/// `WireIndex` (`cxx:69-81`). Index 4 is skipped in OCCT.
pub(crate) const WLATERAL: usize = 0;
pub(crate) const WLATERALSTART: usize = 0;
pub(crate) const WLATERALEND: usize = 1;
pub(crate) const WTOP: usize = 2;
pub(crate) const WBOTTOM: usize = 3;
pub(crate) const WSTART: usize = 5;
pub(crate) const WAXISSTART: usize = 6;
pub(crate) const WEND: usize = 7;
pub(crate) const WAXISEND: usize = 8;
pub(crate) const NBWIRES: usize = 9;

/// `FaceIndex` (`cxx:85-92`).
pub(crate) const FLATERAL: usize = 0;
pub(crate) const FTOP: usize = 1;
pub(crate) const FBOTTOM: usize = 2;
pub(crate) const FSTART: usize = 3;
pub(crate) const FEND: usize = 4;
pub(crate) const NBFACES: usize = 5;

/// `THE_PCURVE_OFFSET_FACTOR` (`cxx:37`).
pub(crate) const PCURVE_OFFSET_FACTOR: f64 = 10.0;

/// The deferred hooks of `BRepPrim_OneAxis` (`hxx:91-109`).
pub trait OneAxisMeridian {
    /// `MakeEmptyLateralFace()` (`hxx:96`).
    fn make_empty_lateral_face(&self, axes: &GpAx2) -> Face;
    /// `MakeEmptyMeridianEdge(Ang)` (`hxx:102`).
    fn make_empty_meridian_edge(&self, axes: &GpAx2, ang: f64) -> Edge;
    /// `SetMeridianPCurve(E, F)` (`hxx:107`).
    fn set_meridian_pcurve(&self, edge: &Edge, face: &Face, axes: &GpAx2);
    /// `MeridianValue(V)` (`hxx:109`).
    fn meridian_value(&self, v: f64) -> GpPnt2d;
}

/// `BRepPrim_OneAxis` (`hxx:62-293`).
#[derive(Clone)]
pub struct OneAxis {
    /// `myBuilder` (`hxx:267`) — the port uses `TopoBuilder` directly.
    pub(crate) meridian: Arc<dyn OneAxisMeridian>,
    /// `myAxes` (`hxx:281`).
    pub(crate) axes: GpAx2,
    /// `myAngle` (`hxx:282`).
    pub(crate) angle: f64,
    /// `myVMin` (`hxx:283`).
    pub(crate) v_min: f64,
    /// `myVMax` (`hxx:284`).
    pub(crate) v_max: f64,
    /// `myMeridianOffset` (`hxx:285`).
    pub(crate) meridian_offset: f64,
    /// `myShell` (`hxx:286`).
    pub(crate) shell: Option<Shell>,
    /// `ShellBuilt` (`hxx:287`).
    pub(crate) shell_built: bool,
    /// `myVertices[6]` (`hxx:288`).
    pub(crate) vertices: [Option<Vertex>; NBVERTICES],
    /// `VerticesBuilt[6]` (`hxx:289`).
    pub(crate) vertices_built: [bool; NBVERTICES],
    /// `myEdges[9]` (`hxx:290`).
    pub(crate) edges: [Option<Edge>; NBEDGES],
    /// `EdgesBuilt[9]` (`hxx:291`).
    pub(crate) edges_built: [bool; NBEDGES],
    /// `myWires[9]` (`hxx:292`).
    pub(crate) wires: [Option<Wire>; NBWIRES],
    /// `WiresBuilt[9]` (`hxx:293`).
    pub(crate) wires_built: [bool; NBWIRES],
    /// `myFaces[5]` (`hxx:294`).
    pub(crate) faces: [Option<Face>; NBFACES],
    /// `FacesBuilt[5]` (`hxx:295`).
    pub(crate) faces_built: [bool; NBFACES],
}

impl std::fmt::Debug for OneAxis {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OneAxis")
            .field("axes", &self.axes)
            .field("angle", &self.angle)
            .field("v_min", &self.v_min)
            .field("v_max", &self.v_max)
            .field("meridian_offset", &self.meridian_offset)
            .field("shell_built", &self.shell_built)
            .finish_non_exhaustive()
    }
}

impl OneAxis {
    /// `BRepPrim_OneAxis(B, A, VMin, VMax)` (`cxx:135-167`): `myAngle = 2*PI`,
    /// `myMeridianOffset = 0`, every built flag clear.
    pub(crate) fn new(meridian: Arc<dyn OneAxisMeridian>, axes: GpAx2, v_min: f64, v_max: f64) -> Self {
        Self {
            meridian,
            axes,
            angle: 2.0 * std::f64::consts::PI,
            v_min,
            v_max,
            meridian_offset: 0.0,
            shell: None,
            shell_built: false,
            vertices: Default::default(),
            vertices_built: [false; NBVERTICES],
            edges: Default::default(),
            edges_built: [false; NBEDGES],
            wires: Default::default(),
            wires_built: [false; NBWIRES],
            faces: Default::default(),
            faces_built: [false; NBFACES],
        }
    }

    /// `BRepPrim_OneAxis_Check` (`cxx:96-129`): `true` when the setter must be
    /// refused because a sub-shape was already built.
    fn check(&self) -> bool {
        self.vertices_built.iter().any(|&b| b)
            || self.edges_built.iter().any(|&b| b)
            || self.wires_built.iter().any(|&b| b)
            || self.faces_built.iter().any(|&b| b)
    }

    /// `SetMeridianOffset(O)` (`cxx:174-177`).
    pub fn set_meridian_offset(&mut self, o: f64) {
        self.meridian_offset = o;
    }

    /// `Axes()` (`cxx:186-189`).
    pub fn axes(&self) -> &GpAx2 {
        &self.axes
    }

    /// `Axes(A)` (`cxx:191-195`). `false` is the `Standard_DomainError` arm.
    pub fn set_axes(&mut self, a: GpAx2) -> bool {
        if self.check() {
            return false;
        }
        self.axes = a;
        true
    }

    /// `Angle()` (`cxx:197-200`).
    pub fn angle(&self) -> f64 {
        self.angle
    }

    /// `Angle(A)` (`cxx:202-206`). `false` is the `Standard_DomainError` arm.
    pub fn set_angle(&mut self, a: f64) -> bool {
        if self.check() {
            return false;
        }
        self.angle = a;
        true
    }

    /// `VMin()` (`cxx:208-211`).
    pub fn v_min(&self) -> f64 {
        self.v_min
    }

    /// `VMin(V)` (`cxx:213-217`). `false` is the `Standard_DomainError` arm.
    pub fn set_v_min(&mut self, v: f64) -> bool {
        if self.check() {
            return false;
        }
        self.v_min = v;
        true
    }

    /// `VMax()` (`cxx:219-222`).
    pub fn v_max(&self) -> f64 {
        self.v_max
    }

    /// `VMax(V)` (`cxx:224-228`). `false` is the `Standard_DomainError` arm.
    pub fn set_v_max(&mut self, v: f64) -> bool {
        if self.check() {
            return false;
        }
        self.v_max = v;
        true
    }

    /// `MeridianOnAxis(V)` (`cxx:230-233`):
    /// `abs(MeridianValue(V).X()) < Precision::Confusion()`.
    pub fn meridian_on_axis(&self, v: f64) -> bool {
        self.meridian.meridian_value(v).x().abs() < CONFUSION
    }

    /// `MeridianClosed()` (`cxx:236-248`).
    pub fn meridian_closed(&self) -> bool {
        if self.v_max_infinite() || self.v_min_infinite() {
            return false;
        }
        self.meridian
            .meridian_value(self.v_min)
            .is_equal(&self.meridian.meridian_value(self.v_max), CONFUSION)
    }

    /// `VMaxInfinite()` (`cxx:252-255`).
    pub fn v_max_infinite(&self) -> bool {
        Precision::is_positive_infinite(self.v_max)
    }

    /// `VMinInfinite()` (`cxx:258-261`).
    pub fn v_min_infinite(&self) -> bool {
        Precision::is_negative_infinite(self.v_min)
    }

    /// `isHeightInverted()` (`cxx:264-277`): `yMax < yMin - Confusion`.
    pub fn is_height_inverted(&self) -> bool {
        if self.v_max_infinite() || self.v_min_infinite() {
            return false;
        }
        let y_max = self.meridian.meridian_value(self.v_max).y();
        let y_min = self.meridian.meridian_value(self.v_min).y();
        y_max < y_min - CONFUSION
    }

    /// `areHeightsEqual()` (`cxx:280-289`): `abs(yMax - yMin) < Confusion`.
    pub fn are_heights_equal(&self) -> bool {
        if self.v_max_infinite() || self.v_min_infinite() {
            return false;
        }
        let y_max = self.meridian.meridian_value(self.v_max).y();
        let y_min = self.meridian.meridian_value(self.v_min).y();
        (y_max - y_min).abs() < CONFUSION
    }

    /// `HasTop()` (`cxx:292-305`).
    pub fn has_top(&self) -> bool {
        if self.v_max_infinite() || self.meridian_closed() {
            return false;
        }
        !self.meridian_on_axis(self.v_max)
    }

    /// `HasBottom()` (`cxx:312-327`).
    pub fn has_bottom(&self) -> bool {
        if self.v_min_infinite() || self.meridian_closed() {
            return false;
        }
        !self.meridian_on_axis(self.v_min)
    }

    /// `HasSides()` (`cxx:332-335`): `2*PI - myAngle > Precision::Angular()`.
    pub fn has_sides(&self) -> bool {
        2.0 * std::f64::consts::PI - self.angle > ANGULAR
    }

    /// `MeridianValue(V)` of the concrete subclass (`hxx:109`).
    pub fn meridian_value(&self, v: f64) -> GpPnt2d {
        self.meridian.meridian_value(v)
    }

    /// `gp_Ax2d(gp_Pnt2d(0, 0), gp_Dir2d(gp_Dir2d::D::X))` of the two ring
    /// pcurves (`cxx:465-468`, `:504-509`).
    pub(crate) fn x_dir2d() -> GpDir2d {
        GpDir2d::new(1.0, 0.0).expect("X direction 2d")
    }

    /// `gp_Dir2d(gp_Dir2d::D::Y)`.
    pub(crate) fn y_dir2d() -> GpDir2d {
        GpDir2d::new(0.0, 1.0).expect("Y direction 2d")
    }
}
