//! `BRepPrim_Revolution` and `BRepPrimAPI_MakeRevolution`.
//!
//! Source:
//! * `BRepPrim/BRepPrim_Revolution.cxx` (94 lines) / `.hxx` (81 lines)
//! * `BRepPrimAPI/BRepPrimAPI_MakeRevolution.cxx` (153 lines) / `.hxx` (135 lines)
//! * `BRepPrimAPI/BRepPrimAPI_MakeOneAxis.cxx` (73 lines) for [`MakeOneAxis`]
//!
//! `MakeEmptyLateralFace` builds a `Geom_SurfaceOfRevolution(myMeridian,
//! Axes().Axis())` (`BRepPrim_Revolution.cxx:60-66`);
//! `MakeEmptyMeridianEdge` copies the meridian, rotates it by `Ang` about
//! `Axes().Axis()` and makes an edge of it (`cxx:69-78`);
//! `SetMeridianPCurve` writes the projected meridian as the edge pcurve
//! (`cxx:89-93`).
//!
//! # Deviations
//!
//! * `BRepPrimAPI_MakeOneAxis` (`cxx:1-73`) is an abstract C++ wrapper whose
//!   only job is `MakeSolid(myShape); Add(myShape, OneAxis()->Shell()); Done()`
//!   (`cxx:42-48`). `dogs` has exactly one `BRepPrim_OneAxis` subclass
//!   ([`Revolution`]), so that `Build()` is folded into
//!   [`MakeRevolution::build`] instead of getting its own abstract type; the
//!   `Face()`, `Shell()`, `Solid()` and conversion operators map onto
//!   [`MakeRevolution::face`], [`MakeRevolution::shell`] and
//!   [`MakeRevolution::shape`].
//! * The protected `BRepPrim_Revolution(A, VMin, VMax)` +
//!   `Meridian(M, PM)` pair (`hxx:70-76`, `cxx:42-54`) is **UNPORTED**: the
//!   port hands the meridian hook to [`super::one_axis::OneAxis`] by `Arc` at
//!   construction, so it cannot be swapped afterwards. `BRepPrimAPI_MakeRevolution`
//!   never takes that path — every one of its constructors passes `M` and `PM`.
//! * `BRepPrim_Builder::SetPCurve(E, F, gp_Circ2d)` is not needed here; the
//!   meridian pcurve is written through `BRep_Builder::UpdateEdge(E,
//!   Geom2d_Curve, F, Tol)` (`BRepPrim_Revolution.cxx:91`).

use std::sync::Arc;

use occt_core::gp::{GpAx1, GpAx2, GpDir, GpPnt, GpPnt2d, GpTrsf};
use occt_core::precision::CONFUSION;
use occt_geom::geom_proj_lib;
use occt_geom::{Curve, GeomPlane, GeomSurfaceOfRevolution, Surface};
use occt_geom2d::curve::Curve2d;

use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, Shell, Solid};
use crate::tgeometry::GeometryRegistry;

use super::one_axis::{OneAxis, OneAxisMeridian};

/// The `myMeridian` / `myPMeridian` pair of `BRepPrim_Revolution`
/// (`hxx:77-78`), shared with the [`OneAxis`] base through an `Arc`.
pub struct RevolutionMeridian {
    meridian: Arc<dyn Curve>,
    p_meridian: Arc<dyn Curve2d>,
}

impl std::fmt::Debug for RevolutionMeridian {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RevolutionMeridian").finish_non_exhaustive()
    }
}

impl OneAxisMeridian for RevolutionMeridian {
    /// `MakeEmptyLateralFace()` (`cxx:58-66`).
    fn make_empty_lateral_face(&self, axes: &GpAx2) -> Face {
        let surface: Arc<dyn Surface> =
            Arc::new(GeomSurfaceOfRevolution::new(self.meridian.clone(), *axes.axis()));
        TopoBuilder::new().make_face_with_tolerance(surface, &[], CONFUSION)
    }

    /// `MakeEmptyMeridianEdge(Ang)` (`cxx:68-78`).
    fn make_empty_meridian_edge(&self, axes: &GpAx2, ang: f64) -> Edge {
        let mut t = GpTrsf::identity();
        let _ = t.set_rotation_ax1(axes.axis(), ang);
        let c = self.meridian.transformed(&t);
        let b = TopoBuilder::new();
        let e = b.make_edge(Arc::from(c), 0.0, 0.0);
        GeometryRegistry::global().set_edge_tolerance(&e.0, CONFUSION);
        e
    }

    /// `MeridianValue(V)` (`cxx:82-85`).
    fn meridian_value(&self, v: f64) -> GpPnt2d {
        self.p_meridian.d0(v)
    }

    /// `SetMeridianPCurve(E, F)` (`cxx:87-93`):
    /// `UpdateEdge(E, myPMeridian, F, Confusion)`.
    fn set_meridian_pcurve(&self, edge: &Edge, face: &Face, _axes: &GpAx2) {
        let key = GeometryRegistry::shape_key(&face.0);
        GeometryRegistry::global().set_edge_pcurve(&edge.0, key, self.p_meridian.clone());
    }
}

/// `BRepPrim_Revolution` (`hxx:35-79`).
#[derive(Clone, Debug)]
pub struct Revolution {
    one_axis: OneAxis,
}

impl Revolution {
    /// `BRepPrim_Revolution(A, VMin, VMax, M, PM)` (`cxx:29-38`).
    pub fn new(
        axes: GpAx2,
        v_min: f64,
        v_max: f64,
        meridian: Arc<dyn Curve>,
        p_meridian: Arc<dyn Curve2d>,
    ) -> Self {
        let hook: Arc<dyn OneAxisMeridian> = Arc::new(RevolutionMeridian {
            meridian,
            p_meridian,
        });
        Self {
            one_axis: OneAxis::new(hook, axes, v_min, v_max),
        }
    }

    /// The `BRepPrim_OneAxis` base (`BRepPrim_Revolution` inherits it whole).
    pub fn one_axis(&self) -> &OneAxis {
        &self.one_axis
    }

    /// Mutable access to the base, for `Angle(A)` and friends.
    pub fn one_axis_mut(&mut self) -> &mut OneAxis {
        &mut self.one_axis
    }

    /// `Shell()` of the base (`BRepPrim_OneAxis.cxx:338-364`).
    pub fn shell(&mut self) -> Shell {
        self.one_axis.shell()
    }

    /// `LateralFace()` of the base (`cxx:367-444`).
    pub fn lateral_face(&mut self) -> Face {
        self.one_axis.lateral_face()
    }
}

/// `Project(M)` of `BRepPrimAPI_MakeRevolution.cxx:28-37`: the meridian
/// projected onto the plane `gp_Ax2(gp::Origin(), -gp::DY(), gp::DX())`.
fn project(m: &Arc<dyn Curve>) -> Option<Arc<dyn Curve2d>> {
    // `gp_Ax3(gp_Ax2(Origin, -DY, DX))`: Z = -DY, X = DX, and the plane's Y is
    // Z^X = DZ, so the projection reads (u, v) = (x, z).
    let plane_ax2 = GpAx2::new(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(0.0, -1.0, 0.0).ok()?,
        GpDir::new(1.0, 0.0, 0.0).ok()?,
    )
    .ok()?;
    let surface: Arc<dyn Surface> = Arc::new(GeomPlane::new(occt_core::gp::GpPln::new(
        plane_ax3(&plane_ax2),
    )));
    geom_proj_lib::curve_2d(m, &surface)
}

fn plane_ax3(a: &GpAx2) -> occt_core::gp::GpAx3 {
    occt_core::gp::GpAx3::from_point_dir_x(a.location(), a.direction(), a.x_direction())
        .unwrap_or_default()
}

/// `BRepPrimAPI_MakeRevolution` (`BRepPrimAPI_MakeRevolution.hxx`).
///
/// `Build()` is `BRepPrimAPI_MakeOneAxis::Build` (`cxx:42-48`): the shape is a
/// `TopoDS_Solid` over `OneAxis()->Shell()`.
#[derive(Clone, Debug)]
pub struct MakeRevolution {
    revolution: Revolution,
    shape: Option<Solid>,
    done: bool,
}

impl MakeRevolution {
    /// `gp_Ax2(gp_Pnt(0,0,0), gp_Dir(Z), gp_Dir(X))` — the same frame as
    /// `gp::XOY()` (`BRepPrimAPI_MakeRevolution.cxx:45`, `:57`, `:68`).
    fn default_axes() -> Option<GpAx2> {
        GpAx2::new(
            GpPnt::new(0.0, 0.0, 0.0),
            GpDir::new(0.0, 0.0, 1.0).ok()?,
            GpDir::new(1.0, 0.0, 0.0).ok()?,
        )
        .ok()
    }

    /// `(Meridian)` (`cxx:42-48`): `gp::XOY()`, the meridian's own range.
    pub fn new(meridian: Arc<dyn Curve>) -> Option<Self> {
        let pm = project(&meridian)?;
        let axes = Self::default_axes()?;
        Some(Self::with_axes_and_range(
            axes,
            meridian.first_parameter(),
            meridian.last_parameter(),
            meridian,
            pm,
        ))
    }

    /// `(Meridian, angle)` (`cxx:53-63`).
    pub fn with_angle(meridian: Arc<dyn Curve>, angle: f64) -> Option<Self> {
        let mut m = Self::new(meridian)?;
        m.revolution.one_axis_mut().set_angle(angle);
        Some(m)
    }

    /// `(Meridian, VMin, VMax)` (`cxx:66-76`).
    pub fn with_range(meridian: Arc<dyn Curve>, v_min: f64, v_max: f64) -> Option<Self> {
        let pm = project(&meridian)?;
        let axes = Self::default_axes()?;
        Some(Self::with_axes_and_range(axes, v_min, v_max, meridian, pm))
    }

    /// `(Meridian, VMin, VMax, angle)` (`cxx:79-91`).
    pub fn with_range_and_angle(
        meridian: Arc<dyn Curve>,
        v_min: f64,
        v_max: f64,
        angle: f64,
    ) -> Option<Self> {
        let mut m = Self::with_range(meridian, v_min, v_max)?;
        m.revolution.one_axis_mut().set_angle(angle);
        Some(m)
    }

    /// `(Axes, Meridian)` (`cxx:95-102`).
    pub fn with_axes(axes: GpAx2, meridian: Arc<dyn Curve>) -> Option<Self> {
        let pm = project(&meridian)?;
        Some(Self::with_axes_and_range(
            axes,
            meridian.first_parameter(),
            meridian.last_parameter(),
            meridian,
            pm,
        ))
    }

    /// `(Axes, Meridian, angle)` (`cxx:106-116`).
    pub fn with_axes_and_angle(axes: GpAx2, meridian: Arc<dyn Curve>, angle: f64) -> Option<Self> {
        let mut m = Self::with_axes(axes, meridian)?;
        m.revolution.one_axis_mut().set_angle(angle);
        Some(m)
    }

    /// `(Axes, Meridian, VMin, VMax)` (`cxx:121-127`).
    pub fn with_axes_range(
        axes: GpAx2,
        meridian: Arc<dyn Curve>,
        v_min: f64,
        v_max: f64,
    ) -> Option<Self> {
        let pm = project(&meridian)?;
        Some(Self::with_axes_and_range(axes, v_min, v_max, meridian, pm))
    }

    /// `(Axes, Meridian, VMin, VMax, angle)` (`cxx:131-139`).
    pub fn with_axes_range_and_angle(
        axes: GpAx2,
        meridian: Arc<dyn Curve>,
        v_min: f64,
        v_max: f64,
        angle: f64,
    ) -> Option<Self> {
        let mut m = Self::with_axes_range(axes, meridian, v_min, v_max)?;
        m.revolution.one_axis_mut().set_angle(angle);
        Some(m)
    }

    fn with_axes_and_range(
        axes: GpAx2,
        v_min: f64,
        v_max: f64,
        meridian: Arc<dyn Curve>,
        pm: Arc<dyn Curve2d>,
    ) -> Self {
        Self {
            revolution: Revolution::new(axes, v_min, v_max, meridian, pm),
            shape: None,
            done: false,
        }
    }

    /// `revolution()` (`cxx:149-152`).
    pub fn revolution(&mut self) -> &mut Revolution {
        &mut self.revolution
    }

    /// `Build()` (`BRepPrimAPI_MakeOneAxis.cxx:42-48`).
    pub fn build(&mut self) {
        if self.done {
            return;
        }
        let shell = self.revolution.shell();
        let b = TopoBuilder::new();
        let mut solid = Solid::new();
        b.add(&mut solid.0, &shell.0);
        self.shape = Some(solid);
        self.done = true;
    }

    /// `IsDone()`.
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// `Shape()`.
    pub fn shape(&mut self) -> Solid {
        self.build();
        self.shape.clone().unwrap_or_else(Solid::new)
    }

    /// `OneAxis()->Shell()` (`BRepPrimAPI_MakeOneAxis.cxx:35-39`).
    pub fn shell(&mut self) -> Shell {
        self.revolution.shell()
    }

    /// `OneAxis()->LateralFace()` (`cxx:26-31`).
    pub fn face(&mut self) -> Face {
        self.revolution.lateral_face()
    }

    /// `gp_Ax1` used by `MakeEmptyMeridianEdge` — exposed for diagnostics.
    pub fn axis(&self) -> &GpAx1 {
        self.revolution.one_axis().axes().axis()
    }
}
