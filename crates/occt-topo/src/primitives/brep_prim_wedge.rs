//! `BRepPrim_Wedge` and `BRepPrimAPI_MakeWedge`.
//!
//! Source: `BRepPrim_Wedge.cxx` (69 lines) / `.hxx` (89 lines) and
//! `BRepPrimAPI_MakeWedge.cxx` (127 lines) / `.hxx` (93 lines), OCCT 8.0.1.
//!
//! `BRepPrim_Wedge` adds nothing to [`GWedge`] but the constructors that omit
//! the `BRepPrim_Builder` argument (`BRepPrim_Wedge.cxx:22-68`); the port keeps
//! the two names apart because `BRepPrimAPI_MakeWedge::Wedge()` hands out a
//! `BRepPrim_Wedge&` (`BRepPrimAPI_MakeWedge.hxx:72-73`).

use occt_core::gp::{GpAx2, GpDir, GpPnt};

use crate::builder::TopoBuilder;
use crate::shape::{Shell, Solid};

use super::gwedge::GWedge;

/// `BRepPrim_Wedge` (`BRepPrim_Wedge.hxx:28-88`) — [`GWedge`] with the
/// builder-less constructors.
#[derive(Debug, Clone, Default)]
pub struct BRepPrimWedge {
    inner: GWedge,
}

impl BRepPrimWedge {
    /// `BRepPrim_Wedge(Axes, dx, dy, dz)` (`BRepPrim_Wedge.cxx:22-29`): a box.
    pub fn new_box(axes: GpAx2, dx: f64, dy: f64, dz: f64) -> Self {
        Self {
            inner: GWedge::new_box(axes, dx, dy, dz),
        }
    }

    /// `BRepPrim_Wedge(Axes, dx, dy, dz, ltx)` (`BRepPrim_Wedge.cxx:32-39`): a
    /// STEP right angular wedge.
    pub fn new_right_angular(axes: GpAx2, dx: f64, dy: f64, dz: f64, ltx: f64) -> Self {
        Self {
            inner: GWedge::new_right_angular(axes, dx, dy, dz, ltx),
        }
    }

    /// `BRepPrim_Wedge(Axes, xmin, ymin, zmin, z2min, x2min, xmax, ymax, zmax,
    /// z2max, x2max)` (`BRepPrim_Wedge.cxx:43-68`).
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
        Self {
            inner: GWedge::with_all(
                axes, xmin, ymin, zmin, z2min, x2min, xmax, ymax, zmax, z2max, x2max,
            ),
        }
    }

    /// The inherited `BRepPrim_GWedge` surface.
    pub fn gwedge(&self) -> &GWedge {
        &self.inner
    }

    /// Mutable access, needed by `Open` / `Close` / the lazy sub-shape
    /// builders.
    pub fn gwedge_mut(&mut self) -> &mut GWedge {
        &mut self.inner
    }

    /// `BRepPrim_GWedge::Shell()` (`BRepPrim_GWedge.cxx:357-398`).
    pub fn shell(&mut self) -> Option<Shell> {
        self.inner.shell()
    }
}

/// `BRepPrimAPI_MakeWedge` (`BRepPrimAPI_MakeWedge.hxx:34-89`).
#[derive(Debug, Clone)]
pub struct MakeWedge {
    wedge: BRepPrimWedge,
    shape: Option<Solid>,
}

impl MakeWedge {
    /// The `gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(gp_Dir::D::Z), gp_Dir(gp_Dir::D::X))`
    /// both no-`Axes` constructors pass (`BRepPrimAPI_MakeWedge.cxx:29`, `:58`).
    fn default_axes() -> GpAx2 {
        GpAx2::new(
            GpPnt::new(0.0, 0.0, 0.0),
            GpDir::new(0.0, 0.0, 1.0).expect("Z direction"),
            GpDir::new(1.0, 0.0, 0.0).expect("X direction"),
        )
        .expect("BRepPrimAPI_MakeWedge default axes")
    }

    /// `BRepPrimAPI_MakeWedge(dx, dy, dz, ltx)` (`cxx:25-31`): a STEP right
    /// angular wedge on the default axes.
    pub fn new_right_angular(dx: f64, dy: f64, dz: f64, ltx: f64) -> Self {
        Self::with_axes_right_angular(Self::default_axes(), dx, dy, dz, ltx)
    }

    /// `BRepPrimAPI_MakeWedge(Axes, dx, dy, dz, ltx)` (`cxx:35-42`).
    pub fn with_axes_right_angular(axes: GpAx2, dx: f64, dy: f64, dz: f64, ltx: f64) -> Self {
        Self {
            wedge: BRepPrimWedge::new_right_angular(axes, dx, dy, dz, ltx),
            shape: None,
        }
    }

    /// `BRepPrimAPI_MakeWedge(dx, dy, dz, xmin, zmin, xmax, zmax)` (`cxx:47-66`):
    /// `myWedge(Axes, 0, 0, 0, zmin, xmin, dx, dy, dz, zmax, xmax)`.
    pub fn new_face_at_dy(
        dx: f64,
        dy: f64,
        dz: f64,
        xmin: f64,
        zmin: f64,
        xmax: f64,
        zmax: f64,
    ) -> Self {
        Self::with_axes_face_at_dy(Self::default_axes(), dx, dy, dz, xmin, zmin, xmax, zmax)
    }

    /// `BRepPrimAPI_MakeWedge(Axes, dx, dy, dz, xmin, zmin, xmax, zmax)`
    /// (`cxx:69-79`): `myWedge(Axes, 0, 0, 0, zmin, xmin, dx, dy, dz, zmax, xmax)`.
    #[allow(clippy::too_many_arguments)]
    pub fn with_axes_face_at_dy(
        axes: GpAx2,
        dx: f64,
        dy: f64,
        dz: f64,
        xmin: f64,
        zmin: f64,
        xmax: f64,
        zmax: f64,
    ) -> Self {
        Self {
            wedge: BRepPrimWedge::with_all(axes, 0.0, 0.0, 0.0, zmin, xmin, dx, dy, dz, zmax, xmax),
            shape: None,
        }
    }

    /// `Wedge()` (`cxx:83-86`): the internal algorithm.
    pub fn wedge(&mut self) -> &mut BRepPrimWedge {
        &mut self.wedge
    }

    /// `Build()` (`cxx:99-105`): `B.MakeSolid(myShape); B.Add(myShape,
    /// myWedge.Shell()); Done();`.
    ///
    /// `myWedge.Shell()` throws `Standard_DomainError` for a degenerated
    /// wedge (`BRepPrim_GWedge.cxx:357-362`); the port leaves the shape unset
    /// and reports `false`, which is what `BRepBuilderAPI_MakeShape::IsDone`
    /// answers for an unbuilt shape.
    pub fn build(&mut self) -> bool {
        let Some(shell) = self.wedge.shell() else {
            return false;
        };
        let b = TopoBuilder::new();
        let mut solid = b.make_solid(&[]);
        b.add_shell(&mut solid, &shell);
        self.shape = Some(solid);
        true
    }

    /// `Shell()` (`cxx:91-95`): `Build()` then `myWedge.Shell()`.
    pub fn shell(&mut self) -> Option<Shell> {
        if !self.build() {
            return None;
        }
        self.wedge.shell()
    }

    /// `Solid()` (`cxx:108-112`): `Build()` then `TopoDS::Solid(myShape)`.
    pub fn solid(&mut self) -> Option<Solid> {
        if !self.build() {
            return None;
        }
        self.shape.clone()
    }

    /// `IsDone()` (`BRepBuilderAPI_MakeShape`): a shape was built.
    pub fn is_done(&self) -> bool {
        self.shape.is_some()
    }

    /// `Shape()` (`BRepBuilderAPI_MakeShape`): the built solid.
    pub fn shape(&self) -> Option<&Solid> {
        self.shape.as_ref()
    }
}

/// `BRepPrim_Direction` re-exported for callers that open a wedge direction
/// (`BRepPrim_GWedge::Open` / `Close` / `IsInfinite`).
pub use super::gwedge::Direction as WedgeDirection;
