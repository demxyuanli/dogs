//! `ShapeFix_Face` subset: `CheckWire` (`ShapeFix_Face.cxx:1652-1718`), the
//! setup / wire-pair selection plus seam construction of `FixMissingSeam`
//! (`ShapeFix_Face.cxx:1722-2330`), `IsPeriodicConicalLoop`
//! (`cxx:3018-3098`), `FixPeriodicDegenerated` (`cxx:3101-3259`) and
//! `FixSmallAreaWire` (`cxx:2331-2394`, `small_area_wire.rs`).
//!
//! The `ShapeFix_Face` mode fields live in [`ShapeFixFaceModes`]
//! (`ShapeFix_Face.hxx:285-295`, `ClearModes` at `cxx:130-145`); every step of
//! `Perform` reads them through the `NeedFix(...)` helpers on that struct.
//!
//! `ShapeFix_Face::Perform` (`cxx:345-736`) is available as
//! [`ShapeFixFace::perform`]. Reader-specific setup may still select different
//! [`WireFixModes`] before calling it.

mod prelude {
    pub(crate) use crate::abs::{Orientation, ShapeType};
    pub(crate) use crate::boptools_2d;
    pub(crate) use crate::brep_tool::BRepTool;
    pub(crate) use crate::brep_tools::{self, add_uv_bounds_on_wire};
    pub(crate) use crate::builder::TopoBuilder;
    pub(crate) use crate::shape::{Edge, Face, TopoShape, Wire};
    pub(crate) use crate::shape_analysis::is_outer_bound;
    pub(crate) use crate::shape_fix_compose_shell::{
        compose_adjust_to_period, reverse_wire_data_on_face, ComposeShell, CompositeSurface,
        Parametrisation, ReShape,
    };
    pub(crate) use crate::shhealing::{
        adjust_by_period, first_vertex, last_vertex,
    };
    pub(crate) use crate::tgeometry::GeometryRegistry;
    pub(crate) use crate::topo_tools::{edges_of_wire, wires_of_face};
    pub(crate) use occt_core::bnd::BndBox2d;
    pub(crate) use occt_core::gp::{GpDir2d, GpPnt2d, GpVec2d};
    pub(crate) use occt_core::precision::{Precision, CONFUSION, INFINITE, PCONFUSION};
    pub(crate) use occt_geom::{GeomRectangularTrimmedSurface, Surface};
    pub(crate) use occt_geom2d::curve::Curve2d;
    pub(crate) use occt_geom2d::line::Geom2dLine;
    pub(crate) use std::f64::consts::PI;
    pub(crate) use std::sync::Arc;
}

use prelude::*;

/// `CheckWire(wire, face, dU, dV, isuopen, isvopen, isDeg)`
/// (`ShapeFix_Face.cxx:1652-1718`).
pub fn healing_check_wire(
    wire: &Wire,
    face: &Face,
    d_u: f64,
    d_v: f64,
) -> Option<(i32, i32, bool)> {
    let mut vec_x = 0.0f64;
    let mut vec_y = 0.0f64;
    let mut is_deg = true;
    for edge in edges_of_wire(wire) {
        if !BRepTool::is_degenerated(&edge) {
            is_deg = false; // cxx:1670-1673
        }
        let (c2d, f, l) = match boptools_2d::curve_on_surface_oriented(&edge, face, true) {
            Some(v) => v,
            None => {
                return None; // cxx:1676-1679
            }
        };
        let pl = c2d.d0(l);
        let pf = c2d.d0(f);
        vec_x += pl.x() - pf.x(); // cxx:1680
        vec_y += pl.y() - pf.y();
    }

    // cxx:1683-1715.
    let isuopen = {
        let delta = vec_x.abs() - d_u;
        if delta.abs() < 0.1 * d_u {
            if vec_x > 0.0 {
                1
            } else {
                -1
            }
        } else {
            0
        }
    };
    let isvopen = {
        let delta = vec_y.abs() - d_v;
        if delta.abs() < 0.1 * d_v {
            if vec_y > 0.0 {
                1
            } else {
                -1
            }
        } else {
            0
        }
    };
    if isuopen != 0 || isvopen != 0 {
        Some((isuopen, isvopen, is_deg))
    } else {
        None
    }
}

/// `IsSurfaceUVPeriodic(theSurf)` (`ShapeFix_Face.cxx:103-108`).
pub(in crate::shhealing) fn is_surface_uv_periodic(surf: &dyn Surface) -> bool {
    (surf.is_u_periodic() && surf.is_v_periodic()) || surf.gp_sphere().is_some()
}

/// `ShapeExtend_WireData::Wire()` (`ShapeExtend_WireData.cxx:651-684`): a fresh
/// FORWARD wire over `data`, then the non-manifold edges appended unchanged
/// (`cxx:678-683`), with the closed flag set when the first and last vertex
/// coincide (`cxx:668-677`).
pub(in crate::shhealing) fn wire_from_wire_data(data: &[Edge], non_manifold: &[Edge]) -> Wire {
    let builder = TopoBuilder::new();
    let mut wire = builder.make_wire(data);
    let is_manifold = data.iter().all(|e| {
        let o = e.0.orientation();
        o == Orientation::Forward || o == Orientation::Reversed
    });
    if is_manifold {
        let vf = data.first().and_then(first_vertex);
        let vl = data.last().and_then(last_vertex);
        if let (Some(vf), Some(vl)) = (vf, vl) {
            if crate::topo_tools::is_same(&vf.0, &vl.0) {
                wire.0.set_closed(true); // cxx:670-676 `W.Closed(true)`
            }
        }
    }
    for e in non_manifold {
        builder.add_edge(&mut wire, e); // cxx:678-683
    }
    wire
}

/// `IsPeriodicConicalLoop` out-parameters (`ShapeFix_Face.cxx:3018-3098`).
#[derive(Debug, Clone, Copy)]
struct PeriodicConicalLoop {
    min_u: f64,
    max_u: f64,
    min_v: f64,
    max_v: f64,
    is_u_decrease: bool,
}

/// `IsPeriodicConicalLoop(theSurf, theWire, theTolerance, theMinU, theMaxU,
/// theMinV, theMaxV, isUDecrease)` (`ShapeFix_Face.cxx:3018-3098`): true when
/// the wire belts the conical surface by exactly one period (the absolute sum
/// of the pcurve `dU` is `2*pi` and the U span covers the apex). `None` is
/// `false`.
///
/// `cxx:3027-3032` (null surface) is the caller's `BRep_Tool::Surface(myFace)`
/// test; `ShapeAnalysis_Edge::PCurve` here is
/// `boptools_2d::curve_on_surface_oriented` keyed by the face's surface
/// (`tgeometry/registry_faces.rs::repr_key`), which is the same handle OCCT looks the pcurve
/// up by.
fn is_periodic_conical_loop(
    wire: &Wire,
    face: &Face,
    tolerance: f64,
) -> Option<PeriodicConicalLoop> {
    let mut cumul_delta_u = 0.0f64;
    let mut cumul_delta_u_abs = 0.0f64;
    // `cxx:3037-3040`: `RealLast()` / `-RealLast()` (`Standard_Real.hxx:179`).
    let mut min_u = f64::MAX;
    let mut min_v = min_u;
    let mut max_u = -min_u;
    let mut max_v = max_u;

    // `cxx:3043`: `TopoDS_Iterator(theWire, false)`.
    for edge in edges_of_wire(wire) {
        let (c2d, p_first, p_last) = match boptools_2d::curve_on_surface_oriented(&edge, face, true)
        {
            Some(v) => v,
            None => return None, // cxx:3051-3054
        };

        let uv_first = c2d.d0(p_first);
        let uv_last = c2d.d0(p_last);

        let (u_first, u_last) = (uv_first.x(), uv_last.x());
        let (v_first, v_last) = (uv_first.y(), uv_last.y());

        // cxx:3062-3079.
        let cur_max_u = u_first.max(u_last);
        let cur_min_u = u_first.min(u_last);
        let cur_max_v = v_first.max(v_last);
        let cur_min_v = v_first.min(v_last);
        if cur_min_u < min_u {
            min_u = cur_min_u;
        }
        if cur_max_u > max_u {
            max_u = cur_max_u;
        }
        if cur_min_v < min_v {
            min_v = cur_min_v;
        }
        if cur_max_v > max_v {
            max_v = cur_max_v;
        }

        // cxx:3081-3084.
        let delta_u = u_last - u_first;
        cumul_delta_u += delta_u;
        cumul_delta_u_abs += delta_u.abs();
    }

    // cxx:3094-3098.
    let is_2pi_delta = (cumul_delta_u_abs - 2.0 * PI).abs() <= tolerance;
    let is_around_apex = (max_u - min_u).abs() > 2.0 * PI - tolerance;
    if is_2pi_delta && is_around_apex {
        Some(PeriodicConicalLoop {
            min_u,
            max_u,
            min_v,
            max_v,
            is_u_decrease: cumul_delta_u < 0.0,
        })
    } else {
        None
    }
}
/// `ShapeFix_Face` state needed by `FixMissingSeam` (`ShapeFix_Face.hxx`).
pub struct ShapeFixFace {
    pub face: Option<Face>,
    pub surf: Option<Arc<dyn Surface>>,
    pub status: i32,
    /// `ShapeFix_Root::myContext` (`ShapeBuild_ReShape`).
    ///
    /// `ShapeFix_ComposeShell` is handed the same handle
    /// (`SetContext(Context())`, `ShapeFix_ComposeShell.cxx:2259`).
    pub context: crate::shape_fix_compose_shell::SharedReShape,
    /// `ShapeFix_Root::MaxTolerance` (`FromSTEP.FixShape.MaxTolerance3d`).
    pub max_tol: f64,
    /// `ShapeFix_Root::Precision()`.
    pub precision: f64,
    /// Modes of the owned `ShapeFix_Wire` used by both wire rounds.
    pub wire_modes: crate::shhealing::WireFixModes,
    /// `ShapeFix_Face::myResult`.
    pub result: Option<TopoShape>,
    /// `ShapeFix_Face`'s mode fields (`ShapeFix_Face.hxx:285-295`), i.e. the
    /// `NeedFix(...)` inputs `Perform` reads. `Default` is `ClearModes`
    /// (`ShapeFix_Face.cxx:130-145`), which is also what both read paths'
    /// `ShapeProcess` operator leaves them at — see [`ShapeFixFaceModes`].
    pub modes: ShapeFixFaceModes,
    /// `Perform`'s local `MapWires` (`ShapeFix_Face.cxx:689-691`): the outer
    /// wire -> inner wires nesting that `FixOrientation` computes and
    /// `FixSplitFace` consumes (`cxx:711-716`).
    ///
    /// Outer wire to the wires it contains. Written by `orient_several_wires`
    /// (`ShapeFix_Face.cxx:1537`, `:1542`, `:1579`, `:1583`).
    pub map_wires: Vec<(Wire, Vec<Wire>)>,
    /// `ShapeFix_Root::myFwd` (`ShapeFix_Face.cxx:218`):
    /// `theFace.Orientation() != TopAbs_REVERSED`. `FixOrientation` re-applies
    /// it to the rebuilt face (`cxx:1634-1636`).
    pub fwd: bool,
}

impl Default for ShapeFixFace {
    fn default() -> Self {
        Self {
            face: None,
            surf: None,
            status: 0,
            context: crate::shape_fix_compose_shell::SharedReShape::new(),
            max_tol: 1.0,
            precision: CONFUSION,
            wire_modes: crate::shhealing::WireFixModes::default(),
            result: None,
            modes: ShapeFixFaceModes::default(),
            map_wires: Vec::new(),
            fwd: true,
        }
    }
}
impl ShapeFixFace {
    /// `ShapeFix_Face(face)` with an externally owned context: OCCT's
    /// `ShapeFix_Shape` / `ShapeFix_Shell` call `myFixFace->SetContext(Context())`
    /// (`ShapeFix_Shell.cxx:108`, `ShapeFix_Shape.cxx:202`) before `Init`, so
    /// every face of one `FixShape` pass shares one `ShapeBuild_ReShape`.
    pub fn with_face_and_context(
        face: &Face,
        context: crate::shape_fix_compose_shell::SharedReShape,
    ) -> Self {
        let mut s = Self::with_face(face);
        s.context = context;
        s
    }

    /// `SetContext(Context())` (`ShapeFix_Shell.cxx:108`).
    pub fn set_context(&mut self, context: crate::shape_fix_compose_shell::SharedReShape) {
        self.context = context;
    }

    /// Diagnostic: dump per-edge p-curve type / range / 2D box, matching the
    /// `ZZD` print added to the local OCCT `ShapeFix_Face.cxx` copy. Only faces
    /// whose U box touches the `T0M` torus seam window are printed.
    pub fn dump_pcurves(&self, stage: &str) {
        if std::env::var_os("ZZD").is_none() {
            return;
        }
        let Some(face) = self.face.as_ref() else {
            return;
        };
        let (u1, u2, v1, v2) = crate::brep_tools::uv_bounds(face);
        if u2 < 7.6 && u1 > -4.0 {
            return;
        }
        eprintln!(
            "ZZD stage={stage} key={:#x} box=({u1:.9},{u2:.9},{v1:.9},{v2:.9}) surf={:?}",
            Arc::as_ptr(&face.0.tshape) as usize,
            BRepTool::face_surface(face).map(|s| (
                s.u_range(),
                s.v_range(),
                s.u_period(),
                s.rectangular_trimmed_basis().is_some(),
                s.is_u_periodic()
            ))
        );
        for w in crate::topo_tools::explorer_shapes(&face.0, crate::abs::ShapeType::Wire) {
            let inner = crate::topo_tools::explorer_shapes(&w, crate::abs::ShapeType::Edge);
            eprintln!(
                "ZZD wire ori={:?} edges={}",
                w.orientation(),
                inner.len()
            );
        }
        for e in crate::topo_tools::explorer_shapes(&face.0, crate::abs::ShapeType::Edge) {
            let edge = crate::shape::Edge(e);
            let key = occt_topology::tgeometry::GeometryRegistry::shape_key(&face.0);
            let stored = occt_topology::tgeometry::GeometryRegistry::global()
                .edge_pcurves(&edge.0, key)
                .len();
            let cos = crate::boptools_2d::curve_on_surface_range(&edge, face);
            let rng = cos.as_ref().map(|c| (c.1, c.2));
            let ends = cos.as_ref().map(|c| {
                (
                    c.0.value(c.1),
                    c.0.value(c.2),
                    c.0.value(0.5 * (c.1 + c.2)),
                )
            });
            let mut bx = occt_core::bnd::BndBox2d::new();
            crate::brep_uv_bounds::add_uv_bounds_edge(face, &edge, &mut bx);
            let b = bx.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
            eprintln!(
                "ZZD   r=({:?}) box=({:.9},{:.9},{:.9},{:.9}) ori={:?} npc={} ends={:?}",
                rng.map(|r| format!("{:.9},{:.9}", r.0, r.1)),
                b.0,
                b.1,
                b.2,
                b.3,
                edge.0.orientation(),
                stored,
                ends.map(|(a, z, m)| format!(
                    "{:.9},{:.9} -> {:.9},{:.9} mid {:.9},{:.9}",
                    a.x(),
                    a.y(),
                    z.x(),
                    z.y(),
                    m.x(),
                    m.y()
                ))
            );
        }
    }

    /// `Init(face)` (`ShapeFix_Face.cxx:181-224` body used by Shell's per-face
    /// loop at `ShapeFix_Shell.cxx:123-124`).
    pub fn init(&mut self, face: &Face) {
        self.face = Some(face.clone());
        self.surf = BRepTool::face_surface(face);
        self.status = 0;
        self.result = None;
        self.map_wires.clear();
        self.fwd = face.0.orientation() != Orientation::Reversed;
    }

    /// `ShapeFix_Face(face)` + `mySurf = ShapeAnalysis_Surface(surface)`
    /// (`ShapeFix_Face.cxx:181-224`).
    pub fn with_face(face: &Face) -> Self {
        Self {
            face: Some(face.clone()),
            surf: BRepTool::face_surface(face),
            status: 0,
            context: crate::shape_fix_compose_shell::SharedReShape::new(),
            max_tol: 1.0,
            precision: CONFUSION,
            wire_modes: crate::shhealing::WireFixModes::default(),
            result: None,
            modes: ShapeFixFaceModes::default(),
            map_wires: Vec::new(),
            // `myFwd = (theFace.Orientation() != TopAbs_REVERSED)`
            // (`ShapeFix_Face.cxx:218`): INTERNAL/EXTERNAL count as forward.
            fwd: face.0.orientation() != Orientation::Reversed,
        }
    }

    /// `ShapeFix_Face::Perform` tail for periodic / missing-seam only
    /// (`cxx:493-508`). Full control flow including wire-first EmptyCopied
    /// rebuild (`cxx:365-491`) is [`Self::perform`].
    pub fn perform_fix_missing_seam(&mut self) -> Option<TopoShape> {
        self.result = self.face.as_ref().map(|f| f.0.clone()); // cxx:482
        if self.modes.need_fix_periodic_degenerated() {
            self.fix_periodic_degenerated(); // cxx:486-489
        }
        if self.modes.need_fix_missing_seam() {
            // cxx:492-498.
            if self.fix_missing_seam() {
                self.status |= 0x0004; // ShapeExtend_DONE3
            }
        }
        self.result.clone()
    }

    /// `ShapeFix_Face::FixIntersectingWires` (`ShapeFix_Face.cxx:2821-2825`):
    /// builds `ShapeFix_IntersectionTool(Context(), Precision(), MaxTolerance())`
    /// and runs `ITool.FixIntersectingWires(myFace)`.
    ///
    /// The tool rebuilds the face and records `Context()->Replace(myFace, newface)`
    /// (`intersection_tool::fix_intersecting_wires`, `cxx:2526`), so `myFace` here
    /// follows the out-parameter update. `ShapeFix_Face::Perform` (`cxx:680`)
    /// consumes this.
    pub fn fix_intersecting_wires(&mut self) -> bool {
        let mut face = match self.face.clone() {
            Some(f) => f,
            None => return false,
        };
        let done = crate::shhealing::fix_intersecting_wires(&mut face, &mut self.context);
        if done {
            self.face = Some(face);
        }
        done
    }

    /// `ShapeFix_Face::SplitEdge(sewd, num, param, vert, preci, boxes)`
    /// (`ShapeFix_Face.cxx:2657-2740`).
    pub fn split_edge(
        &mut self,
        sewd: &mut Wire,
        num: i64,
        param: f64,
        vert: &crate::shape::Vertex,
        preci: f64,
        boxes: &mut std::collections::HashMap<usize, BndBox2d>,
    ) -> bool {
        let Some(face) = self.face.clone() else {
            return false;
        };
        let edges = edges_of_wire(sewd);
        if num < 1 || num as usize > edges.len() {
            return false;
        }
        let edge = edges[(num as usize) - 1].clone();
        let Some((new_e1, new_e2)) =
            crate::shhealing::split_edge(&edge, param, vert, &face, preci, 0.01 * preci)
        else {
            return false;
        };
        self.apply_split_edge_result(sewd, num, &edge, &new_e1, &new_e2, boxes)
    }

    /// `ShapeFix_Face::SplitEdge(sewd, num, param1, param2, vert, preci, boxes)`
    /// (`ShapeFix_Face.cxx:2744-2828`).
    pub fn split_edge_two_params(
        &mut self,
        sewd: &mut Wire,
        num: i64,
        param1: f64,
        param2: f64,
        vert: &crate::shape::Vertex,
        preci: f64,
        boxes: &mut std::collections::HashMap<usize, BndBox2d>,
    ) -> bool {
        let Some(face) = self.face.clone() else {
            return false;
        };
        let edges = edges_of_wire(sewd);
        if num < 1 || num as usize > edges.len() {
            return false;
        }
        let edge = edges[(num as usize) - 1].clone();
        let Some((new_e1, new_e2)) = crate::shhealing::split_edge_two_params(
            &edge,
            param1,
            param2,
            vert,
            &face,
            preci,
            0.01 * preci,
        ) else {
            return false;
        };
        self.apply_split_edge_result(sewd, num, &edge, &new_e1, &new_e2, boxes)
    }

    /// Shared Context / sewd / boxes update of both Face `SplitEdge` overloads
    /// (`ShapeFix_Face.cxx:2670-2736`, `:2758-2824`).
    fn apply_split_edge_result(
        &mut self,
        sewd: &mut Wire,
        num: i64,
        edge: &Edge,
        new_e1: &Edge,
        new_e2: &Edge,
        boxes: &mut std::collections::HashMap<usize, BndBox2d>,
    ) -> bool {
        let Some(face) = self.face.clone() else {
            return false;
        };
        // `cxx:2671-2682`: Context()->Replace(edge, wd->Wire()).
        let mut wd = Wire::new();
        crate::shhealing::wire_insert_edge_before(&mut wd, 0, new_e1);
        crate::shhealing::wire_insert_edge_before(&mut wd, 0, new_e2);
        wd.0.set_orientation(Orientation::Forward);
        self.context.replace(&edge.0, &wd.0);

        // `cxx:2684-2693`: sewd Set / Add.
        crate::shhealing::wire_set_edge_composed(sewd, num as usize, new_e1);
        let nb = edges_of_wire(sewd).len() as i64;
        if num == nb {
            let mut e = new_e2.clone();
            if sewd.0.orientation() == Orientation::Reversed {
                e.0.reverse();
            }
            crate::shhealing::wire_insert_edge_before(sewd, 0, &e);
        } else {
            let mut e = new_e2.clone();
            if sewd.0.orientation() == Orientation::Reversed {
                e.0.reverse();
            }
            crate::shhealing::wire_insert_edge_before(sewd, (num + 1) as usize, &e);
        }

        // `cxx:2695-2736`: boxes UnBind / Bind with BndLib_Add2dCurve.
        boxes.remove(&GeometryRegistry::shape_key(&edge.0));
        for e in [new_e1, new_e2] {
            if let Some((c2d, cf, cl)) = crate::boptools_2d::curve_on_surface_oriented(e, &face, false)
            {
                boxes.insert(
                    GeometryRegistry::shape_key(&e.0),
                    face_split_curve2d_box(c2d.as_ref(), cf, cl),
                );
            }
        }
        true
    }

    /// `ShapeFix_Face::isNeedAddNaturalBound` (`ShapeFix_Face.cxx:1120-1160`).
    pub(in crate::shhealing) fn is_need_add_natural_bound(&self, oriented_wires: &[Wire]) -> bool {
        // cxx:1124-1127: `if (!NeedFix(myFixAddNaturalBoundMode)) return false;`
        if !self.modes.need_fix_add_natural_bound() {
            return false;
        }
        // cxx:1130-1133: only a surface closed in both U and V (or a sphere)
        // can be missing its natural bounds.
        if let Some(surf) = &self.surf {
            if !is_surface_uv_periodic(surf.as_ref()) {
                return false;
            }
        }
        let face = match &self.face {
            Some(f) => f.clone(),
            None => return false,
        };
        // cxx:1135-1138.
        if is_outer_bound(&face) {
            return false;
        }
        // cxx:1140-1157: a seam or degenerated edge means this wire is the
        // outer one already, and only its orientation gets corrected.
        for w in oriented_wires {
            for e in edges_of_wire(w) {
                if BRepTool::is_degenerated(&e) {
                    return false;
                }
                if BRepTool::is_closed_edge_face(&e, &face) {
                    return false;
                }
            }
        }
        true
    }
}

/// `BndLib_Add2dCurve::Add` arm shared by Face `SplitEdge` box rebuild
/// (`ShapeFix_Face.cxx:2703-2716`): full-load BSpline when the COS range
/// escapes the curve's own `[First, Last]`.
fn face_split_curve2d_box(c2d: &dyn Curve2d, cf: f64, cl: f64) -> BndBox2d {
    use crate::bnd_lib_add2d::{add_geom2d, add_geom2d_range};
    let mut box2d = BndBox2d::new();
    let first = c2d.first_parameter();
    let last = c2d.last_parameter();
    if c2d.is_bspline2d() && (cf < first || cl > last) {
        add_geom2d(c2d, CONFUSION, &mut box2d);
    } else {
        add_geom2d_range(c2d, cf, cl, CONFUSION, &mut box2d);
    }
    box2d
}

mod missing_seam;
mod modes;
mod orientation;
mod perform;
mod periodic_degenerated;
mod small_area_wire;

pub use modes::{least_edge_size, ShapeFixFaceModes};
