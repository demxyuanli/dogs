//! `BRepPrimAPI_MakeHalfSpace`.
//!
//! Source: `ModelingAlgorithms/TKPrim/BRepPrimAPI/BRepPrimAPI_MakeHalfSpace.cxx`
//! (263 lines) / `.hxx` (77 lines), OCCT 8.0.1.
//!
//! A half-space is an *open* solid: a single shell, oriented so that the
//! reference point lies on the material side. The orientation is decided by
//! projecting the reference point onto the skin with
//! `BRepExtrema_DistShapeShape`, then comparing the face normal at the
//! projection with the direction from the projection to the reference point
//! (`isOutside`, `cxx:185-191`).
//!
//! # Deviations
//!
//! * `getNormalOnFace` (`cxx:37-46`) builds `BRepLProp_SLProps(BRepAdaptor_Surface(F),
//!   U, V, 2, gp::Resolution())`; the port uses
//!   [`BRepTool::face_surface_world`] (the adaptor's location applied) with
//!   `occt_geom::geom_lprop::sl_props::SlProps`.
//! * `BRep_Tool::Parameters(V, F)` (`cxx:104`) is
//!   [`BRepTool::parameters_of_vertex_on_face`], which answers `Err` where OCCT
//!   would throw `Standard_NoSuchObject`; the port skips that solution.
//! * `BRep_Tool::CurveOnSurface(E, F, f, l)` (`cxx:69-70`) is
//!   [`crate::brep_tool_curve_on_surface::curve_on_surface_range`]; only the
//!   `Curve2d` is used, evaluated at the edge parameter `thePar` as in OCCT.

use occt_core::gp::{GpDir, GpPnt, GpPnt2d, GpVec};
use occt_core::precision::{CONFUSION, RESOLUTION};
use occt_geom::geom_lprop::sl_props::SlProps;
use occt_geom2d::curve::Curve2d;

use crate::abs::{Orientation, ShapeType};
use crate::brep_extrema_dist_shape_shape::DistShapeShape;
use crate::brep_extrema_solution_elem::SupportType;
use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface_range;
use crate::builder::TopoBuilder;
use occt_geom::extrema_surf::{ExtremaExtAlgo, ExtremaExtFlag};
use crate::shape::{Edge, Face, Shell, Solid, TopoShape, Vertex};
use crate::topexp::Explorer;
use crate::topo_tools::is_same;

/// `getNormalOnFace(theFace, theU, theV)` (`cxx:37-46`).
fn get_normal_on_face(face: &Face, u: f64, v: f64) -> Option<GpDir> {
    let surf = BRepTool::face_surface_world(face)?;
    let mut props = SlProps::new(surf.as_ref(), u, v, 2, RESOLUTION).ok()?;
    let mut normal = props.normal(surf.as_ref()).ok()?;
    // `if (theFace.Orientation() == TopAbs_REVERSED) aNormal.Reverse();`
    // (`cxx:42-45`).
    if face.0.orientation() == Orientation::Reversed {
        normal.reverse();
    }
    Some(normal)
}

/// `getNormalFromEdge(theShape, theEdge, thePar, theNormal)`
/// (`cxx:52-82`): average the normals of every face of `theShape` that carries
/// `theEdge`, evaluated at the edge pcurve point of `thePar`.
fn get_normal_from_edge(shape: &TopoShape, edge: &Edge, par: f64) -> Option<GpDir> {
    let mut sum = GpVec::new(0.0, 0.0, 0.0);
    let mut ex = Explorer::new(shape, ShapeType::Face);
    while ex.more() {
        let a_f = Face(ex.current().clone());
        let mut ex1 = Explorer::new(&a_f.0, ShapeType::Edge);
        while ex1.more() {
            if is_same(&ex1.current(), &edge.0) {
                if let Some((c2d, _f, _l)) = curve_on_surface_range(edge, &a_f) {
                    let p2d = pcurve_value(c2d.as_ref(), par);
                    if let Some(norm) = get_normal_on_face(&a_f, p2d.x(), p2d.y()) {
                        sum = sum.added(&GpVec::new(norm.x(), norm.y(), norm.z()));
                    }
                }
            }
            ex1.next();
        }
        ex.next();
    }
    if sum.square_magnitude() > RESOLUTION {
        GpDir::from_vec(&sum).ok()
    } else {
        None
    }
}

/// `getNormalFromVertex(theShape, theVer, theNormal)` (`cxx:88-115`).
fn get_normal_from_vertex(shape: &TopoShape, vertex: &Vertex) -> Option<GpDir> {
    let mut sum = GpVec::new(0.0, 0.0, 0.0);
    let mut ex = Explorer::new(shape, ShapeType::Face);
    while ex.more() {
        let a_f = Face(ex.current().clone());
        let mut ex1 = Explorer::new(&a_f.0, ShapeType::Vertex);
        while ex1.more() {
            if is_same(&ex1.current(), &vertex.0) {
                if let Ok(p2d) = BRepTool::parameters_of_vertex_on_face(&vertex.0, &a_f) {
                    if let Some(norm) = get_normal_on_face(&a_f, p2d.x(), p2d.y()) {
                        sum = sum.added(&GpVec::new(norm.x(), norm.y(), norm.z()));
                    }
                }
            }
            ex1.next();
        }
        ex.next();
    }
    if sum.square_magnitude() > RESOLUTION {
        GpDir::from_vec(&sum).ok()
    } else {
        None
    }
}

/// Evaluate a pcurve at the edge parameter. `BRep_GCurve::Value(Par)` applies
/// the stored curve directly at `Par`, so no reparameterisation happens here.
fn pcurve_value(c: &dyn Curve2d, par: f64) -> GpPnt2d {
    c.d0(par)
}

/// `FindExtrema(thePnt, theShape, theMinPnt, theNormal)` (`cxx:125-181`).
fn find_extrema(pnt: &GpPnt, shape: &TopoShape) -> Option<(GpPnt, GpDir)> {
    // `TopoDS_Vertex aRefVertex = BRepBuilderAPI_MakeVertex(thePnt);`
    // (`cxx:131`).
    let v = TopoBuilder::new().make_vertex(*pnt, CONFUSION);
    let ext = DistShapeShape::with_default_deflection(
        &v.0,
        shape,
        ExtremaExtFlag::MinMax,
        ExtremaExtAlgo::Grad,
    );
    if !ext.is_done() || ext.nb_solution() == 0 {
        return None;
    }
    let nbext = ext.nb_solution();
    // `try to find a projection on face` (`cxx:143-154`).
    for iext in 1..=nbext {
        if ext.support_type_shape2(iext) == SupportType::IsInFace {
            let a_f = ext.support_on_shape2(iext).map(Face)?;
            let min_pnt = ext.point_on_shape2(iext);
            let (u, v) = ext.par_on_face_s2(iext);
            let normal = get_normal_on_face(&a_f, u, v)?;
            return Some((min_pnt, normal));
        }
    }
    // `if not found then take any edge or vertex solution` (`cxx:154-180`).
    for iext in 1..=nbext {
        let st = ext.support_type_shape2(iext);
        if st == SupportType::IsOnEdge {
            let min_pnt = ext.point_on_shape2(iext);
            let par = ext.par_on_edge_s2(iext);
            let a_e = ext.support_on_shape2(iext).map(Edge)?;
            if let Some(norm) = get_normal_from_edge(shape, &a_e, par) {
                return Some((min_pnt, norm));
            }
        } else if st == SupportType::IsVertex {
            let min_pnt = ext.point_on_shape2(iext);
            let a_v = ext.support_on_shape2(iext).map(Vertex)?;
            if let Some(norm) = get_normal_from_vertex(shape, &a_v) {
                return Some((min_pnt, norm));
            }
        }
    }
    None
}

/// `isOutside(thePnt, thePonF, theNormal)` (`cxx:185-191`): outside when the
/// normal and the direction from the skin point to the reference point agree.
fn is_outside(pnt: &GpPnt, pon_f: &GpPnt, normal: &GpDir) -> bool {
    let d = pnt.xyz().subtracted(pon_f.xyz());
    let Ok(dir) = GpDir::from_xyz(&d) else {
        return false;
    };
    normal.dot(&dir) > 0.0
}

/// `BRepPrimAPI_MakeHalfSpace` (`hxx`). `NotDone` is `solid == None`.
#[derive(Clone, Debug, Default)]
pub struct MakeHalfSpace {
    solid: Option<Solid>,
}

impl MakeHalfSpace {
    /// `BRepPrimAPI_MakeHalfSpace(const TopoDS_Face&, const gp_Pnt&)`
    /// (`cxx:193-221`).
    pub fn from_face(face: &Face, ref_pnt: &GpPnt) -> Self {
        let mut this = Self { solid: None };
        let Some((min_pnt, normal)) = find_extrema(ref_pnt, &face.0) else {
            return this;
        };
        let to_reverse = is_outside(ref_pnt, &min_pnt, &normal);
        // `MakeShell(aShell); Add(aShell, theFace); MakeSolid(mySolid);`
        // (`cxx:210-212`).
        let b = TopoBuilder::new();
        let mut shell = b.make_shell(&[]);
        b.add(&mut shell.0, &face.0);
        let mut solid = Solid::new();
        if to_reverse {
            shell.0.reverse();
        }
        b.add(&mut solid.0, &shell.0);
        this.solid = Some(solid);
        this
    }

    /// `BRepPrimAPI_MakeHalfSpace(const TopoDS_Shell&, const gp_Pnt&)`
    /// (`cxx:223-248`).
    pub fn from_shell(shell: &Shell, ref_pnt: &GpPnt) -> Self {
        let mut this = Self { solid: None };
        let Some((min_pnt, normal)) = find_extrema(ref_pnt, &shell.0) else {
            return this;
        };
        let to_reverse = is_outside(ref_pnt, &min_pnt, &normal);
        let mut a_shell = shell.clone();
        let b = TopoBuilder::new();
        let mut solid = Solid::new();
        if to_reverse {
            a_shell.0.reverse();
        }
        b.add(&mut solid.0, &a_shell.0);
        this.solid = Some(solid);
        this
    }

    /// `IsDone()` (`hxx`).
    pub fn is_done(&self) -> bool {
        self.solid.is_some()
    }

    /// `Solid()` (`cxx:253-258`): `None` is the `StdFail_NotDone` arm.
    pub fn solid(&self) -> Option<Solid> {
        self.solid.clone()
    }
}
