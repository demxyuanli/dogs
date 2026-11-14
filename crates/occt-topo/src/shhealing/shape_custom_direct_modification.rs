//! `ShapeCustom_DirectModification` (`ShapeCustom_DirectModification.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpAx2d, GpDir2d, GpPnt, GpPnt2d, GpTrsf2d};
use occt_core::kernel::geomabs::Shape;
use occt_core::toploc::TopLocLocation;
use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;

use crate::brep_tool::BRepTool;
use crate::brep_tools::is_really_closed;
use crate::shape::{Edge, Face, Vertex};
use crate::tgeometry::GeometryRegistry;
use crate::tshape_continuity::stored_continuity;
use crate::topo_tools::is_same;

fn ox2d_axis() -> GpAx2d {
    occt_core::gp::ox2d()
}

fn oy2d_axis() -> GpAx2d {
    GpAx2d::new(GpPnt2d::zero(), GpDir2d::new(0.0, 1.0).unwrap_or_default())
}

/// `ShapeCustom_DirectModification`.
pub struct ShapeCustomDirectModification;

impl Default for ShapeCustomDirectModification {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomDirectModification {
    pub fn new() -> Self {
        Self
    }

    /// `NewSurface` (`ShapeCustom_DirectModification.cxx:92-134`).
    pub fn new_surface(
        &self,
        face: &Face,
        s: &mut Option<Arc<dyn Surface>>,
        loc: &mut TopLocLocation,
        tol: &mut f64,
        rev_wires: &mut bool,
        rev_face: &mut bool,
    ) -> bool {
        // `cxx:99`: `S = BRep_Tool::Surface(F, L)` — location is the face location
        // (TFace location is identity in this port).
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        *loc = face.0.location().clone();
        let mut work = surf;
        match is_indirect_surface(&mut work, loc) {
            1 => {
                let Some(rev) = work.u_reversed() else {
                    return false;
                };
                *s = Some(rev);
                *rev_wires = true;
                *rev_face = true;
            }
            2 => {
                let Some(vrev) = work.v_reversed() else {
                    return false;
                };
                let Some(rev) = vrev.u_reversed() else {
                    return false;
                };
                *s = Some(rev);
                *rev_wires = false;
                *rev_face = false;
            }
            3 => {
                let Some(rev) = work.v_reversed() else {
                    return false;
                };
                *s = Some(rev);
                *rev_wires = true;
                *rev_face = true;
            }
            _ => return false,
        }
        *tol = BRepTool::face_tolerance(face);
        true
    }

    /// `NewCurve` (`cxx:138-171`).
    pub fn new_curve(
        &self,
        edge: &Edge,
        c: &mut Option<Arc<dyn occt_geom::Curve>>,
        loc: &mut TopLocLocation,
        tol: &mut f64,
    ) -> bool {
        let reg = GeometryRegistry::global();
        // `cxx:147-160`: iterate CurveOnSurface reps with their GC location.
        for (surf, _pc, _a, _b, gc_loc) in reg.edge_pcurve_reps_with_location(&edge.0) {
            let mut s = surf;
            if is_indirect_surface(&mut s, &gc_loc) == 0 {
                continue;
            }
            // `cxx:162`: `C = BRep_Tool::Curve(E, L, f, l)`.
            if let Some(curve) = BRepTool::edge_curve(edge) {
                *c = Some(Arc::from(curve.clone_dyn()));
                *loc = edge.0.location().clone();
            } else {
                *c = None;
                *loc = TopLocLocation::identity();
            }
            *tol = BRepTool::edge_tolerance(edge);
            return true;
        }
        false
    }

    /// `NewPoint` (`cxx:175-181`): 3d points are never modified.
    pub fn new_point(&self, _vertex: &Vertex, _p: &mut GpPnt, _tol: &mut f64) -> bool {
        false
    }

    /// `NewCurve2d` (`cxx:185-260`).
    pub fn new_curve2d(
        &self,
        edge: &Edge,
        face: &Face,
        new_edge: &Edge,
        new_face: &Face,
        c: &mut Option<Arc<dyn Curve2d>>,
        tol: &mut f64,
    ) -> bool {
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        // `cxx:192-193`: `S = BRep_Tool::Surface(F, L)`.
        let face_loc = face.0.location().clone();
        let mut s = surf;
        let result = is_indirect_surface(&mut s, &face_loc);
        if result == 0 && is_same(&edge.0, &new_edge.0) {
            return false;
        }

        let face_key = GeometryRegistry::shape_key(&face.0);
        let mut pc = GeometryRegistry::global()
            .edge_pcurve(&edge.0, face_key)
            .map(|p| Arc::from(p.clone_dyn()) as Arc<dyn Curve2d>);
        let (mut f, mut l) = GeometryRegistry::global()
            .pcurve_range(&edge.0, face_key)
            .unwrap_or_else(|| BRepTool::edge_parameters(edge));
        *tol = BRepTool::edge_tolerance(edge);

        if result != 0 {
            if let Some(ref mut curve) = pc {
                let mut t = GpTrsf2d::identity();
                match result {
                    1 => {
                        // Mirror about V axis = OY2d (`cxx:214-215`).
                        t.set_mirror_ax2d(&oy2d_axis());
                        *curve = Arc::from(curve.transformed(&t));
                    }
                    2 => {
                        // Mirror about U then V (`cxx:220-223`).
                        t.set_mirror_ax2d(&ox2d_axis());
                        let mut tmp = curve.transformed(&t);
                        t.set_mirror_ax2d(&oy2d_axis());
                        tmp.transform(&t);
                        *curve = Arc::from(tmp);
                    }
                    3 => {
                        // Mirror about U axis (`cxx:228-229`).
                        t.set_mirror_ax2d(&ox2d_axis());
                        *curve = Arc::from(curve.transformed(&t));
                    }
                    _ => {}
                }
            }
            // `cxx:234-247`: seam UpdateEdge(NewE, tmp, C, NewF, Tol) + Range.
            if is_really_closed(edge, face) {
                let mut rev = new_edge.clone();
                rev.0.reverse();
                let new_face_key = GeometryRegistry::shape_key(&new_face.0);
                let tmp_on_new =
                    GeometryRegistry::global().edge_pcurve(&rev.0, new_face_key);
                if tmp_on_new.is_none() {
                    // `cxx:242`: `tmp = BRep_Tool::CurveOnSurface(E, F, f, l)`.
                    let tmp = GeometryRegistry::global().edge_pcurve(&edge.0, face_key);
                    if let (Some(orig), Some(mirrored), Some(new_surf)) =
                        (tmp, pc.as_ref(), BRepTool::face_surface(new_face))
                    {
                        let new_loc = new_face.0.location().clone();
                        GeometryRegistry::global().set_edge_pcurves_on_surface_at(
                            &new_edge.0,
                            &new_surf,
                            vec![orig, mirrored.clone()],
                            new_loc,
                            *tol,
                        );
                        GeometryRegistry::global().set_pcurve_range(
                            &new_edge.0,
                            new_face_key,
                            f,
                            l,
                        );
                    }
                } else {
                    let _ = (&mut f, &mut l);
                }
            }
        } else if let Some(ref mut curve) = pc {
            // `cxx:253-256`: force copy when edge was copied.
            *curve = Arc::from(curve.clone_dyn());
        }

        *c = pc;
        true
    }

    /// `NewParameter` (`cxx:264-270`).
    pub fn new_parameter(
        &self,
        _vertex: &Vertex,
        _edge: &Edge,
        _p: &mut f64,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    /// `Continuity` (`cxx:274-282`).
    pub fn continuity(
        &self,
        edge: &Edge,
        face1: &Face,
        face2: &Face,
        _new_edge: &Edge,
        _new_face1: &Face,
        _new_face2: &Face,
    ) -> Shape {
        shape_from_u8(stored_continuity(edge, face1, face2))
    }
}

/// `IsIndirectSurface` (`cxx:50-88`): 0 none, 1 indirect, 2 negative cone,
/// 3 both. Location `L` supplies `neg` / `det` (`cxx:64-68`).
fn is_indirect_surface(s: &mut Arc<dyn Surface>, loc: &TopLocLocation) -> i32 {
    let mut ts = s.clone();
    while let Some(b) = ts.rectangular_trimmed_basis() {
        ts = b;
    }
    let Some(pos) = elementary_position(ts.as_ref()) else {
        return 0;
    };
    let t = loc.transformation();
    let neg = t.is_negative();
    let det = t.vectorial_part().determinant() < 0.0;
    let dir = pos.is_direct();
    let mut result = 0;
    // `cxx:68`: `if ((neg != det) == dir) result = 1`.
    if (neg != det) == dir {
        result = 1;
    }
    if let Some(cone) = ts.gp_cone() {
        if cone.semi_angle() < 0.0 {
            result += 2;
        }
    }
    if result != 0 {
        *s = ts;
    }
    result
}

fn elementary_position(s: &dyn Surface) -> Option<occt_core::gp::GpAx3> {
    if let Some(cy) = s.gp_cylinder() {
        return Some(cy.position());
    }
    if let Some(pl) = s.gp_pln() {
        return Some(pl.position());
    }
    if let Some(co) = s.gp_cone() {
        return Some(co.position());
    }
    if let Some(sp) = s.gp_sphere() {
        return Some(sp.position().clone());
    }
    if let Some(to) = s.gp_torus() {
        return Some(to.position().clone());
    }
    None
}

fn shape_from_u8(value: u8) -> Shape {
    match value {
        0 => Shape::C0,
        1 => Shape::G1,
        2 => Shape::C1,
        3 => Shape::G2,
        4 => Shape::C2,
        5 => Shape::C3,
        _ => Shape::CN,
    }
}
