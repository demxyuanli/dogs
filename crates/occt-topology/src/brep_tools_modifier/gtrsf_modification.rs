//! `BRepTools_GTrsfModification` (`BRepTools_GTrsfModification.cxx`).
//!
//! Pole updates for BSpline / Bezier geometry under a general `gp_GTrsf`.
//! Surfaces and curves that are not BSpline/Bezier raise
//! `Standard_NoSuchObject` in OCCT; the port answers `None` (not modified) for
//! a missing surface, and panics with the same message for a wrong type so
//! callers that skip `NurbsConvert` first fail loudly.
//!
//! Mesh arms (`NewTriangulation` / `NewPolygon` / `NewPolygonOnTriangulation`)
//! follow `cxx:263+` and always attempt a copy (no `myCopyMesh` gate — unlike
//! `TrsfModification`).

use std::sync::Arc;

use occt_core::gp::{GpGTrsf, GpMat, GpPnt, GpXyz};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::poly::{PolyPolygonOnTriangulation, Polygon3D, Triangulation};
use occt_core::toploc::TopLocLocation;
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::bezier_surface::GeomBezierSurface;
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::Orientation;
use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface_range;
use crate::shape::{Edge, Face, TopoShape};
use crate::tgeometry::GeometryRegistry;

use super::modification::{
    geom_abs_shape_from_u8, Modification, NewCurveInfo, NewParameterInfo, NewPointInfo,
    NewSurfaceInfo,
};

/// `BRepTools_GTrsfModification` (`BRepTools_GTrsfModification.hxx:38-120`).
#[derive(Debug, Clone)]
pub struct GTrsfModification {
    /// `myGTrsf`.
    my_gtrsf: GpGTrsf,
    /// `myGScale` (`cxx:47-64`).
    my_g_scale: f64,
}

impl GTrsfModification {
    /// `BRepTools_GTrsfModification(const gp_GTrsf& T)` (`cxx:47-64`).
    pub fn new(trsf: GpGTrsf) -> Self {
        Self {
            my_g_scale: g_scale(&trsf),
            my_gtrsf: trsf,
        }
    }

    /// `GTrsf()` (`cxx:71-74`).
    pub fn gtrsf(&self) -> &GpGTrsf {
        &self.my_gtrsf
    }

    /// Writable `GTrsf()` (`cxx:71-74`).
    pub fn gtrsf_mut(&mut self) -> &mut GpGTrsf {
        &mut self.my_gtrsf
    }

    /// Recompute `myGScale` after mutating the matrix through [`Self::gtrsf_mut`].
    pub fn refresh_scale(&mut self) {
        self.my_g_scale = g_scale(&self.my_gtrsf);
    }
}

/// `BRepTools_GTrsfModification.cxx:47-59`.
fn g_scale(g: &GpGTrsf) -> f64 {
    let mut loc1 = g.value(1, 1).abs().max(g.value(1, 2).abs());
    let loc2 = g.value(2, 1).abs().max(g.value(2, 2).abs());
    let loc3 = g.value(3, 1).abs().max(g.value(3, 2).abs());
    let loc4 = g.value(1, 3).abs().max(g.value(2, 3).abs());
    loc1 = loc1.max(loc2);
    loc1 = loc1.max(loc3.max(loc4));
    loc1.max(g.value(3, 3).abs())
}

fn transform_xyz(g: &GpGTrsf, p: &GpPnt) -> GpPnt {
    let mut xyz = *p.xyz();
    g.transforms(&mut xyz);
    GpPnt::from_xyz(&xyz)
}

fn gtrsf_copy_of(g: &GpGTrsf) -> GpGTrsf {
    // `cxx:88-90` / `cxx:147-149`: vectorial + translation parts only.
    let mut out = GpGTrsf::identity();
    let mat = g.vectorial_part();
    let loc = g.translation_part();
    out.set_vectorial_part(&mat);
    out.set_translation_part(&loc);
    out
}

/// `normalizedVectorialPart` (anonymous namespace in `GTrsfModification.cxx`).
fn normalized_vectorial_part(g: &GpGTrsf, scale: f64) -> GpMat {
    let mut mat = GpMat::new(
        g.value(1, 1),
        g.value(1, 2),
        g.value(1, 3),
        g.value(2, 1),
        g.value(2, 2),
        g.value(2, 3),
        g.value(3, 1),
        g.value(3, 2),
        g.value(3, 3),
    );
    if scale > 0.0 {
        mat = mat.multiply_scalar(1.0 / scale);
    }
    mat
}

/// `normalTransformation` (anonymous namespace in `GTrsfModification.cxx`).
fn normal_transformation(normalized: &GpMat, is_negative: bool) -> GpMat {
    let col1 = normalized.column(1);
    let col2 = normalized.column(2);
    let col3 = normalized.column(3);
    let mut mat = GpMat::from_cols(&col2.crossed(&col3), &col3.crossed(&col1), &col1.crossed(&col2));
    if is_negative {
        mat = mat.multiply_scalar(-1.0);
    }
    mat
}

/// `representationTransformation` (anonymous namespace in `GTrsfModification.cxx`).
fn representation_transformation(
    g: &GpGTrsf,
    source_location: &TopLocLocation,
    target_location: &TopLocLocation,
) -> GpGTrsf {
    let inv_target = target_location
        .transformation()
        .inverted()
        .unwrap_or_else(|_| occt_core::gp::GpTrsf::identity());
    let mut local = GpGTrsf::from_trsf(&inv_target);
    local.multiply(g);
    local.multiply(&GpGTrsf::from_trsf(&source_location.transformation()));
    local
}

fn transform_bspline_surface(mut s: GeomBSplineSurface, g: &GpGTrsf) -> GeomBSplineSurface {
    for row in &mut s.poles {
        for pole in row {
            *pole = transform_xyz(g, pole);
        }
    }
    s
}

fn transform_bezier_surface(mut s: GeomBezierSurface, g: &GpGTrsf) -> GeomBezierSurface {
    let n_u = s.nb_u_poles() as i32;
    let n_v = s.nb_v_poles() as i32;
    for i in 1..=n_u {
        for j in 1..=n_v {
            let slot = ((i as usize) - 1) * (n_v as usize) + (j as usize) - 1;
            let p = s.poles[slot];
            let _ = s.set_pole(i, j, transform_xyz(g, &p));
        }
    }
    s
}

fn transform_bspline_curve(mut c: GeomBSplineCurve, g: &GpGTrsf) -> GeomBSplineCurve {
    for pole in &mut c.poles {
        *pole = transform_xyz(g, pole);
    }
    c
}

fn transform_bezier_curve(mut c: GeomBezierCurve, g: &GpGTrsf) -> GeomBezierCurve {
    for i in 0..c.nb_poles() {
        let p = *c.pole(i);
        c.set_pole(i, transform_xyz(g, &p));
    }
    c
}

impl Modification for GTrsfModification {
    /// `NewSurface` (`cxx:81-133`).
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let surface = GeometryRegistry::global().face_surface(f)?;
        let face = Face::wrap(f.clone())?;
        let tol = BRepTool::face_tolerance(&face) * self.my_g_scale;
        let loc = f.location().clone();
        let gtrsf = gtrsf_copy_of(&self.my_gtrsf);
        // `S = S->Transformed(L.Transformation())` (`cxx:101`).
        let s: Arc<dyn Surface> = Arc::from(surface.transformed(&loc.transformation()));
        let out: Arc<dyn Surface> = if s.is_bspline_surface() {
            let bs = s.osculating_bspline()?;
            Arc::new(transform_bspline_surface(bs, &gtrsf))
        } else if s.is_bezier_surface() {
            let (poles, n_u, n_v) = s.bezier_control_grid()?;
            let mut bez = GeomBezierSurface::new(poles, n_u, n_v).ok()?;
            if let Some((w, u_rat, v_rat)) = s.bezier_weights() {
                bez.adopt_weights(w, u_rat, v_rat);
            }
            Arc::new(transform_bezier_surface(bez, &gtrsf))
        } else {
            panic!("BRepTools_GTrsfModification : Pb no BSpline/Bezier Type Surface");
        };
        Some(NewSurfaceInfo {
            surface: out,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires: false,
            rev_face: self.my_gtrsf.is_negative(),
        })
    }

    /// `NewTriangulation` (`GTrsfModification.cxx` mesh arm).
    fn new_triangulation(&self, f: &TopoShape) -> Option<Arc<Triangulation>> {
        let face = Face::wrap(f.clone())?;
        let tri_src = BRepTool::face_triangulation(&face)?;
        // This port keeps no separate triangulation location on the face; the
        // representation frame is the face location (identity relative loc).
        let a_loc = TopLocLocation::identity();
        let a_gtrsf = representation_transformation(&self.my_gtrsf, &a_loc, f.location());
        let normalized = normalized_vectorial_part(&a_gtrsf, self.my_g_scale);
        let is_negative = normalized.determinant() < 0.0;

        let mut tri = (*tri_src).clone();
        tri.set_deflection(tri.deflection() * self.my_g_scale);
        for p in &mut tri.nodes {
            *p = transform_xyz(&a_gtrsf, p);
        }
        if is_negative {
            // `aTria.Set(aN1, aN3, aN2)` — keep first node, swap the other two.
            for t in &mut tri.triangles {
                std::mem::swap(&mut t.n1, &mut t.n2);
            }
        }
        if let Some(normals) = tri.normals.as_mut() {
            let normal_mat = normal_transformation(&normalized, is_negative);
            for n in normals {
                let mut xyz = GpXyz::new(n.x(), n.y(), n.z());
                xyz.multiply_mat(&normal_mat);
                let scale = xyz.x().abs().max(xyz.y().abs()).max(xyz.z().abs());
                if scale == 0.0 {
                    // Collapsed tangent plane: keep the source normal.
                    continue;
                }
                let xyz = xyz.divide(scale);
                *n = GpPnt::new(xyz.x(), xyz.y(), xyz.z());
            }
        }
        Some(Arc::new(tri))
    }

    /// `NewCurve` (`cxx:140-181`).
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = Edge::wrap(e.clone())?;
        let tol = BRepTool::edge_tolerance(&edge) * self.my_g_scale;
        let gtrsf = gtrsf_copy_of(&self.my_gtrsf);
        let Some((c_in, loc)) = GeometryRegistry::global().edge_curve_with_location(e) else {
            return Some(NewCurveInfo {
                curve: None,
                location: TopLocLocation::identity(),
                tolerance: tol,
            });
        };
        let (first, last) = BRepTool::edge_parameters(&edge);
        // `C = Copy()->Transformed(L.Transformation())` (`cxx:152`).
        let c: Arc<dyn Curve> = Arc::from(c_in.transformed(&loc.transformation()));
        let moved: Arc<dyn Curve> = if c.bspline_poles().is_some() {
            let bs = GeomBSplineCurve::from_parts(
                c.bspline_poles()?.to_vec(),
                c.bspline_weights().map(|w| w.to_vec()),
                c.bspline_knots()?.to_vec(),
                c.nurbs_degree()?,
                c.is_periodic(),
            );
            Arc::new(transform_bspline_curve(bs, &gtrsf))
        } else if let Some(poles) = c.bezier_poles() {
            let bez = if let Some(w) = c.bezier_weights() {
                GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec()).ok()?
            } else {
                GeomBezierCurve::new(poles.to_vec()).ok()?
            };
            Arc::new(transform_bezier_curve(bez, &gtrsf))
        } else {
            panic!("BRepTools_GTrsfModification : Pb no BSpline/Bezier Type Curve");
        };
        let trimmed = Arc::new(GeomTrimmedCurve::new(moved, first, last));
        Some(NewCurveInfo {
            curve: Some(trimmed),
            location: TopLocLocation::identity(),
            tolerance: tol,
        })
    }

    /// `NewPolygon` (`GTrsfModification.cxx` mesh arm).
    fn new_polygon(&self, e: &TopoShape) -> Option<Arc<Polygon3D>> {
        let edge = Edge::wrap(e.clone())?;
        let (poly_src, loc) = BRepTool::edge_polygon3d_with_location(&edge)?;
        let a_gtrsf = representation_transformation(&self.my_gtrsf, &loc, e.location());
        let mut poly = (*poly_src).clone();
        poly.deflection *= self.my_g_scale;
        for p in &mut poly.nodes {
            *p = transform_xyz(&a_gtrsf, p);
        }
        Some(Arc::new(poly))
    }

    /// `NewPolygonOnTriangulation` (`GTrsfModification.cxx` mesh arm): copy only.
    fn new_polygon_on_triangulation(
        &self,
        e: &TopoShape,
        f: &TopoShape,
    ) -> Option<Arc<PolyPolygonOnTriangulation>> {
        let edge = Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let tri = BRepTool::face_triangulation(&face)?;
        let loc = f.location().clone();
        let reversed = e.orientation() == Orientation::Reversed;
        let poly_src = BRepTool::polygon_on_triangulation(&edge, &tri, &loc, reversed)?;
        Some(Arc::new((*poly_src).clone()))
    }

    /// `NewPoint` (`cxx:188-199`).
    fn new_point(&self, v: &TopoShape) -> Option<NewPointInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        let p = BRepTool::vertex_point_world(&vertex);
        let tol = BRepTool::vertex_tolerance(&vertex) * self.my_g_scale;
        Some(NewPointInfo {
            point: transform_xyz(&self.my_gtrsf, &p),
            tolerance: tol,
        })
    }

    /// `NewCurve2d` (`cxx:206-225`): trim only; GTrsf does not touch pcurves.
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<Arc<dyn Curve2d>> {
        let edge = Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let _ = GeometryRegistry::global().face_surface(f)?;
        let (c, f_par, l_par) = curve_on_surface_range(&edge, &face)?;
        Some(Arc::new(Geom2dTrimmedCurve::new(c, f_par, l_par)))
    }

    /// `NewParameter` (`cxx:232-240`).
    fn new_parameter(&self, v: &TopoShape, e: &TopoShape) -> Option<NewParameterInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        let tol = BRepTool::vertex_tolerance(&vertex) * self.my_g_scale;
        let p = BRepTool::parameter_of_vertex(e, v);
        Some(NewParameterInfo {
            parameter: p,
            tolerance: tol,
        })
    }

    /// `Continuity` (`cxx:247-254`).
    fn continuity(
        &self,
        e: &TopoShape,
        f1: &TopoShape,
        f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        let (Some(edge), Some(face1), Some(face2)) = (
            Edge::wrap(e.clone()),
            Face::wrap(f1.clone()),
            Face::wrap(f2.clone()),
        ) else {
            return GeomAbsShape::C0;
        };
        geom_abs_shape_from_u8(crate::tshape_continuity::stored_continuity(
            &edge, &face1, &face2,
        ))
    }
}
