//! `BRepTools_TrsfModification` (`BRepTools_TrsfModification.hxx:38-146`,
//! `BRepTools_TrsfModification.cxx:42-451`): the `gp_Trsf` driven modification,
//! and the reference implementation of [`Modification`].
//!
//! Geometry frames: the reference asks `BRep_Tool::Surface(F, L)` /
//! `BRep_Tool::Curve(E, L, f, l)` for the geometry **and** its location `L` and
//! transforms it by `L.Transformation().Inverted() * myTrsf * L.Transformation()`
//! (`cxx:85-88`, `cxx:286-289`). This port keeps the geometry of a shape in the
//! shape's own frame, so `L` here is the shape's own [`TopLocLocation`] and that
//! is exactly what is handed back: the modifier then finds
//! `myLoc.Predivided(S.Location())` to be the identity
//! (`BRepTools_Modifier.cxx:261`) and keeps the shape's frame, which is also
//! why the pcurves written by `NewCurve2d` stay valid in it.
//!
//! Mesh arms (`NewTriangulation` / `NewPolygon` / `NewPolygonOnTriangulation`)
//! follow `cxx:95-272` when `myCopyMesh` is true; otherwise they answer the
//! trait default "not modified" (constructor value `false`, `cxx:42-46`).
//! Rebuild writes the polygon results back (`BRepTools_Modifier.cxx:318-332`,
//! `:548-585`).

use std::sync::Arc;

use occt_core::gp::{GpDir, GpPnt2d, GpTrsf, TrsfForm};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::poly::{PolyPolygonOnTriangulation, Polygon3D, Triangulation};
use occt_core::precision::{Precision, PCONFUSION};
use occt_core::toploc::TopLocLocation;
use occt_geom::geom_lib_same_range_2d::same_range_2d;
use occt_geom::g_transform_2d;
use occt_geom::surface_kind::is_plane_type;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::extrema2d::ExtremaExtPC2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface_range;
use crate::shape::{Edge, Face, TopoShape};
use crate::tgeometry::GeometryRegistry;

use super::modification::{
    geom_abs_shape_from_u8, Modification, NewCurveInfo, NewPointInfo, NewParameterInfo,
    NewSurfaceInfo,
};

/// `TopLoc_Location::ScalePrec()` (`TopLoc_Location.hxx:157`).
const SCALE_PREC: f64 = 1.0e-14;

/// `BRepTools_TrsfModification` (`BRepTools_TrsfModification.hxx:38-146`).
#[derive(Debug, Clone)]
pub struct TrsfModification {
    /// `myTrsf` (`BRepTools_TrsfModification.hxx:145`).
    my_trsf: GpTrsf,
    /// `myCopyMesh` (`BRepTools_TrsfModification.hxx:146`).
    my_copy_mesh: bool,
}

impl TrsfModification {
    /// `BRepTools_TrsfModification(const gp_Trsf& T)` (`cxx:42-46`).
    pub fn new(trsf: GpTrsf) -> Self {
        Self { my_trsf: trsf, my_copy_mesh: false }
    }

    /// `Trsf()` (`cxx:51-54`).
    pub fn trsf(&self) -> &GpTrsf {
        &self.my_trsf
    }

    /// `gp_Trsf& Trsf()` (`cxx:51-54`): the reference hands out a writable
    /// reference, so the port exposes the same handle.
    pub fn trsf_mut(&mut self) -> &mut GpTrsf {
        &mut self.my_trsf
    }

    /// `bool& IsCopyMesh()` (`cxx:59-62`) read back.
    pub fn is_copy_mesh(&self) -> bool {
        self.my_copy_mesh
    }

    /// The writable `bool& IsCopyMesh()` (`cxx:59-62`).
    pub fn set_copy_mesh(&mut self, v: bool) {
        self.my_copy_mesh = v;
    }

    /// `LT = L.Transformation().Inverted() * myTrsf * L.Transformation()`
    /// (`cxx:85-88`, `cxx:286-289`).
    fn local_trsf(&self, loc: &TopLocLocation) -> GpTrsf {
        if loc.is_identity() {
            return self.my_trsf.clone();
        }
        let l = loc.transformation();
        let inv = l.inverted().unwrap_or_else(|_| GpTrsf::identity());
        inv.multiplied(&self.my_trsf).multiplied(&l)
    }

    /// `Tol *= std::abs(myTrsf.ScaleFactor())` (`cxx:79-81`, `cxx:283-284`,
    /// `cxx:306-307`, `cxx:321-323`).
    fn scaled(&self, tol: f64) -> f64 {
        tol * self.my_trsf.scale_factor().abs()
    }
}

/// `GeomLib_Tool::Parameter(Curve2d, Point, MaxDist, U)` (`GeomLib_Tool.cxx:143-184`).
fn geom_lib_tool_parameter_2d(curve: &dyn Curve2d, point: &GpPnt2d, max_dist: f64) -> Option<f64> {
    let a_tol = max_dist * max_dist;
    let extrema = ExtremaExtPC2d::new(curve, point);
    if !extrema.is_done() || extrema.nb_ext() == 0 {
        return None;
    }
    let mut i_min = 0usize;
    let mut dist2_min = f64::MAX;
    for i in 1..=extrema.nb_ext() {
        let d = extrema.square_distance(i);
        if d < dist2_min {
            i_min = i;
            dist2_min = d;
        }
    }
    if i_min != 0 && dist2_min <= a_tol {
        Some(extrema.point(i_min).0)
    } else {
        None
    }
}

impl Modification for TrsfModification {
    /// `NewSurface` (`cxx:63-92`).
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        // `S = BRep_Tool::Surface(F, L); if (S.IsNull()) return false;`
        // (`cxx:68-72`).
        let surface = GeometryRegistry::global().face_surface(f)?;
        let face = Face::wrap(f.clone())?;
        // `Tol = BRep_Tool::Tolerance(F) * |ScaleFactor|` (`cxx:79-81`).
        let tol = self.scaled(BRepTool::face_tolerance(&face));
        // `BRep_Tool::Surface(F, L)` reports the face's own location; the port
        // keeps no separate surface location, so this is it.
        let loc = f.location().clone();
        let lt = self.local_trsf(&loc);
        Some(NewSurfaceInfo {
            // `S = S->Transformed(LT)` (`cxx:90`).
            surface: Arc::from(surface.transformed(&lt)),
            location: loc,
            tolerance: tol,
            // `RevWires = false` (`cxx:82`).
            rev_wires: false,
            // `RevFace = myTrsf.IsNegative()` (`cxx:83`).
            rev_face: self.my_trsf.is_negative(),
        })
    }

    /// `NewTriangulation` (`cxx:95-164`).
    fn new_triangulation(&self, f: &TopoShape) -> Option<Arc<Triangulation>> {
        // `cxx:99-102`.
        if !self.my_copy_mesh {
            return None;
        }
        let face = Face::wrap(f.clone())?;
        // `theTriangulation = BRep_Tool::Triangulation(theFace, aLoc)` (`cxx:104-110`).
        let tri_src = BRepTool::face_triangulation(&face)?;
        let loc = f.location().clone();
        let a_trsf = self.local_trsf(&loc);

        // `theTriangulation = theTriangulation->Copy()` (`cxx:118`).
        let mut tri = (*tri_src).clone();
        // `Deflection *= |ScaleFactor|` (`cxx:120`); cached bbox clear is a no-op
        // in this port (no SetCachedMinMax counterpart).
        tri.set_deflection(tri.deflection() * self.my_trsf.scale_factor().abs());

        // Transform 3D nodes with the local trsf (`cxx:121-127`).
        for p in &mut tri.nodes {
            *p = p.transformed(&a_trsf);
        }

        // UV via `Geom_Surface::TransformParameters(..., myTrsf)` (`cxx:128-140`).
        // The port applies the equivalent `ParametricTransformation(myTrsf)`
        // GTrsf2d (same elementary-surface scaling as TransformParameters).
        if let Some(uv) = tri.uv_nodes.as_mut() {
            if let Some(surf) = GeometryRegistry::global().face_surface(f) {
                let uv_trsf = surf.parametric_transformation(&self.my_trsf);
                if uv_trsf.form() != TrsfForm::Identity {
                    for (u, v) in uv.iter_mut() {
                        let p = uv_trsf.transforms(&GpPnt2d::new(*u, *v));
                        *u = p.x();
                        *v = p.y();
                    }
                }
            }
        }

        // Mirror triangles when `ScaleFactor < 0` (`cxx:141-152`).
        if self.my_trsf.scale_factor() < 0.0 {
            for t in &mut tri.triangles {
                std::mem::swap(&mut t.n1, &mut t.n2);
            }
        }

        // Normals with the local trsf (`cxx:153-162`).
        if let Some(normals) = tri.normals.as_mut() {
            for n in normals {
                if let Ok(mut dir) = GpDir::new(n.x(), n.y(), n.z()) {
                    dir.transform(&a_trsf);
                    *n = occt_core::gp::GpPnt::new(dir.x(), dir.y(), dir.z());
                }
            }
        }

        Some(Arc::new(tri))
    }

    /// `NewCurve` (`cxx:276-297`): always `true`; a null curve stays null
    /// (`cxx:291-294` leaves `C` null and only the tolerance/L are written).
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = Edge::wrap(e.clone())?;
        let reg = GeometryRegistry::global();
        // `Tol = BRep_Tool::Tolerance(E) * |ScaleFactor|` (`cxx:283-284`).
        let tol = self.scaled(BRepTool::edge_tolerance(&edge));
        let loc = e.location().clone();
        let lt = self.local_trsf(&loc);
        // `if (!C.IsNull()) C = C->Transformed(LT)` (`cxx:291-294`).
        let curve = reg.edge_curve(e).map(|c| Arc::from(c.transformed(&lt)));
        Some(NewCurveInfo { curve, location: loc, tolerance: tol })
    }

    /// `NewPolygon` (`cxx:168-217`).
    fn new_polygon(&self, e: &TopoShape) -> Option<Arc<Polygon3D>> {
        // `cxx:172-175`.
        if !self.my_copy_mesh {
            return None;
        }
        let edge = Edge::wrap(e.clone())?;
        // `theP = BRep_Tool::Polygon3D(theE, aLoc)` (`cxx:177-182`).
        let (poly_src, loc) = BRepTool::edge_polygon3d_with_location(&edge)?;
        let a_trsf = self.local_trsf(&loc);

        let mut poly = (*poly_src).clone();
        // `cxx:191`.
        poly.deflection *= self.my_trsf.scale_factor().abs();
        // `cxx:192-197`.
        for p in &mut poly.nodes {
            *p = p.transformed(&a_trsf);
        }
        // Parametrization (`cxx:198-216`).
        if poly.params.is_some() {
            if let Some((curve, _)) = BRepTool::edge_curve_with_location(&edge) {
                let reparam = curve.parametric_transformation(&a_trsf);
                if (reparam - 1.0).abs() > PCONFUSION {
                    if let Some(params) = poly.params.as_mut() {
                        for p in params {
                            *p *= reparam;
                        }
                    }
                }
            }
        }
        Some(Arc::new(poly))
    }

    /// `NewPolygonOnTriangulation` (`cxx:221-272`).
    fn new_polygon_on_triangulation(
        &self,
        e: &TopoShape,
        f: &TopoShape,
    ) -> Option<Arc<PolyPolygonOnTriangulation>> {
        // `cxx:227-230`.
        if !self.my_copy_mesh {
            return None;
        }
        let edge = Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        // `aT = BRep_Tool::Triangulation(theF, aLoc)` (`cxx:232-238`).
        let tri = BRepTool::face_triangulation(&face)?;
        let loc = f.location().clone();
        // `theP = BRep_Tool::PolygonOnTriangulation(theE, aT, aLoc)` (`cxx:240-244`):
        // a REVERSED edge selects `PolygonOnTriangulation2` on a closed
        // representation (`BRep_Tool.cxx:738-745`), which is how the seam dual
        // in `Rebuild` (`BRepTools_Modifier.cxx:543-548`) fetches poly2.
        let reversed = e.orientation() == crate::abs::Orientation::Reversed;
        let poly_src = BRepTool::polygon_on_triangulation(&edge, &tri, &loc, reversed)?;
        let mut poly = (*poly_src).clone();
        // `cxx:246`.
        poly.set_deflection(poly.deflection() * self.my_trsf.scale_factor().abs());

        // Transform parametrization (`cxx:248-268`).
        let surf = GeometryRegistry::global().face_surface(f);
        let c2d = curve_on_surface_range(&edge, &face).map(|(c, _, _)| c);
        if let (Some(surf), Some(c2d)) = (surf, c2d) {
            if (self.my_trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC {
                let gtrsf = surf.parametric_transformation(&self.my_trsf);
                if gtrsf.form() != TrsfForm::Identity {
                    // `aNewC2d = GeomLib::GTransform(aC2d, aGTrsf)` (`cxx:258`).
                    let new_c2d = g_transform_2d(&c2d, &gtrsf);
                    if let Some(params) = poly.parameters.as_mut() {
                        for a_param in params.iter_mut() {
                            let mut p2d = c2d.d0(*a_param);
                            let mut xy = *p2d.xy();
                            gtrsf.transforms_xy(&mut xy);
                            p2d = GpPnt2d::from_xy(xy);
                            // `GeomLib_Tool::Parameter` zeros U then may fail
                            // (`GeomLib_Tool.cxx:153`, `:181-183`); cxx still
                            // `SetParameter` with that U (`cxx:265`).
                            *a_param = match &new_c2d {
                                Some(c) => geom_lib_tool_parameter_2d(
                                    c.as_ref(),
                                    &p2d,
                                    poly.deflection,
                                )
                                .unwrap_or(0.0),
                                None => 0.0,
                            };
                        }
                    }
                }
            }
        }

        Some(Arc::new(poly))
    }

    /// `NewPoint` (`cxx:302-309`): the vertex point is already in world
    /// coordinates, so it takes the global `myTrsf`.
    fn new_point(&self, v: &TopoShape) -> Option<NewPointInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        // `P = BRep_Tool::Pnt(V)` (`cxx:304`): `BRep_Tool.cxx:378-386` applies
        // the vertex location.
        let p = BRepTool::vertex_point_world(&vertex);
        // `Tol = BRep_Tool::Tolerance(V) * |ScaleFactor|` (`cxx:306-307`).
        let tol = self.scaled(BRepTool::vertex_tolerance(&vertex));
        // `P.Transform(myTrsf)` (`cxx:308`).
        Some(NewPointInfo { point: p.transformed(&self.my_trsf), tolerance: tol })
    }

    /// `NewCurve2d` (`cxx:313-409`).
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<Arc<dyn Curve2d>> {
        let _ = (new_e, new_f);
        let edge = Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        // `S = BRep_Tool::Surface(F, loc); if (S.IsNull()) return false;`
        // (`cxx:324-330`).
        let surface = GeometryRegistry::global().face_surface(f)?;
        // `GeomAdaptor_Surface GAsurf(S); if Plane return false;` (`cxx:331-335`).
        if is_plane_type(surface.as_ref()) {
            return None;
        }
        // `NewC = BRep_Tool::CurveOnSurface(E, F, f, l)` (`cxx:337-341`).
        let (mut new_c, mut f_par, mut l_par) = curve_on_surface_range(&edge, &face)?;

        // Unwrap trimmed basis (`cxx:348-352`).
        if let Some(basis) = new_c.trimmed_basis() {
            new_c = Arc::from(basis.clone_dyn());
        }

        let fc = new_c.first_parameter();
        let lc = new_c.last_parameter();
        if !new_c.is_periodic() {
            // `cxx:356-377`.
            if fc - f_par > PCONFUSION {
                f_par = fc;
            }
            if l_par - lc > PCONFUSION {
                l_par = lc;
            }
            if (l_par - f_par).abs() < PCONFUSION {
                if (f_par - fc).abs() < PCONFUSION && !Precision::is_infinite(lc) {
                    l_par = lc;
                } else if !Precision::is_infinite(fc) {
                    f_par = fc;
                }
            }
        }

        let mut newf = f_par;
        let mut newl = l_par;
        let scale = self.my_trsf.scale_factor();
        if scale.abs() != 1.0 {
            // `cxx:383-396`.
            new_c = Arc::new(Geom2dTrimmedCurve::new(new_c, f_par, l_par));
            let gtrsf = surface.parametric_transformation(&self.my_trsf);
            if gtrsf.form() != TrsfForm::Identity {
                new_c = g_transform_2d(&new_c, &gtrsf)?;
                newf = new_c.first_parameter();
                newl = new_c.last_parameter();
            }
        }

        // `NewParameter` + `GeomLib::SameRange` (`cxx:399-407`).
        let init_efor = e.oriented(crate::abs::Orientation::Forward);
        let mut f_out = f_par;
        let mut l_out = l_par;
        let (v1, v2) = crate::topo_tools::edge_vertices(&edge);
        if let Some(v) = v1 {
            if let Some(info) = self.new_parameter(&v.0, &init_efor) {
                f_out = info.parameter;
            }
        }
        if let Some(v) = v2 {
            if let Some(info) = self.new_parameter(&v.0, &init_efor) {
                l_out = info.parameter;
            }
        }
        same_range_2d(PCONFUSION, &new_c, newf, newl, f_out, l_out).ok()
    }

    /// `NewParameter` (`cxx:413-437`).
    fn new_parameter(&self, v: &TopoShape, e: &TopoShape) -> Option<NewParameterInfo> {
        // `if (V.IsNull()) return false;` (`cxx:419-422`): an infinite edge may
        // have a null vertex. This port has no null shape (`TopoShape::is_null`
        // is always false), so the test has no counterpart.
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        // `Tol = BRep_Tool::Tolerance(V) * |ScaleFactor|` (`cxx:425-426`).
        let tol = self.scaled(BRepTool::vertex_tolerance(&vertex));
        // `P = BRep_Tool::Parameter(V, E)` (`cxx:427`).
        let mut p = BRepTool::parameter_of_vertex(e, v);
        // `C = BRep_Tool::Curve(E, loc, f, l); if (!C.IsNull())
        //  P = C->TransformedParameter(P, myTrsf);` (`cxx:429-435`): the
        // **global** trsf, unlike the `LT` of the geometry writes.
        if let Some(c) = GeometryRegistry::global().edge_curve(e) {
            p = c.transformed_parameter(p, &self.my_trsf);
        }
        Some(NewParameterInfo { parameter: p, tolerance: tol })
    }

    /// `Continuity` (`cxx:441-451`): `BRep_Tool::Continuity(E, F1, F2)` of the
    /// **source** edge, i.e. the stored regularity representation
    /// (`BRep_Builder::Continuity`, `BRep_Builder.cxx:1012-1021`). The three
    /// `New*` arguments are ignored by the reference.
    fn continuity(
        &self,
        e: &TopoShape,
        f1: &TopoShape,
        f2: &TopoShape,
        new_e: &TopoShape,
        new_f1: &TopoShape,
        new_f2: &TopoShape,
    ) -> GeomAbsShape {
        let _ = (new_e, new_f1, new_f2);
        let (Some(edge), Some(face1), Some(face2)) =
            (Edge::wrap(e.clone()), Face::wrap(f1.clone()), Face::wrap(f2.clone()))
        else {
            return GeomAbsShape::C0;
        };
        geom_abs_shape_from_u8(crate::tshape_continuity::stored_continuity(&edge, &face1, &face2))
    }
}
