//! `ShapeUpgrade_ShapeConvertToBezier`
//! (`ShapeUpgrade_ShapeConvertToBezier.cxx`, ~431 lines).

use std::sync::Arc;

use occt_core::gp::GpPnt2d;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::geom_lib_same_range_2d::same_range_2d;
use occt_geom::Curve;
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, TopoShape, Wire};
use crate::shape_extend::{decode_status, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::SharedReShape;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::shape_build_edge::ShapeBuildEdge;
use crate::shhealing::wire_fix::{fix_reorder_wire, fix_shifted_wire};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{edge_vertices, edges_of_wire, faces_of, wires_of_face};

use super::convert_curve2d_to_bezier::ConvertCurve2dToBezier;
use super::convert_curve3d_to_bezier::ConvertCurve3dToBezier;
use super::convert_surface_to_bezier::ConvertSurfaceToBezierBasis;
use super::face_divide::{FaceDivide, SplitSurfaceTool};
use super::fix_small_curves::FixSmallCurves;
use super::shape_divide::ShapeDivide;
use super::wire_divide::WireDivide;

/// `ShapeUpgrade_ShapeConvertToBezier`.
pub struct ShapeConvertToBezier {
    divide: ShapeDivide,
    status: i32,
    level: i32,
    /// `my2dMode` / `my3dMode` / `mySurfaceMode`.
    convert_curve2d: bool,
    convert_curve3d: bool,
    convert_surface: bool,
    line_mode: bool,
    circle_mode: bool,
    conic_mode: bool,
    plane_mode: bool,
    revolution_mode: bool,
    extrusion_mode: bool,
    bspline_mode: bool,
}

impl Default for ShapeConvertToBezier {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeConvertToBezier {
    /// Empty constructor (`ShapeUpgrade_ShapeConvertToBezier.cxx:51-65`).
    pub fn new() -> Self {
        Self {
            divide: ShapeDivide::new(),
            status: SHAPEEXTEND_OK,
            level: 0,
            convert_curve2d: false,
            convert_curve3d: false,
            convert_surface: false,
            line_mode: true,
            circle_mode: true,
            conic_mode: true,
            plane_mode: true,
            revolution_mode: true,
            extrusion_mode: true,
            bspline_mode: true,
        }
    }

    pub fn init(&mut self, shape: &TopoShape) {
        self.divide.init(shape);
        self.status = SHAPEEXTEND_OK;
    }

    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.divide.set_context(ctx);
    }

    pub fn set_convert_curve2d_mode(&mut self, mode: bool) {
        self.convert_curve2d = mode;
    }
    pub fn set_convert_curve3d_mode(&mut self, mode: bool) {
        self.convert_curve3d = mode;
    }
    pub fn set_convert_surface_mode(&mut self, mode: bool) {
        self.convert_surface = mode;
    }
    pub fn set_line_mode(&mut self, mode: bool) {
        self.line_mode = mode;
    }
    pub fn set_circle_mode(&mut self, mode: bool) {
        self.circle_mode = mode;
    }
    pub fn set_conic_mode(&mut self, mode: bool) {
        self.conic_mode = mode;
    }
    pub fn set_plane_mode(&mut self, mode: bool) {
        self.plane_mode = mode;
    }
    pub fn set_revolution_mode(&mut self, mode: bool) {
        self.revolution_mode = mode;
    }
    pub fn set_extrusion_mode(&mut self, mode: bool) {
        self.extrusion_mode = mode;
    }
    pub fn set_bspline_mode(&mut self, mode: bool) {
        self.bspline_mode = mode;
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.divide.set_surface_segment_mode(segment);
    }

    pub fn set_max_tolerance(&mut self, t: f64) {
        self.divide.set_max_tolerance(t);
    }

    pub fn set_min_tolerance(&mut self, t: f64) {
        self.divide.set_min_tolerance(t);
    }

    pub fn set_edge_mode(&mut self, mode: i32) {
        self.divide.set_edge_mode(mode);
    }

    pub fn context(&self) -> &SharedReShape {
        self.divide.context()
    }

    pub fn context_mut(&mut self) -> &mut SharedReShape {
        self.divide.context_mut()
    }

    /// `GetSplitFaceTool` (`cxx:383-416`).
    pub fn get_split_face_tool(&self) -> FaceDivide {
        let mut tool = FaceDivide::new();
        let mut wtool = WireDivide::new();
        if self.convert_curve3d {
            let mut curve3d = ConvertCurve3dToBezier::new();
            curve3d.set_line_mode(self.line_mode);
            curve3d.set_circle_mode(self.circle_mode);
            curve3d.set_conic_mode(self.conic_mode);
            wtool.set_convert_curve3d_tool(curve3d);
        }
        if self.convert_curve2d {
            wtool.set_convert_curve2d_tool(ConvertCurve2dToBezier::new());
        }
        // `ShapeUpgrade_FixSmallBezierCurves` (`cxx:48-218`).
        wtool.set_fix_small_curve_tool(FixSmallCurves::new_bezier());
        tool.set_wire_divide_tool(wtool);
        if self.convert_surface {
            let mut stool = ConvertSurfaceToBezierBasis::new();
            stool.set_plane_mode(self.plane_mode);
            stool.set_revolution_mode(self.revolution_mode);
            stool.set_extrusion_mode(self.extrusion_mode);
            stool.set_bspline_mode(self.bspline_mode);
            tool.set_split_surface_tool(SplitSurfaceTool::Convert(stool));
        }
        tool
    }

    /// `Perform` (`cxx:88-379`), `newContext` default true as in the cxx header.
    pub fn perform(&mut self) -> bool {
        self.perform_with_context(true)
    }

    pub fn perform_with_context(&mut self, new_context: bool) -> bool {
        self.level += 1;
        let mut res = false;

        if self.level == 1 {
            let mut is_new_context = new_context;
            if self.convert_surface {
                let mode2d = self.convert_curve2d;
                let mode3d = self.convert_curve3d;
                self.convert_curve2d = false;
                self.convert_curve3d = false;
                self.install_split_face_tool();
                res = self.divide.perform(is_new_context);
                is_new_context = false;
                if let Some(r) = self.divide.result().cloned() {
                    self.divide.set_shape(r);
                }
                self.convert_curve2d = mode2d;
                self.convert_curve3d = mode3d;
            }
            if self.convert_curve2d || self.convert_curve3d {
                let mode_s = self.convert_surface;
                self.convert_surface = false;
                self.install_split_face_tool();
                res = self.divide.perform(is_new_context);
                self.convert_surface = mode_s;
            }
        } else {
            self.install_split_face_tool();
            res = self.divide.perform(new_context);
        }

        // Post-process Bezier Segment/Range + pole merge (`cxx:124-374`).
        if self.level == 1 {
            self.postprocess_bezier_ranges();
        }

        self.status = self.divide.status_bits();
        self.level -= 1;
        res
    }

    /// `cxx:124-374`: Bezier edges whose range is not `[0,1]` are Segment'ed,
    /// re-ranged to `[0,1]`, and adjacent pcurve poles are merged.
    fn postprocess_bezier_ranges(&mut self) {
        let Some(result) = self.divide.result().cloned() else {
            return;
        };
        let preci = PCONFUSION;
        let sbe = ShapeBuildEdge;
        let reg = GeometryRegistry::global();

        for mut face in faces_of(&result) {
            face.0.set_orientation(Orientation::Forward);
            let Some(surf) = BRepTool::face_surface(&face) else {
                continue;
            };
            for mut wire in wires_of_face(&face) {
                let _ = fix_reorder_wire(&wire, &face);
                let _ = fix_shifted_wire(&wire, &face);
                let edges = edges_of_wire(&wire);
                let nb = edges.len();
                if nb == 0 {
                    continue;
                }
                for i in 0..nb {
                    let edge = &edges[i];
                    // --- 3d Bezier (`cxx:149-185`) ---
                    if let Some((c3d, first, last)) = ShapeAnalysisEdge::curve3d(edge) {
                        if let Some(mut bezier) = clone_bezier3d(c3d.as_ref()) {
                            let (v1, v2) = edge_vertices(edge);
                            if first != 0.0 || last != 1.0 {
                                if first > preci || last < 1.0 - preci {
                                    bezier.segment(first, last);
                                    let arc: Arc<dyn Curve> = Arc::new(bezier.clone());
                                    reg.set_edge_curve3d(&edge.0, arc, 0.0);
                                }
                                sbe.set_range3d(edge, 0.0, 1.0);
                            }
                            // Pole merge against vertices (`cxx:164-179`).
                            let p1 = bezier.d0(first);
                            let p2 = bezier.d0(last);
                            if let Some(ref v1) = v1 {
                                let p1v = BRepTool::vertex_point(v1);
                                if p1.distance(&p1v) > CONFUSION {
                                    bezier.set_pole(0, p1v);
                                }
                            }
                            if let Some(ref v2) = v2 {
                                let p2v = BRepTool::vertex_point(v2);
                                if p2.distance(&p2v) > CONFUSION {
                                    let last_i = bezier.nb_poles().saturating_sub(1);
                                    bezier.set_pole(last_i, p2v);
                                }
                            }
                            let arc: Arc<dyn Curve> = Arc::new(bezier);
                            reg.set_edge_curve3d(&edge.0, arc, 0.0);
                        } else if self.convert_curve2d {
                            reg.set_same_range(&edge.0, true);
                        }
                    }

                    // --- 2d Bezier on face (`cxx:186-247`) ---
                    let Some((c2d, mut first, mut last)) = pcurve_raw(edge, &face) else {
                        continue;
                    };
                    if !c2d.is_bezier2d() {
                        continue;
                    }
                    let is_seam = BRepTool::is_closed_edge_face(edge, &face);
                    let mut bezier = match clone_bezier2d(c2d.as_ref()) {
                        Some(b) => b,
                        None => continue,
                    };
                    let mut bezier_r: Option<Geom2dBezierCurve> = None;
                    let mut c2drev: Option<Arc<dyn Curve2d>> = None;
                    if is_seam {
                        let mut tmp = edge.clone();
                        tmp.0.reverse();
                        if let Some((cr, fr, lr)) = pcurve_raw(&tmp, &face) {
                            first = fr;
                            last = lr;
                            if cr.is_bezier2d() {
                                bezier_r = clone_bezier2d(cr.as_ref());
                            }
                            c2drev = Some(cr);
                        }
                    }

                    let mut new_curve: Option<Arc<dyn Curve2d>> = None;
                    let mut new_rev: Option<Arc<dyn Curve2d>> = None;
                    if first != 0.0 || last != 1.0 {
                        if first > preci || last < 1.0 - preci {
                            bezier.segment(first, last);
                            new_curve = Some(Arc::new(bezier.clone()) as Arc<dyn Curve2d>);
                            if is_seam {
                                if let Some(ref mut br) = bezier_r {
                                    br.segment(first, last);
                                    new_rev = Some(Arc::new(br.clone()) as Arc<dyn Curve2d>);
                                } else if let Some(ref cr) = c2drev {
                                    if let Ok(nr) =
                                        same_range_2d(preci, cr, first, last, 0.0, 1.0)
                                    {
                                        new_rev = Some(nr);
                                    }
                                }
                                if let (Some(nc), Some(nr)) = (new_curve.clone(), new_rev.clone()) {
                                    let (c1, c2) = if edge.0.orientation() == Orientation::Forward {
                                        (nc, nr)
                                    } else {
                                        (nr, nc)
                                    };
                                    reg.set_edge_pcurves_on_surface(
                                        &edge.0,
                                        &surf,
                                        vec![c1, c2],
                                        0.0,
                                    );
                                }
                            } else if let Some(nc) = new_curve.clone() {
                                reg.update_edge_pcurve_on_surface(
                                    &edge.0,
                                    &surf,
                                    Some(nc),
                                    0.0,
                                );
                            }
                        }
                        reg.set_pcurve_range_on_surface(&edge.0, &surf, 0.0, 1.0);
                    }

                    // Adjacent pcurve pole merge (`cxx:249-369`).
                    let edgenext = &edges[if i + 1 == nb { 0 } else { i + 1 }];
                    let Some((c2dn, first2, last2)) = pcurve_raw(edgenext, &face) else {
                        continue;
                    };
                    if !c2dn.is_bezier2d() {
                        continue;
                    }
                    let Some(mut beziernext) = clone_bezier2d(c2dn.as_ref()) else {
                        continue;
                    };
                    let mut first2 = first2;
                    let mut last2 = last2;
                    let mut new_next: Option<Arc<dyn Curve2d>> = None;
                    let mut new_rev_next: Option<Arc<dyn Curve2d>> = None;
                    if first2 != 0.0 || last2 != 1.0 {
                        if first2 > preci || last2 < 1.0 - preci {
                            beziernext.segment(first2, last2);
                            new_next = Some(Arc::new(beziernext.clone()) as Arc<dyn Curve2d>);
                            if is_seam {
                                let mut tmp = edgenext.clone();
                                tmp.0.reverse();
                                if let Some((crn, _, _)) = pcurve_raw(&tmp, &face) {
                                    if let Some(mut brn) = clone_bezier2d(crn.as_ref()) {
                                        brn.segment(first2, last2);
                                        new_rev_next =
                                            Some(Arc::new(brn) as Arc<dyn Curve2d>);
                                    } else if let Ok(nr) = same_range_2d(
                                        preci,
                                        &crn,
                                        first2,
                                        last2,
                                        0.0,
                                        1.0,
                                    ) {
                                        new_rev_next = Some(nr);
                                    }
                                }
                                if let (Some(nn), Some(nr)) =
                                    (new_next.clone(), new_rev_next.clone())
                                {
                                    let (c1, c2) =
                                        if edge.0.orientation() == Orientation::Forward {
                                            (nn, nr)
                                        } else {
                                            (nr, nn)
                                        };
                                    reg.set_edge_pcurves_on_surface(
                                        &edgenext.0,
                                        &surf,
                                        vec![c1, c2],
                                        0.0,
                                    );
                                }
                            } else if let Some(nn) = new_next.clone() {
                                reg.update_edge_pcurve_on_surface(
                                    &edgenext.0,
                                    &surf,
                                    Some(nn),
                                    0.0,
                                );
                            }
                        }
                        reg.set_pcurve_range_on_surface(&edgenext.0, &surf, 0.0, 1.0);
                    }
                    let _ = (new_curve, new_rev, new_next, new_rev_next, first2, last2);

                    // Refresh bezier handles after possible Segment (`cxx:314-369`).
                    let Some(mut bezier) = pcurve_bezier(edge, &face) else {
                        continue;
                    };
                    let Some(mut beziernext) = pcurve_bezier(edgenext, &face) else {
                        continue;
                    };
                    let f1 = bezier.first_parameter();
                    let l1 = bezier.last_parameter();
                    let f2 = beziernext.first_parameter();
                    let l2 = beziernext.last_parameter();
                    let p2d1 = bezier.d0(f1);
                    let p2d2 = bezier.d0(l1);
                    let p2d1next = beziernext.d0(f2);
                    let p2d2next = beziernext.d0(l2);
                    let eo = edge.0.orientation();
                    let eno = edgenext.0.orientation();
                    let mut merged = false;
                    if eo == Orientation::Forward && eno == Orientation::Forward {
                        if p2d2.distance(&p2d1next) > PCONFUSION {
                            let pmid = mid2d(&p2d2, &p2d1next);
                            let li = bezier.nb_poles().saturating_sub(1);
                            bezier.set_pole(li, pmid);
                            beziernext.set_pole(0, pmid);
                            merged = true;
                        }
                    } else if eo == Orientation::Forward && eno == Orientation::Reversed {
                        if p2d2.distance(&p2d2next) > PCONFUSION {
                            let pmid = mid2d(&p2d2, &p2d2next);
                            let li = bezier.nb_poles().saturating_sub(1);
                            let lj = beziernext.nb_poles().saturating_sub(1);
                            bezier.set_pole(li, pmid);
                            beziernext.set_pole(lj, pmid);
                            merged = true;
                        }
                    } else if eo == Orientation::Reversed && eno == Orientation::Forward {
                        if p2d1.distance(&p2d1next) > PCONFUSION {
                            let pmid = mid2d(&p2d1, &p2d1next);
                            bezier.set_pole(0, pmid);
                            beziernext.set_pole(0, pmid);
                            merged = true;
                        }
                    } else if eo == Orientation::Reversed && eno == Orientation::Reversed {
                        if p2d1.distance(&p2d2next) > PCONFUSION {
                            let pmid = mid2d(&p2d1, &p2d2next);
                            let lj = beziernext.nb_poles().saturating_sub(1);
                            bezier.set_pole(0, pmid);
                            beziernext.set_pole(lj, pmid);
                            merged = true;
                        }
                    }
                    if merged {
                        write_pcurve_bezier(edge, &face, &surf, bezier);
                        write_pcurve_bezier(edgenext, &face, &surf, beziernext);
                    }
                }
                let _ = wire;
            }
            let _ = face;
        }
    }

    fn install_split_face_tool(&mut self) {
        let tool = self.get_split_face_tool();
        self.divide.set_split_face_tool(tool);
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    pub fn result(&self) -> Option<&TopoShape> {
        self.divide.result()
    }
}

fn clone_bezier3d(c: &dyn Curve) -> Option<GeomBezierCurve> {
    let poles = c.bezier_poles()?.to_vec();
    match c.bezier_weights() {
        Some(w) => GeomBezierCurve::with_weights(poles, w.to_vec()).ok(),
        None => GeomBezierCurve::new(poles).ok(),
    }
}

fn clone_bezier2d(c: &dyn Curve2d) -> Option<Geom2dBezierCurve> {
    if !c.is_bezier2d() {
        return None;
    }
    let poles = c.poles2d()?;
    match c.bezier_weights2d() {
        Some(w) => Geom2dBezierCurve::rational(poles, w.to_vec()).ok(),
        None => Geom2dBezierCurve::new(poles).ok(),
    }
}

fn pcurve_raw(edge: &Edge, face: &Face) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    crate::boptools_2d::curve_on_surface_oriented(edge, face, false)
}

fn pcurve_bezier(edge: &Edge, face: &Face) -> Option<Geom2dBezierCurve> {
    let (c, _, _) = pcurve_raw(edge, face)?;
    clone_bezier2d(c.as_ref())
}

fn write_pcurve_bezier(
    edge: &Edge,
    face: &Face,
    surf: &Arc<dyn occt_geom::Surface>,
    bezier: Geom2dBezierCurve,
) {
    let reg = GeometryRegistry::global();
    if BRepTool::is_closed_edge_face(edge, face) {
        // Keep the other seam side; replace only the oriented slot by reading
        // both then overwriting the active one.
        if let Some((c, _, _)) = pcurve_raw(edge, face) {
            let mut tmp = edge.clone();
            tmp.0.reverse();
            let other = pcurve_raw(&tmp, face).map(|(c, _, _)| c);
            let arc: Arc<dyn Curve2d> = Arc::new(bezier);
            if let Some(o) = other {
                let (c1, c2) = if edge.0.orientation() == Orientation::Forward {
                    (arc, o)
                } else {
                    (o, arc)
                };
                reg.set_edge_pcurves_on_surface(&edge.0, surf, vec![c1, c2], 0.0);
            } else {
                let _ = c;
                reg.update_edge_pcurve_on_surface(&edge.0, surf, Some(arc), 0.0);
            }
        }
    } else {
        reg.update_edge_pcurve_on_surface(
            &edge.0,
            surf,
            Some(Arc::new(bezier) as Arc<dyn Curve2d>),
            0.0,
        );
    }
}

fn mid2d(a: &GpPnt2d, b: &GpPnt2d) -> GpPnt2d {
    GpPnt2d::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()))
}
