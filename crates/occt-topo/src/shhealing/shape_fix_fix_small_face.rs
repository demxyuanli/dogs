//! `ShapeFix_FixSmallFace` (`ShapeFix_FixSmallFace.cxx`).

use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{GpDir, GpLin, GpPnt, GpVec, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::line::GeomLine;
use occt_geom2d::curve::Curve2d;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface_range;
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Edge, Face, TopoShape, Vertex, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{MapReShape, ReShape, SharedReShape};
use crate::shhealing::geom_lib_same_range;
use crate::shhealing::shape_analysis_check_small_face::ShapeAnalysisCheckSmallFace;
use crate::shhealing::shape_analysis_curve;
use crate::shhealing::shape_fix_edge::ShapeFixEdge;
use crate::shhealing::shape_fix_face::ShapeFixFace;
use crate::shhealing::wire_fix::fix_reorder_wire;
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::{
    children_keep_orientation, edge_vertices, edges_of, edges_of_wire, explorer_shapes, faces_of,
    is_same, vertices_of, wires_of_face,
};

/// `ShapeFix_FixSmallFace` (`ShapeFix_FixSmallFace.hxx`).
pub struct ShapeFixFixSmallFace {
    shape: Option<TopoShape>,
    result: Option<TopoShape>,
    status: i32,
    analyzer: ShapeAnalysisCheckSmallFace,
    context: SharedReShape,
    precision: f64,
}

impl Default for ShapeFixFixSmallFace {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixFixSmallFace {
    /// `ShapeFix_FixSmallFace()` (`ShapeFix_FixSmallFace.cxx` ctor via Root).
    pub fn new() -> Self {
        Self {
            shape: None,
            result: None,
            status: SHAPEEXTEND_OK,
            analyzer: ShapeAnalysisCheckSmallFace::new(),
            context: SharedReShape::new(),
            precision: CONFUSION,
        }
    }

    /// `Init(S)` (`hxx` / cxx Init).
    pub fn init(&mut self, s: &TopoShape) {
        self.shape = Some(s.clone());
        self.result = Some(s.clone());
        let _ = self.context.apply(s);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
        self.analyzer.set_tolerance(preci);
    }

    /// `Perform()` (`ShapeFix_FixSmallFace.cxx` Perform): spot then strip.
    pub fn perform(&mut self) {
        let _ = self.fix_spot_face();
        let _ = self.fix_strip_face(false);
    }

    /// `FixSpotFace` (`ShapeFix_FixSmallFace.cxx:80-135`).
    pub fn fix_spot_face(&mut self) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        let st = shape.shape_type();
        if matches!(
            st,
            ShapeType::Compound
                | ShapeType::CompSolid
                | ShapeType::Solid
                | ShapeType::Shell
                | ShapeType::Face
        ) {
            let mut done = false;
            let preci = self.precision;
            for f in faces_of(&shape) {
                // cxx:93-98: Apply then skip null / non-face.
                let Some(tmp) = self.context.apply_option(&f.0) else {
                    continue;
                };
                let Some(mut ff) = Face::wrap(tmp) else {
                    continue;
                };
                if self.analyzer.check_spot_face(&ff, preci) {
                    let _ = self.replace_vertices_in_case_of_spot(&mut ff, preci);
                    let _ = self.remove_faces_in_case_of_spot(&ff);
                    // cxx:103: assignment, not OR.
                    self.status = SHAPEEXTEND_DONE1;
                    done = true;
                }
            }
            // cxx:107: Apply always after the face walk.
            let mut my_shape = self.context.apply(&shape);
            self.shape = Some(my_shape.clone());
            if done {
                // cxx:111-114: null after Apply returns immediately.
                if my_shape.is_null() {
                    self.result = Some(my_shape.clone());
                    return my_shape;
                }
                // cxx:128: FixShape tail for missing pcurves on replacement edges.
                my_shape = self.fix_shape();
                self.shape = Some(my_shape.clone());
            }
            self.result = Some(my_shape.clone());
            return my_shape;
        }
        shape
    }

    /// `ReplaceVerticesInCaseOfSpot` (`ShapeFix_FixSmallFace.cxx:137-232`).
    ///
    /// `tol` is unused in OCCT (`/*tol*/`); callers pass `Precision()`.
    pub fn replace_vertices_in_case_of_spot(&mut self, face: &mut Face, _tol: f64) -> bool {
        // cxx:148-149: Apply the spot face before the wire / vertex walk.
        if let Some(applied) = self.context.apply_option(&face.0) {
            if let Some(ff) = Face::wrap(applied) {
                *face = ff;
            } else {
                // Applied-null / non-face: OCCT's null Face path returns true.
                return true;
            }
        } else {
            return true;
        }

        // cxx:152-169: protection against faces without wires.
        let mut is_wir = false;
        for child in children_keep_orientation(&face.0) {
            if child.shape_type() != ShapeType::Wire {
                continue;
            }
            if Wire::wrap(child).is_some() {
                is_wir = true;
                break;
            }
        }
        if !is_wir {
            return true;
        }

        // cxx:170-180: accumulate positions and maximal vertex tolerance.
        let mut the_positions = Vec::new();
        let mut the_max_tol = 0.0;
        for v in vertices_of(&face.0) {
            let the_point = BRepTool::vertex_point(&v);
            if the_max_tol <= BRepTool::vertex_tolerance(&v) {
                the_max_tol = BRepTool::vertex_tolerance(&v);
            }
            the_positions.push(*the_point.xyz());
        }

        // cxx:181-192: mean position.
        let mut the_position = GpXyz::zero();
        let the_nb_pos = the_positions.len();
        for pos in &the_positions {
            the_position = the_position.added(pos);
        }
        if the_nb_pos > 1 {
            the_position = the_position.divided(the_nb_pos as f64);
        }

        // cxx:194-204: maximal deviation from the mean, then * 1.00001.
        let mut the_max_dev = 0.0;
        for pos in &the_positions {
            let the_deviation = the_position.subtracted(pos).modulus();
            if the_deviation > the_max_dev {
                the_max_dev = the_deviation;
            }
        }
        the_max_dev *= 1.00001;

        // cxx:206-209: shared vertex at the mean with tol = maxDev + maxTol/2.
        let shared = TopoBuilder::new().make_vertex(
            GpPnt::from_xyz(&the_position),
            the_max_dev + the_max_tol / 2.0,
        );

        // cxx:213-230: orientation-aware Replace of every face vertex.
        for v in vertices_of(&face.0) {
            replace_vertex_oriented(&mut self.context, &v, &shared);
        }
        true
    }

    /// `RemoveFacesInCaseOfSpot` (`ShapeFix_FixSmallFace.cxx:234-244`).
    pub fn remove_faces_in_case_of_spot(&mut self, face: &Face) -> bool {
        // cxx:236-240: remove edges before the face.
        for ed in edges_of(&face.0) {
            self.context.remove(&ed.0);
        }
        self.context.remove(&face.0);
        // UNPORTED: SendWarning(F, Message_Msg("FixAdvFace.FixSpotFace.MSG0")).
        true
    }

    /// `FixStripFace` (`ShapeFix_FixSmallFace.cxx:246-309`).
    pub fn fix_strip_face(&mut self, wasdone: bool) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        let st = shape.shape_type();
        let mut done = wasdone;
        if matches!(
            st,
            ShapeType::Compound
                | ShapeType::CompSolid
                | ShapeType::Solid
                | ShapeType::Shell
                | ShapeType::Face
        ) {
            let preci = self.precision;
            for mut f in faces_of(&shape) {
                // cxx:262-267: Apply then skip null / non-face.
                let Some(applied) = self.context.apply_option(&f.0) else {
                    continue;
                };
                let Some(ff) = Face::wrap(applied) else {
                    continue;
                };
                f = ff;
                if let Some((e1, e2)) = self.analyzer.check_strip_face(&f, preci) {
                    if self.replace_in_case_of_strip(&mut f, &e1, &e2, preci) {
                        self.remove_faces_in_case_of_strip(&f);
                    }
                    // cxx:276-277: DONE2 + done even when Replace returns false.
                    self.status = SHAPEEXTEND_DONE2;
                    done = true;
                }
            }
            let mut my_shape = self.context.apply(&shape);
            self.shape = Some(my_shape.clone());
            // cxx:281-294: drop empty shells after Apply.
            if !my_shape.is_null() {
                for sh in explorer_shapes(&my_shape, ShapeType::Shell) {
                    if faces_of(&sh).is_empty() {
                        self.context.remove(&sh);
                    }
                }
                my_shape = self.context.apply(&my_shape);
                self.shape = Some(my_shape.clone());
                // cxx:296-306: FixShape for missing pcurves on new edges.
                if done {
                    if my_shape.is_null() {
                        self.result = Some(my_shape.clone());
                        return my_shape;
                    }
                    my_shape = self.fix_shape();
                    self.result = Some(my_shape.clone());
                    return my_shape;
                }
            }
            self.result = Some(my_shape.clone());
            return my_shape;
        }
        shape
    }

    /// `ReplaceInCaseOfStrip` (`ShapeFix_FixSmallFace.cxx:312-407`).
    pub fn replace_in_case_of_strip(
        &mut self,
        face: &mut Face,
        e1: &Edge,
        e2: &Edge,
        tol: f64,
    ) -> bool {
        // cxx:317-320: null E1/E2. Port edges are always live TShapes; the
        // `CheckStripFace` Option arm is the null-edge gate at the call site.
        let Some(my_shape) = self.shape.clone() else {
            return false;
        };

        // cxx:324-325: Apply the strip face before adjacent-face search.
        if let Some(applied) = self.context.apply_option(&face.0) {
            if let Some(ff) = Face::wrap(applied) {
                *face = ff;
            }
        } else {
            return false;
        }

        // cxx:326-351: find adjacent faces carrying E1 / E2.
        let mut f1: Option<Face> = None;
        let mut f2: Option<Face> = None;
        for expf in faces_of(&my_shape) {
            let Some(tmp) = self.context.apply_option(&expf.0) else {
                continue;
            };
            let Some(temp_f) = Face::wrap(tmp) else {
                continue;
            };
            if is_same(&temp_f.0, &face.0) {
                continue;
            }
            for temp_e in edges_of(&temp_f.0) {
                if is_same(&temp_e.0, &e1.0) {
                    f1 = Some(temp_f.clone());
                }
                if is_same(&temp_e.0, &e2.0) {
                    f2 = Some(temp_f.clone());
                }
                // cxx:346-349: break once F1 is set (F2 optional in the comment).
                if f1.is_some() {
                    break;
                }
            }
        }

        // cxx:354-357: no adjacent faces — still success (caller removes strip).
        if f1.is_none() && f2.is_none() {
            return true;
        }

        // cxx:358-365: prefer F1; if only F2 exists, swap edge roles.
        let mut e1tmp = e1.clone();
        let mut e2tmp = e2.clone();
        let f1 = if let Some(f1) = f1 {
            f1
        } else {
            e1tmp = e2.clone();
            e2tmp = e1.clone();
            f2.expect("F2 set when F1 is None")
        };

        // cxx:366-371: shared edge on the adjacent face's pcurve.
        let Some(the_shared_edge) =
            self.compute_shared_edge_for_strip_face(face, &e1tmp, &e2tmp, &f1, tol)
        else {
            return false;
        };

        // cxx:372-395: orientation-aware Replace of the two long edges.
        if e1.0.orientation() == Orientation::Reversed {
            self.context.replace(
                &e1tmp.0,
                &the_shared_edge.0.oriented(Orientation::Reversed),
            );
            if face.0.orientation() == f1.0.orientation() {
                self.context.replace(&e2tmp.0, &the_shared_edge.0);
            } else {
                self.context.replace(
                    &e2tmp.0,
                    &the_shared_edge.0.oriented(Orientation::Reversed),
                );
            }
        } else {
            self.context.replace(&e1tmp.0, &the_shared_edge.0);
            if face.0.orientation() == f1.0.orientation() {
                self.context.replace(
                    &e2tmp.0,
                    &the_shared_edge.0.oriented(Orientation::Reversed),
                );
            } else {
                self.context.replace(&e2tmp.0, &the_shared_edge.0);
            }
        }

        // cxx:397-405: Remove short edges that are not the two long ones.
        for shortedge in edges_of(&face.0) {
            if !is_same(&shortedge.0, &e1tmp.0) && !is_same(&shortedge.0, &e2tmp.0) {
                self.context.remove(&shortedge.0);
            }
        }

        true
    }

    /// `RemoveFacesInCaseOfStrip` (`cxx`).
    pub fn remove_faces_in_case_of_strip(&mut self, face: &Face) -> bool {
        self.context.remove(&face.0);
        true
    }

    /// `ComputeSharedEdgeForStripFace` (`ShapeFix_FixSmallFace.cxx:417-673`).
    ///
    /// Returns `None` for OCCT's null `TopoDS_Edge` (not a strip pair).
    pub fn compute_shared_edge_for_strip_face(
        &mut self,
        _f: &Face,
        e1: &Edge,
        e2: &Edge,
        f1: &Face,
        tol: f64,
    ) -> Option<Edge> {
        let builder = TopoBuilder::new();
        let reg = GeometryRegistry::global();

        let (Some(v1), Some(v2)) = edge_vertices(e1) else {
            return None;
        };
        let (Some(v3), Some(v4)) = edge_vertices(e2) else {
            return None;
        };

        let p1 = BRepTool::vertex_point(&v1);
        let p2 = BRepTool::vertex_point(&v3);
        let mut dev = p1.distance(&p2);

        // Empty `MakeVertex` placeholders (`cxx:437-438`); filled or replaced below.
        let mut the_first_ver = Vertex::new();
        let mut the_second_ver = Vertex::new();

        if (dev <= BRepTool::vertex_tolerance(&v1))
            || (dev <= BRepTool::vertex_tolerance(&v3))
            || (dev <= tol)
        {
            // cxx:442-518: V1 pairs with V3, V2 with V4.
            if is_same(&v1.0, &v3.0) {
                the_first_ver = v1.clone();
            } else {
                dev = (dev / 2.0) * 1.0001;
                let the_position = p1.xyz().added(p2.xyz()).divided(2.0);
                let mid = GpPnt::from_xyz(&the_position);
                the_first_ver.set_point(mid);
                reg.raise_vertex_tolerance(&the_first_ver.0, dev);
                replace_vertex_oriented(&mut self.context, &v1, &the_first_ver);
                replace_vertex_oriented(&mut self.context, &v3, &the_first_ver);
            }
            if is_same(&v1.0, &v2.0) || is_same(&v3.0, &v4.0) {
                the_second_ver = the_first_ver.clone();
            } else if !is_same(&v2.0, &v4.0) {
                let p1b = BRepTool::vertex_point(&v2);
                let p2b = BRepTool::vertex_point(&v4);
                let dev_b = p1b.distance(&p2b);
                let the_position = p1b.xyz().added(p2b.xyz()).divided(2.0);
                let mid = GpPnt::from_xyz(&the_position);
                // cxx:487-489: `UpdateVertex` uses raw midpoint distance as tol.
                the_second_ver.set_point(mid);
                reg.raise_vertex_tolerance(&the_second_ver.0, dev_b);
            } else {
                the_second_ver = v2.clone();
            }
            if !is_same(&v2.0, &the_second_ver.0) {
                replace_vertex_oriented(&mut self.context, &v2, &the_second_ver);
                replace_vertex_oriented(&mut self.context, &v4, &the_second_ver);
            }
        } else {
            // cxx:519-607: V1 pairs with V4, V2 with V3.
            let p2b = BRepTool::vertex_point(&v4);
            let mut dev_b = p1.distance(&p2b);
            if (dev_b <= BRepTool::vertex_tolerance(&v1))
                || (dev_b <= BRepTool::vertex_tolerance(&v4))
                || (dev_b <= tol)
            {
                if is_same(&v1.0, &v4.0) {
                    the_first_ver = v1.clone();
                } else {
                    dev_b = (dev_b / 2.0) * 1.0001;
                    let the_position = p1.xyz().added(p2b.xyz()).divided(2.0);
                    let mid = GpPnt::from_xyz(&the_position);
                    the_first_ver.set_point(mid);
                    reg.raise_vertex_tolerance(&the_first_ver.0, dev_b);
                    replace_vertex_oriented(&mut self.context, &v1, &the_first_ver);
                    replace_vertex_oriented(&mut self.context, &v4, &the_first_ver);
                }
                if is_same(&v1.0, &v2.0) || is_same(&v3.0, &v4.0) {
                    the_second_ver = the_first_ver.clone();
                } else if !is_same(&v2.0, &v3.0) {
                    let p1c = BRepTool::vertex_point(&v2);
                    let p2c = BRepTool::vertex_point(&v3);
                    let dev_c = p1c.distance(&p2c);
                    let the_position = p1c.xyz().added(p2c.xyz()).divided(2.0);
                    let mid = GpPnt::from_xyz(&the_position);
                    the_second_ver.set_point(mid);
                    reg.raise_vertex_tolerance(&the_second_ver.0, dev_c);
                } else {
                    the_second_ver = v2.clone();
                }
                if !is_same(&v2.0, &the_second_ver.0) {
                    replace_vertex_oriented(&mut self.context, &v2, &the_second_ver);
                    replace_vertex_oriented(&mut self.context, &v3, &the_second_ver);
                }
            } else {
                // cxx:601-607: not a strip face — null edge.
                return None;
            }
        }

        // cxx:609-612: `theFirstVer.IsNull() || theSecondVer.IsNull()` — both
        // were `MakeVertex`'d above, so this arm is unreachable in OCCT too.

        // cxx:613-672: build the shared edge from E1's 3D curve (+ optional pcurve).
        let mut the_new_edge = Edge::new();
        the_new_edge.0.set_free(true);

        let (f, l) = BRepTool::edge_parameters(e1);
        let mut thenew1: Option<Arc<dyn Curve2d>> = None;
        // Face is always a live wrapper here; OCCT's `F1.IsNull()` arm is the
        // null-handle case the port models by skipping when no COS is stored.
        if let Some((the2dcurve1, fp1, lp1)) = curve_on_surface_range(e1, f1) {
            // cxx:623: exact `fp1 != f && lp1 != l` (not a precision test).
            if fp1 != f && lp1 != l {
                thenew1 = Some(geom_lib_same_range(
                    CONFUSION,
                    the2dcurve1,
                    fp1,
                    lp1,
                    f,
                    l,
                ));
            }
        }

        let tol1 = BRepTool::vertex_tolerance(&the_first_ver);
        let tol2 = BRepTool::vertex_tolerance(&the_second_ver);
        let maxdev = if tol1 <= tol2 { tol2 } else { tol1 };
        reg.raise_vertex_tolerance(&the_first_ver.0, maxdev);
        reg.raise_vertex_tolerance(&the_second_ver.0, maxdev);

        reg.set_same_parameter(&the_new_edge.0, false);
        if let Some(the3dcurve) = BRepTool::edge_curve(e1) {
            let (f2, l2) = BRepTool::edge_parameters(e1);
            reg.set_edge_curve3d(&the_new_edge.0, the3dcurve, maxdev);
            reg.set_edge_range(&the_new_edge.0, f2, l2);
        }
        if let Some(pc) = thenew1 {
            reg.set_edge_pcurve(
                &the_new_edge.0,
                GeometryRegistry::shape_key(&f1.0),
                pc,
            );
            reg.raise_edge_tolerance(&the_new_edge.0, maxdev);
        }

        builder.add(
            &mut the_new_edge.0,
            &the_first_ver.0.oriented(Orientation::Forward),
        );
        builder.add(
            &mut the_new_edge.0,
            &the_second_ver.0.oriented(Orientation::Reversed),
        );
        Some(the_new_edge)
    }

    /// `FixSplitFace` (`ShapeFix_FixSmallFace.cxx:675-707`).
    ///
    /// The `S` argument is unused in OCCT (`/*S*/`); the walk uses `myShape`.
    pub fn fix_split_face(&mut self, _s: &TopoShape) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        let st = shape.shape_type();
        let mut done = false;
        if matches!(
            st,
            ShapeType::Compound
                | ShapeType::CompSolid
                | ShapeType::Solid
                | ShapeType::Shell
                | ShapeType::Face
        ) {
            for mut f in faces_of(&shape) {
                let mut comp = Compound::new();
                if self.split_one_face(&mut f, &mut comp) {
                    done = true;
                    self.context.replace(&f.0, &comp.0);
                }
            }
        }
        if done {
            self.status |= SHAPEEXTEND_DONE3;
        }
        let applied = self.context.apply(&shape);
        self.shape = Some(applied.clone());
        self.result = Some(applied.clone());
        applied
    }

    /// `SplitOneFace` (`ShapeFix_FixSmallFace.cxx:709-918`).
    pub fn split_one_face(&mut self, f: &mut Face, the_splitted_faces: &mut Compound) -> bool {
        let applied = self.context.apply(&f.0);
        if let Some(ff) = Face::wrap(applied) {
            *f = ff;
        }
        let (nbp, _map, all_vert) = self.analyzer.check_splitting_vertices(f);
        if nbp == 0 {
            return false;
        }
        // cxx:724-735: empty / null vertex compound aborts.
        if all_vert.is_empty() {
            return false;
        }
        let v = all_vert[0].clone();
        let vp = BRepTool::vertex_point(&v);
        let builder = TopoBuilder::new();
        let mut the_new_vertex: Option<Vertex> = None;
        let mut the_first_edge: Option<Edge> = None;
        let mut the_second_edge: Option<Edge> = None;
        let mut split_edge_src: Option<Edge> = None;
        let mut proj = vp;

        // cxx:743-809: project V onto a non-incident edge; split that edge.
        for e in edges_of(&f.0) {
            let (v1, v2) = edge_vertices(&e);
            let Some(c3d) = BRepTool::edge_curve(&e) else {
                continue;
            };
            if v1.as_ref().is_some_and(|a| is_same(&a.0, &v.0))
                || v2.as_ref().is_some_and(|a| is_same(&a.0, &v.0))
            {
                continue;
            }
            let (cf, cl) = BRepTool::edge_parameters(&e);
            let vt = BRepTool::vertex_tolerance(&v);
            let pr = shape_analysis_curve::project_range(c3d.as_ref(), &vp, vt * 10.0, cf, cl, true);
            if pr.distance == 0.0 {
                continue;
            }
            if pr.distance <= vt {
                let param = pr.param;
                proj = pr.point;
                let new_v = builder.make_vertex(proj, CONFUSION);
                GeometryRegistry::global().set_vertex(
                    &new_v.0,
                    VertexGeom {
                        point: proj,
                        tolerance: CONFUSION,
                    },
                );
                let (f_par, l_par) = BRepTool::edge_parameters(&e);
                let Some(the3dcurve) = BRepTool::edge_curve(&e) else {
                    continue;
                };
                let mut first_e = builder.make_edge(the3dcurve.clone(), f_par, l_par);
                let mut second_e = builder.make_edge(the3dcurve, f_par, l_par);
                GeometryRegistry::global().set_edge_range(&first_e.0, cf, param);
                GeometryRegistry::global().set_edge_range(&second_e.0, param, cl);

                let (Some(v1), Some(v2)) = (v1, v2) else {
                    continue;
                };
                first_e.0.set_free(true);
                second_e.0.set_free(true);
                if v1.0.orientation() == Orientation::Forward {
                    builder.add(&mut first_e.0, &v1.0);
                    builder.add(&mut first_e.0, &new_v.0.oriented(Orientation::Reversed));
                    builder.add(&mut second_e.0, &new_v.0.oriented(Orientation::Forward));
                    builder.add(&mut second_e.0, &v2.0);
                } else {
                    builder.add(&mut first_e.0, &v2.0);
                    builder.add(&mut first_e.0, &new_v.0.oriented(Orientation::Reversed));
                    builder.add(&mut second_e.0, &new_v.0.oriented(Orientation::Forward));
                    builder.add(&mut second_e.0, &v1.0);
                }

                // cxx:794-806: Replace old edge by a two-edge wire.
                let mut twoedges = Wire::new();
                twoedges.0.set_free(true);
                if e.0.orientation() == Orientation::Forward {
                    builder.add_edge(
                        &mut twoedges,
                        &Edge(first_e.0.oriented(Orientation::Forward)),
                    );
                    builder.add_edge(
                        &mut twoedges,
                        &Edge(second_e.0.oriented(Orientation::Forward)),
                    );
                } else {
                    builder.add_edge(
                        &mut twoedges,
                        &Edge(first_e.0.oriented(Orientation::Reversed)),
                    );
                    builder.add_edge(
                        &mut twoedges,
                        &Edge(second_e.0.oriented(Orientation::Reversed)),
                    );
                }
                self.context.replace(&e.0, &twoedges.0);

                the_new_vertex = Some(new_v);
                the_first_edge = Some(first_e);
                the_second_edge = Some(second_e);
                split_edge_src = Some(e);
                break;
            }
        }

        let Some(the_new_vertex) = the_new_vertex else {
            return false;
        };
        let Some(the_first_edge) = the_first_edge else {
            return false;
        };
        let Some(the_second_edge) = the_second_edge else {
            return false;
        };
        let Some(e) = split_edge_src else {
            return false;
        };

        // cxx:814-824: split edge along the line V -> proj.
        let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(&vp, &proj)) else {
            return false;
        };
        let lin = GpLin::from_pnt_dir(vp, dir);
        let firstparam = clib::line_parameter(&lin, &vp);
        let lastparam = clib::line_parameter(&lin, &proj);
        let the3dc: Arc<dyn occt_geom::Curve> = Arc::new(GeomLine::new(lin));
        let mut the_split_edge = builder.make_edge(the3dc, firstparam, lastparam);
        the_split_edge.0.set_free(true);
        builder.add(
            &mut the_split_edge.0,
            &v.0.oriented(Orientation::Forward),
        );
        builder.add(
            &mut the_split_edge.0,
            &the_new_vertex.0.oriented(Orientation::Reversed),
        );

        // cxx:826-827: FixAddPCurve(theSplitEdge, F, false).
        let mut sfe = ShapeFixEdge::new();
        let _ = sfe.fix_add_pcurve(&the_split_edge, &f.0);

        // cxx:829-837: single outer wire required.
        let wires = wires_of_face(f);
        let Some(wire0) = wires.first() else {
            return false;
        };
        if wires.len() > 1 {
            return false;
        }
        let _ = fix_reorder_wire(wire0, f);
        let mut wireonface = builder.make_wire(&edges_of_wire(wire0));

        // cxx:843-860: replace E with the two half-edges, then FixReorder.
        let mut w1 = Wire::new();
        let mut w2 = Wire::new();
        w1.0.set_free(true);
        w2.0.set_free(true);
        wireonface.0.set_free(true);
        let patch_edges: Vec<Edge> = edges_of_wire(&wireonface);
        for ce in patch_edges {
            if is_same(&ce.0, &e.0) {
                builder.remove(&mut wireonface.0, &ce.0);
                builder.add_edge(
                    &mut wireonface,
                    &Edge(the_first_edge.0.oriented(Orientation::Forward)),
                );
                builder.add_edge(
                    &mut wireonface,
                    &Edge(the_second_edge.0.oriented(Orientation::Forward)),
                );
            }
        }
        let _ = fix_reorder_wire(&wireonface, f);
        wireonface = builder.make_wire(&edges_of_wire(&wireonface));

        // cxx:862-889: walk the ordered wire; insert the split edge at V / newV.
        for ce in edges_of_wire(&wireonface) {
            let thecontrol = if ce.0.orientation() == Orientation::Forward {
                edge_vertices(&ce).1
            } else {
                edge_vertices(&ce).0
            };
            builder.add_edge(&mut w1, &ce);
            if let Some(ref ctrl) = thecontrol {
                if is_same(&ctrl.0, &v.0) {
                    builder.add_edge(
                        &mut w1,
                        &Edge(the_split_edge.0.oriented(Orientation::Forward)),
                    );
                    std::mem::swap(&mut w1, &mut w2);
                }
                if is_same(&ctrl.0, &the_new_vertex.0) {
                    builder.add_edge(
                        &mut w1,
                        &Edge(the_split_edge.0.oriented(Orientation::Reversed)),
                    );
                    std::mem::swap(&mut w1, &mut w2);
                }
            }
        }

        let Some(surf) = BRepTool::face_surface(f) else {
            return false;
        };
        // cxx:895-904: two faces on the same surface, then recurse.
        let f1 = builder.make_face_with_tolerance(surf.clone(), &[w1], CONFUSION);
        let f2 = builder.make_face_with_tolerance(surf, &[w2], CONFUSION);

        let mut f1m = f1;
        let mut f2m = f2;
        if !self.split_one_face(&mut f1m, the_splitted_faces) {
            the_splitted_faces.0.set_free(true);
            builder.add_compound(the_splitted_faces, &f1m.0);
        }
        if !self.split_one_face(&mut f2m, the_splitted_faces) {
            the_splitted_faces.0.set_free(true);
            builder.add_compound(the_splitted_faces, &f2m.0);
        }
        true
    }

    /// `FixFace` (`ShapeFix_FixSmallFace.cxx:920-946`).
    pub fn fix_face(&mut self, f: &Face) -> Face {
        let mut sff = ShapeFixFace::default();
        sff.set_context(self.context.clone());
        sff.init(f);
        let _ = sff.perform();
        // cxx:945: `theFixedFace = sff->Face()` (`myFace`).
        sff.face.unwrap_or_else(|| f.clone())
    }

    /// `FixShape` (`ShapeFix_FixSmallFace.cxx:949-974`).
    pub fn fix_shape(&mut self) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        for f in faces_of(&shape) {
            let Some(tmp) = self.context.apply_option(&f.0) else {
                continue;
            };
            let Some(ff) = Face::wrap(tmp) else {
                continue;
            };
            let new_f = self.fix_face(&ff);
            self.context.replace(&ff.0, &new_f.0);
        }
        let fix_sh = self.context.apply(&shape);
        self.shape = Some(fix_sh.clone());
        fix_sh
    }

    /// `Shape()` (`ShapeFix_FixSmallFace.cxx:976-979`): returns `myShape`.
    pub fn shape(&self) -> TopoShape {
        self.shape
            .clone()
            .or_else(|| self.result.clone())
            .unwrap_or_else(TopoShape::null)
    }

    /// `FixPinFace` (`ShapeFix_FixSmallFace.cxx:981-984`): OCCT body is
    /// `return true;` — no mapEdges walk in the current source.
    pub fn fix_pin_face(&mut self, _f: &mut Face) -> bool {
        true
    }

    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }
}

/// Null-shape helper used when `Init` was never called.
trait NullShape {
    fn null() -> Self;
}

impl NullShape for TopoShape {
    fn null() -> Self {
        TopoShape::new(ShapeType::Shape)
    }
}

/// Re-export for callers that still hold a raw reshape.
#[allow(dead_code)]
pub type FixSmallFaceContext = MapReShape;

/// Spot/strip edge enumeration used by diagnostics.
#[allow(dead_code)]
pub fn face_edges(face: &Face) -> Vec<Edge> {
    edges_of(&face.0)
}

/// Vertex list for spot replacement.
#[allow(dead_code)]
/// `Context()->Replace(V, shared.Oriented(V.Orientation()))` for a strip-face
/// shared vertex (`ShapeFix_FixSmallFace.cxx:458-473` and siblings).
fn replace_vertex_oriented(context: &mut SharedReShape, old: &Vertex, shared: &Vertex) {
    if old.0.orientation() == Orientation::Forward {
        context.replace(&old.0, &shared.0.oriented(Orientation::Forward));
    } else {
        context.replace(&old.0, &shared.0.oriented(Orientation::Reversed));
    }
}

pub fn face_vertices(face: &Face) -> Vec<Vertex> {
    vertices_of(&face.0)
}

/// Explore faces under a free-standing shape.
#[allow(dead_code)]
pub fn shape_faces(shape: &TopoShape) -> Vec<Face> {
    faces_of(shape)
}

/// Explore all face occurrences (including nested).
#[allow(dead_code)]
pub fn explore_faces(shape: &TopoShape) -> Vec<TopoShape> {
    explorer_shapes(shape, ShapeType::Face)
}
