//! `ShapeFix_FixSmallFace` (`ShapeFix_FixSmallFace.cxx`).

use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{GpDir, GpLin, GpPnt, GpVec};
use occt_core::precision::CONFUSION;
use occt_geom::line::GeomLine;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Edge, Face, TopoShape, Vertex, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{MapReShape, ReShape, SharedReShape};
use crate::shhealing::shape_analysis_check_small_face::ShapeAnalysisCheckSmallFace;
use crate::shhealing::shape_analysis_curve;
use crate::shhealing::shape_fix_edge::ShapeFixEdge;
use crate::shhealing::wire_fix::fix_reorder_wire;
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::{
    edge_vertices, edges_of, edges_of_wire, explorer_shapes, faces_of, is_same, vertices_of,
    wires_of_face,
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

    /// `FixSpotFace` (`cxx` FixSpotFace).
    pub fn fix_spot_face(&mut self) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        let faces = faces_of(&shape);
        let mut done = false;
        for f in faces {
            let (stat, spot, spotol) = self.analyzer.is_spot_face(&f, -1.0);
            if stat == 0 {
                continue;
            }
            if self.replace_vertices_in_case_of_spot(&f, spot, spotol) {
                self.remove_faces_in_case_of_spot(&f);
                done = true;
            }
        }
        if done {
            self.status |= SHAPEEXTEND_DONE1;
            let applied = self.context.apply(&shape);
            self.shape = Some(applied.clone());
            self.result = Some(applied.clone());
            applied
        } else {
            shape
        }
    }

    /// `ReplaceVerticesInCaseOfSpot` (`cxx`).
    pub fn replace_vertices_in_case_of_spot(
        &mut self,
        face: &Face,
        spot: GpPnt,
        spotol: f64,
    ) -> bool {
        let mut max_tol = spotol;
        for v in vertices_of(&face.0) {
            max_tol = max_tol.max(BRepTool::vertex_tolerance(&v));
        }
        let shared = TopoBuilder::new().make_vertex(spot, max_tol);
        GeometryRegistry::global().set_vertex(
            &shared.0,
            VertexGeom {
                point: spot,
                tolerance: max_tol,
            },
        );
        for v in vertices_of(&face.0) {
            if !is_same(&v.0, &shared.0) {
                self.context.replace(&v.0, &shared.0);
            }
        }
        true
    }

    /// `RemoveFacesInCaseOfSpot` (`cxx`).
    pub fn remove_faces_in_case_of_spot(&mut self, face: &Face) -> bool {
        self.context.remove(&face.0);
        true
    }

    /// `FixStripFace` (`cxx`).
    pub fn fix_strip_face(&mut self, _wasdone: bool) -> TopoShape {
        let Some(shape) = self.shape.clone() else {
            return TopoShape::null();
        };
        let faces = faces_of(&shape);
        let mut done = false;
        for mut f in faces {
            if let Some((e1, e2)) = self.analyzer.check_strip_face(&f, -1.0) {
                if self.replace_in_case_of_strip(&mut f, &e1, &e2, -1.0) {
                    self.remove_faces_in_case_of_strip(&f);
                    done = true;
                }
            }
        }
        if done {
            self.status |= SHAPEEXTEND_DONE1;
            let applied = self.context.apply(&shape);
            self.shape = Some(applied.clone());
            self.result = Some(applied.clone());
            applied
        } else {
            shape
        }
    }

    /// `ReplaceInCaseOfStrip` (`cxx`).
    pub fn replace_in_case_of_strip(
        &mut self,
        face: &mut Face,
        e1: &Edge,
        e2: &Edge,
        tol: f64,
    ) -> bool {
        let shared = self.compute_shared_edge_for_strip_face(face, e1, e2, face, tol);
        self.context.replace(&e1.0, &shared.0);
        self.context.replace(&e2.0, &shared.0);
        true
    }

    /// `RemoveFacesInCaseOfStrip` (`cxx`).
    pub fn remove_faces_in_case_of_strip(&mut self, face: &Face) -> bool {
        self.context.remove(&face.0);
        true
    }

    /// `ComputeSharedEdgeForStripFace` (`cxx`).
    ///
    /// UNPORTED: full average-edge construction from two strip edges
    /// (`ShapeFix_FixSmallFace.cxx` ComputeSharedEdgeForStripFace body that
    /// builds a new 3D curve); returns `e1` when the strip check already
    /// succeeded so the reshape replace still collapses the pair.
    pub fn compute_shared_edge_for_strip_face(
        &self,
        _f: &Face,
        e1: &Edge,
        _e2: &Edge,
        _f1: &Face,
        _tol: f64,
    ) -> Edge {
        e1.clone()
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

    /// `FixFace` / `FixShape` / `Shape` accessors.
    pub fn fix_face(&mut self, f: &Face) -> Face {
        let mut ff = f.clone();
        let _ = self.analyzer.check_spot_face(&ff, -1.0);
        let _ = self.analyzer.check_strip_face(&ff, -1.0);
        let _ = self.fix_pin_face(&mut ff);
        ff
    }

    pub fn fix_shape(&mut self) -> TopoShape {
        self.perform();
        self.shape()
    }

    pub fn shape(&self) -> TopoShape {
        self.result
            .clone()
            .or_else(|| self.shape.clone())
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
