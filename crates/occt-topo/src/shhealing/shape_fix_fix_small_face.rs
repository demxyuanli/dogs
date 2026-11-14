//! `ShapeFix_FixSmallFace` (`ShapeFix_FixSmallFace.cxx`).

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::shape_extend::{decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{MapReShape, ReShape, SharedReShape};
use crate::shhealing::shape_analysis_check_small_face::ShapeAnalysisCheckSmallFace;
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::{edges_of, explorer_shapes, faces_of, is_same, vertices_of};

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

    /// `FixSplitFace` (`cxx`).
    ///
    /// UNPORTED: `SplitOneFace` geometric split (`cxx` SplitOneFace) — recorded
    /// when `CheckSplittingVertices` finds candidates but no face rebuild runs.
    pub fn fix_split_face(&mut self, s: &TopoShape) -> TopoShape {
        for f in faces_of(s) {
            let (nbp, _map, _verts) = self.analyzer.check_splitting_vertices(&f);
            if nbp > 0 {
                // UNPORTED: ShapeFix_FixSmallFace.cxx SplitOneFace rebuild.
            }
        }
        s.clone()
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

    /// `FixPinFace` (`cxx`).
    ///
    /// UNPORTED: pin-face edge replacement map application
    /// (`ShapeFix_FixSmallFace.cxx` FixPinFace body after CheckPinFace).
    pub fn fix_pin_face(&mut self, f: &mut Face) -> bool {
        if self.analyzer.check_pin_face(f, -1.0).is_some() {
            // UNPORTED: mapEdges replace walk.
            return true;
        }
        false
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
