//! `ShapeAnalysis_CheckSmallFace` (`ShapeAnalysis_CheckSmallFace.cxx`).

mod helpers;
mod pin;
mod split_vert;
mod spot;
mod strip;
mod twisted;

use crate::shape_extend::{decode_status, SHAPEEXTEND_OK};
use crate::shape::{Vertex, Wire};
/// `ShapeAnalysis_CheckSmallFace` (`ShapeAnalysis_CheckSmallFace.hxx`).
#[derive(Clone)]
pub struct ShapeAnalysisCheckSmallFace {
    status: i32,
    status_spot: i32,
    status_strip: i32,
    status_pin: i32,
    status_twisted: i32,
    status_split_vert: i32,
    status_pin_face: i32,
    status_pin_edges: i32,
    /// `myPrecision` (`hxx:213`).
    precision: f64,
}

impl Default for ShapeAnalysisCheckSmallFace {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisCheckSmallFace {
    /// `ShapeAnalysis_CheckSmallFace()` (`cxx:58-65`).
    pub fn new() -> Self {
        Self {
            status: SHAPEEXTEND_OK,
            status_spot: SHAPEEXTEND_OK,
            status_strip: SHAPEEXTEND_OK,
            status_pin: SHAPEEXTEND_OK,
            status_twisted: SHAPEEXTEND_OK,
            status_split_vert: SHAPEEXTEND_OK,
            status_pin_face: SHAPEEXTEND_OK,
            status_pin_edges: SHAPEEXTEND_OK,
            precision: -1.0,
        }
    }

    /// `SetTolerance(tol)` (`hxx:183`).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.precision = tol;
    }

    /// `Tolerance()` (`hxx:187`).
    pub fn tolerance(&self) -> f64 {
        self.precision
    }

    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }
    pub fn status_spot(&self, s: i32) -> bool {
        decode_status(self.status_spot, s)
    }
    pub fn status_strip(&self, s: i32) -> bool {
        decode_status(self.status_strip, s)
    }
    pub fn status_pin(&self, s: i32) -> bool {
        decode_status(self.status_pin, s)
    }
    pub fn status_twisted(&self, s: i32) -> bool {
        decode_status(self.status_twisted, s)
    }
    pub fn status_split_vert(&self, s: i32) -> bool {
        decode_status(self.status_split_vert, s)
    }
    pub fn status_pin_face(&self, s: i32) -> bool {
        decode_status(self.status_pin_face, s)
    }
    pub fn status_pin_edges(&self, s: i32) -> bool {
        decode_status(self.status_pin_edges, s)
    }
}
/// Re-export Wire for callers that collect free-bound notches.
#[allow(dead_code)]
pub type FreeBoundWire = Wire;

/// Placeholder compound of split vertices (`CheckSplittingVertices` out-arg).
#[allow(dead_code)]
pub type SplitVertexCompound = Vec<Vertex>;

/// Status helpers shared with `ShapeFix_FixSmallFace`.
pub use crate::shape_extend::SHAPEEXTEND_FAIL1;

pub use spot::average_spot_vertex;