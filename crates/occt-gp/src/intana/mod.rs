//! Minimal `IntAna` plane helpers needed by `Intf_Tool` 3D conic paths.
//!
//! Mirrors the `IntAna2d` placement in this crate: `occt-geombase` cannot
//! depend on `occt-geom` (cycle through `occt-core`), so the hypr/parab vs
//! plane arms of `IntAna_IntConicQuad` live here.
//!
//! Source: `IntAna_Quadric.cxx` (plane + `NewCoefficients`) and
//! `IntAna_IntConicQuad.cxx` (parabola/hyperbola vs plane/quadric).

mod int_conic_quad;
mod plane_quadric;

pub use int_conic_quad::IntAnaIntConicQuad;
pub use plane_quadric::IntAnaQuadric;
