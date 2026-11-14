//! `ShapeAnalysis_CanonicalRecognition`
//! (`ShapeAnalysis_CanonicalRecognition.cxx`, ~1334 lines).

mod get_curve_ls;
mod get_surface;
mod helpers;
mod recognition;

pub use get_surface::ConvType;
pub use recognition::{
    nb_pars_for_curve, nb_pars_for_surf, ShapeAnalysisCanonicalRecognition,
};
