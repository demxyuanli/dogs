//! `ShapeAlgo` package (TKShHealing).
//!
//! `ShapeAlgo_AlgoContainer` is the pluggable algorithm bag used by IGES/STEP
//! transfer (`ShapeAlgo::AlgoContainer()`).

pub mod algo_container;

pub use algo_container::ShapeAlgoAlgoContainer;
