//! `FairCurve` package (`src/ModelingAlgorithms/TKGeomAlgo/FairCurve`): the
//! energy-minimising fair-curve solvers used by the fillet corner builder
//! (`ChFi3d_Builder_CnCrn.cxx:585-676`, `CalculBatten`).
//!
//! Landed: `FairCurve_AnalysisCode`, `FairCurve_BattenLaw`,
//! `FairCurve_DistributionOfEnergy`, `FairCurve_DistributionOfSagging`,
//! `FairCurve_DistributionOfTension`, `FairCurve_DistributionOfJerk`,
//! `FairCurve_Energy`, `FairCurve_EnergyOfBatten`, `FairCurve_EnergyOfMVC`,
//! `FairCurve_Newton`, `FairCurve_Batten`, `FairCurve_MinimalVariation`.
//!
//! UNPORTED (no Rust counterpart yet, do not stub):
//! - `FairCurve_Batten::Dump` (`FairCurve_Batten.cxx:633-691`), a debug stream
//!   helper with no Rust analogue.
//! - `FairCurve_MinimalVariation::Dump` (`FairCurve_MinimalVariation.cxx:531-598`).

pub mod analysis_code;
pub mod batten;
pub mod batten_law;
pub mod distribution_of_energy;
pub mod distribution_of_jerk;
pub mod distribution_of_sagging;
pub mod distribution_of_tension;
pub mod energy;
pub mod energy_of_batten;
pub mod energy_of_mvc;
pub mod minimal_variation;
pub mod newton;

pub use analysis_code::FairCurveAnalysisCode;
pub use batten::Batten;
pub use batten_law::BattenLaw;
pub use distribution_of_energy::SharedPoles;
pub use distribution_of_jerk::DistributionOfJerk;
pub use distribution_of_sagging::DistributionOfSagging;
pub use distribution_of_tension::DistributionOfTension;
pub use energy::Energy;
pub use energy_of_batten::EnergyOfBatten;
pub use energy_of_mvc::EnergyOfMvc;
pub use minimal_variation::MinimalVariation;
pub use newton::FairCurveNewton;
