//! `TopOpeBRepDS_EXPORT` — the free functions of the classic boolean engine
//! (`FDS_*` / `FUN_ds_*`).
//!
//! Source: `TKBool/TopOpeBRepDS/TopOpeBRepDS_EXPORT.hxx:24-91`,
//! `TopOpeBRepDS_EXPORT.cxx:1-3952`.
//!
//! Ported here: the pure list / interference accessors and the same-domain
//! queries that need no geometry evaluation (`cxx:61-360`, `396-462`,
//! `464-495`, `647-712`, `1874-1995`). The `FUN_ds_completefor*` /
//! `FUN_ds_PURGEforE9` / `FUN_ds_PointToVertex` / `FUN_ds_redusamsha`
//! family lives in [`super::complete_ds`], keyed by its own `.cxx` lines.
//!
//! `FDS_HasSameDomain3d` / `FDS_SIisGIofIofSBAofTofI` /
//! `FUN_ds_hasFEI` / `FUN_ds_ONesd` / `FDS_LOIinfsup` / `FDS_parbefaft` /
//! `FDS_stateEwithF2d` live in the sibling modules re-exported below.
//! `FUN_ds_unkeepEVIonGb1` / `FUN_ds_FEIGb1TO0` stay parked: their only OCCT
//! call sites are commented out (`DSFiller.cxx:768`, `Reducer.cxx:44`).
//!
//! OCCT's `bool(a, b)` output pairs become `Option`/tuple returns, and the
//! `bool FDS_data(it, I, ...)` overload becomes [`fds_data_is_unknown`].


mod data_access;
mod eis_se2;
mod fill_sdm;
mod loi;
mod parameter;
mod same_domain;
mod shape_queries;
mod si_gi;
mod transition_ops;

pub use data_access::*;
pub use eis_se2::*;
pub use fill_sdm::*;
pub use loi::*;
pub use parameter::*;
pub use same_domain::*;
pub use shape_queries::*;
pub use si_gi::*;
pub use transition_ops::*;
// UNPORTED in `TopOpeBRepDS_EXPORT.cxx` (all call sites outside this crate's
// reached packages, or dead in OCCT itself):
// - `FUN_ds_hasFEI` (`:3279-3306`) and `FUN_ds_ONesd` (`:3308-3345`): the only
//   callers are `TopOpeBRepBuild_GridFF.cxx:227/246/281` and
//   `TopOpeBRepBuild_BuilderON.cxx:672`, i.e. the `TopOpeBRepBuild` package.
// - `FUN_ds_unkeepEVIonGb1` (`:3364-3425`) and `FUN_ds_FEIGb1TO0`
//   (`:3647-3774`): their only call sites are commented out in OCCT
//   (`TopOpeBRep_DSFiller.cxx:768`, `TopOpeBRepDS_Reducer.cxx:44`), and the
//   first one's body is itself inside `/* */`.
//
// The `FUN_ds_completefor*` / `FUN_ds_PURGEforE9` / `FUN_ds_redusamsha` /
// `FUN_ds_PointToVertex` / `FUN_ds_complete1dForSESDM` family (`:715-3952`)
// lives in [`super::complete_ds`]; the 1d/2d reduction helpers of
// `TopOpeBRepDS_redu.cxx` live in [`super::redu`].

