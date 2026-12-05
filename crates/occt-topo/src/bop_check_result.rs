//! `BOPAlgo_CheckStatus` and `BOPAlgo_CheckResult` — the faulty-shape record of
//! the Boolean Operations argument checker.
//!
//! Source: `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_CheckStatus.hxx` (35 lines),
//! `BOPAlgo_CheckResult.hxx` (104 lines) and `BOPAlgo_CheckResult.cxx` (117
//! lines), OCCT 8.0.1.
//!
//! `BOPAlgo_CheckResult` is a plain record: two ancestor shapes (object / tool),
//! two lists of faulty sub-shapes, a [`CheckStatus`] and two distance /
//! parameter pairs. It carries no algorithm; it is filled by
//! `BOPAlgo_ArgumentAnalyzer` (`BOPAlgo_ArgumentAnalyzer.cxx:253-952`) and read
//! back through `GetCheckResult()`.
//!
//! | OCCT method (`cxx`)              | Rust method                          |
//! |----------------------------------|--------------------------------------|
//! | `BOPAlgo_CheckResult()` (`:20-27`) | [`CheckResult::new`]               |
//! | `SetShape1` (`:30-33`)           | [`CheckResult::set_shape1`]          |
//! | `AddFaultyShape1` (`:35-38`)     | [`CheckResult::add_faulty_shape1`]   |
//! | `SetShape2` (`:40-43`)           | [`CheckResult::set_shape2`]          |
//! | `AddFaultyShape2` (`:45-48`)     | [`CheckResult::add_faulty_shape2`]   |
//! | `GetShape1` (`:50-53`)           | [`CheckResult::shape1`]              |
//! | `GetShape2` (`:55-58`)           | [`CheckResult::shape2`]              |
//! | `GetFaultyShapes1` (`:60-63`)    | [`CheckResult::faulty_shapes1`]      |
//! | `GetFaultyShapes2` (`:65-68`)    | [`CheckResult::faulty_shapes2`]      |
//! | `SetCheckStatus` (`:70-73`)      | [`CheckResult::set_check_status`]    |
//! | `GetCheckStatus` (`:75-78`)      | [`CheckResult::check_status`]        |
//! | `SetMaxDistance1/2` (`:80-88`)   | [`CheckResult::set_max_distance1`] / [`CheckResult::set_max_distance2`] |
//! | `SetMaxParameter1/2` (`:90-98`)  | [`CheckResult::set_max_parameter1`] / [`CheckResult::set_max_parameter2`] |
//! | `GetMaxDistance1/2` (`:100-108`) | [`CheckResult::max_distance1`] / [`CheckResult::max_distance2`] |
//! | `GetMaxParameter1/2` (`:110-116`)| [`CheckResult::max_parameter1`] / [`CheckResult::max_parameter2`] |
//!
//! # Deviations
//!
//! * `myShape1` / `myShape2` are default-constructed `TopoDS_Shape`s (null
//!   shapes), so the getters return `Option<&TopoShape>`.
//! * `myFaulty1` / `myFaulty2` are `NCollection_List<TopoDS_Shape>`; the port
//!   keeps them as `Vec<TopoShape>` in append order.
//! * The constructor initialises `myStatus = BOPAlgo_CheckUnknown` and all four
//!   doubles to `0.` (`cxx:20-27`), reproduced by [`CheckResult::new`].

use crate::shape::TopoShape;

/// `BOPAlgo_CheckStatus` (`BOPAlgo_CheckStatus.hxx:18-33`) — the kind of fault
/// found on a Boolean Operations argument.
///
/// The discriminants follow the declaration order of the enum, which
/// `BOPAlgo_ArgumentAnalyzer` relies on when it compares a status against
/// `BOPAlgo_CheckUnknown`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum CheckStatus {
    /// `BOPAlgo_CheckUnknown` (`hxx:20`).
    #[default]
    Unknown = 0,
    /// `BOPAlgo_BadType` (`hxx:21`).
    BadType = 1,
    /// `BOPAlgo_SelfIntersect` (`hxx:22`).
    SelfIntersect = 2,
    /// `BOPAlgo_TooSmallEdge` (`hxx:23`).
    TooSmallEdge = 3,
    /// `BOPAlgo_NonRecoverableFace` (`hxx:24`).
    NonRecoverableFace = 4,
    /// `BOPAlgo_IncompatibilityOfVertex` (`hxx:25`).
    IncompatibilityOfVertex = 5,
    /// `BOPAlgo_IncompatibilityOfEdge` (`hxx:26`).
    IncompatibilityOfEdge = 6,
    /// `BOPAlgo_IncompatibilityOfFace` (`hxx:27`).
    IncompatibilityOfFace = 7,
    /// `BOPAlgo_OperationAborted` (`hxx:28`).
    OperationAborted = 8,
    /// `BOPAlgo_GeomAbs_C0` (`hxx:29`).
    GeomAbsC0 = 9,
    /// `BOPAlgo_InvalidCurveOnSurface` (`hxx:30`).
    InvalidCurveOnSurface = 10,
    /// `BOPAlgo_NotValid` (`hxx:31`).
    NotValid = 11,
}

/// `BOPAlgo_CheckResult` (`BOPAlgo_CheckResult.hxx:28-103`) — information about
/// the faulty shapes and faulty types that cannot be processed by Boolean
/// Operations.
#[derive(Debug, Clone, Default)]
pub struct CheckResult {
    /// `myShape1` (`hxx:92`) — ancestor shape (object) for the faulty
    /// sub-shapes.
    shape1: Option<TopoShape>,
    /// `myShape2` (`hxx:93`) — ancestor shape (tool) for the faulty sub-shapes.
    shape2: Option<TopoShape>,
    /// `myStatus` (`hxx:94`).
    status: CheckStatus,
    /// `myFaulty1` (`hxx:95`) — faulty sub-shapes of the object.
    faulty1: Vec<TopoShape>,
    /// `myFaulty2` (`hxx:96`) — faulty sub-shapes of the tool.
    faulty2: Vec<TopoShape>,
    /// `myMaxDist1` (`hxx:97`).
    max_dist1: f64,
    /// `myMaxDist2` (`hxx:98`).
    max_dist2: f64,
    /// `myMaxPar1` (`hxx:99`).
    max_par1: f64,
    /// `myMaxPar2` (`hxx:100`).
    max_par2: f64,
}

impl CheckResult {
    /// Empty constructor (`cxx:20-27`): `myStatus = BOPAlgo_CheckUnknown`, all
    /// four doubles zero, both shapes null and both lists empty.
    pub fn new() -> Self {
        Self {
            shape1: None,
            shape2: None,
            status: CheckStatus::Unknown,
            faulty1: Vec::new(),
            faulty2: Vec::new(),
            max_dist1: 0.0,
            max_dist2: 0.0,
            max_par1: 0.0,
            max_par2: 0.0,
        }
    }

    /// `SetShape1(theShape)` (`cxx:30-33`) — sets the ancestor shape (object)
    /// for the faulty sub-shapes.
    pub fn set_shape1(&mut self, shape: TopoShape) {
        self.shape1 = Some(shape);
    }

    /// `AddFaultyShape1(theShape)` (`cxx:35-38`) — appends a faulty sub-shape
    /// of the object to the list.
    pub fn add_faulty_shape1(&mut self, shape: TopoShape) {
        self.faulty1.push(shape);
    }

    /// `SetShape2(theShape)` (`cxx:40-43`) — sets the ancestor shape (tool) for
    /// the faulty sub-shapes.
    pub fn set_shape2(&mut self, shape: TopoShape) {
        self.shape2 = Some(shape);
    }

    /// `AddFaultyShape2(theShape)` (`cxx:45-48`) — appends a faulty sub-shape
    /// of the tool to the list.
    pub fn add_faulty_shape2(&mut self, shape: TopoShape) {
        self.faulty2.push(shape);
    }

    /// `GetShape1()` (`cxx:50-53`) — the ancestor shape (object) for the
    /// faulties.
    pub fn shape1(&self) -> Option<&TopoShape> {
        self.shape1.as_ref()
    }

    /// `GetShape2()` (`cxx:55-58`) — the ancestor shape (tool) for the
    /// faulties.
    pub fn shape2(&self) -> Option<&TopoShape> {
        self.shape2.as_ref()
    }

    /// `GetFaultyShapes1()` (`cxx:60-63`) — the faulty shapes of the object.
    pub fn faulty_shapes1(&self) -> &[TopoShape] {
        &self.faulty1
    }

    /// `GetFaultyShapes2()` (`cxx:65-68`) — the faulty shapes of the tool.
    pub fn faulty_shapes2(&self) -> &[TopoShape] {
        &self.faulty2
    }

    /// `SetCheckStatus(theStatus)` (`cxx:70-73`) — sets the status of the
    /// faulty.
    pub fn set_check_status(&mut self, status: CheckStatus) {
        self.status = status;
    }

    /// `GetCheckStatus()` (`cxx:75-78`) — the status of the faulty.
    pub fn check_status(&self) -> CheckStatus {
        self.status
    }

    /// `SetMaxDistance1(theDist)` (`cxx:80-83`).
    pub fn set_max_distance1(&mut self, dist: f64) {
        self.max_dist1 = dist;
    }

    /// `SetMaxDistance2(theDist)` (`cxx:85-88`).
    pub fn set_max_distance2(&mut self, dist: f64) {
        self.max_dist2 = dist;
    }

    /// `SetMaxParameter1(thePar)` (`cxx:90-93`).
    pub fn set_max_parameter1(&mut self, par: f64) {
        self.max_par1 = par;
    }

    /// `SetMaxParameter2(thePar)` (`cxx:95-98`).
    pub fn set_max_parameter2(&mut self, par: f64) {
        self.max_par2 = par;
    }

    /// `GetMaxDistance1()` (`cxx:100-103`).
    pub fn max_distance1(&self) -> f64 {
        self.max_dist1
    }

    /// `GetMaxDistance2()` (`cxx:105-108`).
    pub fn max_distance2(&self) -> f64 {
        self.max_dist2
    }

    /// `GetMaxParameter1()` (`cxx:110-113`).
    pub fn max_parameter1(&self) -> f64 {
        self.max_par1
    }

    /// `GetMaxParameter2()` (`cxx:115-117`).
    pub fn max_parameter2(&self) -> f64 {
        self.max_par2
    }
}
