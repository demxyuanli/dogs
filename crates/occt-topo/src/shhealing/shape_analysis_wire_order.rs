//! ShapeAnalysis_WireOrder (`ShapeAnalysis_WireOrder.cxx`).
//!
//! Live `Perform` control flow is [`WireOrder::perform_closed`]
//! (`meshing/wire_order.rs`, OCCT `cxx:205-690`). This type is the OCCT-named
//! shhealing export. The former greedy chain stub is removed.

use crate::meshing::wire_order::{WireOrder, WireOrderMode, WireOrderStatus};
use occt_core::gp::{GpPnt, GpPnt2d, GpXY, GpXyz};
use occt_core::precision::CONFUSION;

/// `ShapeAnalysis_WireOrder` — façade over [`WireOrder`] (TRUE `Perform`).
pub struct ShapeAnalysisWireOrder {
    inner: WireOrder,
    tol: f64,
    /// `IsDone` — true after a non-empty `Perform` allocated `myOrd` (`cxx:694-697`).
    done: bool,
}

impl Default for ShapeAnalysisWireOrder {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisWireOrder {
    /// `ShapeAnalysis_WireOrder::ShapeAnalysis_WireOrder()` (`cxx:32-40`).
    pub fn new() -> Self {
        Self {
            inner: WireOrder::new(),
            tol: CONFUSION,
            done: false,
        }
    }

    /// `ShapeAnalysis_WireOrder(theMode3D, theTolerance, theModeBoth)` (`cxx:44-68`).
    pub fn new_with_mode(mode3d: bool, tolerance: f64, mode_both: bool) -> Self {
        let mut s = Self::new();
        s.set_mode(mode3d, tolerance, mode_both);
        s
    }

    /// `SetMode` (`cxx:72-102`).
    pub fn set_mode(&mut self, mode3d: bool, tolerance: f64, mode_both: bool) {
        self.inner.set_mode(mode3d, tolerance, mode_both);
        self.tol = if tolerance > 0.0 { tolerance } else { 1.0e-8 };
        self.done = false;
    }

    /// `Tolerance` (`cxx:106-109`).
    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    /// `KeepLoopsMode` (`cxx:194-197`). Former misnamed `set_keep_order`.
    pub fn keep_loops_mode(&mut self) -> &mut bool {
        self.inner.keep_loops_mode()
    }

    /// Compatibility setter for `KeepLoopsMode`.
    pub fn set_keep_order(&mut self, keep: bool) {
        *self.inner.keep_loops_mode() = keep;
    }

    /// `Clear` (`cxx:113-119`).
    pub fn clear(&mut self) {
        self.inner.clear();
        self.done = false;
    }

    /// `Add(gp_XY)` Mode2D (`cxx:134-144`).
    pub fn add(&mut self, start: GpXY, end: GpXY) {
        if self.inner_mode() != WireOrderMode::Mode2D {
            return;
        }
        self.inner
            .add_edge(GpPnt2d::new(start.x(), start.y()), GpPnt2d::new(end.x(), end.y()));
    }

    /// `Add(gp_XYZ)` Mode3D (`cxx:123-130`).
    pub fn add_xyz(&mut self, start: GpXyz, end: GpXyz) {
        if self.inner_mode() != WireOrderMode::Mode3D {
            return;
        }
        self.inner.add_edge_xyz(
            GpPnt::new(start.x(), start.y(), start.z()),
            GpPnt::new(end.x(), end.y(), end.z()),
        );
    }

    /// `Add(gp_XYZ, gp_XYZ, gp_XY, gp_XY)` ModeBoth (`cxx:148-160`).
    pub fn add_both(
        &mut self,
        start3d: GpXyz,
        end3d: GpXyz,
        start2d: GpXY,
        end2d: GpXY,
    ) {
        if self.inner_mode() != WireOrderMode::ModeBoth {
            return;
        }
        self.inner.add_edge_both(
            GpPnt::new(start3d.x(), start3d.y(), start3d.z()),
            GpPnt::new(end3d.x(), end3d.y(), end3d.z()),
            GpPnt2d::new(start2d.x(), start2d.y()),
            GpPnt2d::new(end2d.x(), end2d.y()),
        );
    }

    /// `NbEdges` (`cxx:165-168`).
    pub fn nb_edges(&self) -> i32 {
        self.inner.nb_edges() as i32
    }

    /// `Perform(closed)` (`cxx:205-690`) — TRUE control flow via [`WireOrder`].
    ///
    /// OCCT marks `closed` unused; Rust still forwards it so closed-wire callers
    /// can seed `Gap(0)` the same way as `WireOrder::perform_closed`.
    pub fn perform(&mut self, closed: bool) {
        let n = self.inner.nb_edges();
        self.inner.perform_closed(closed);
        // OCCT: empty early-return leaves `myOrd` null => not done (`cxx:210-213`).
        self.done = n > 0;
    }

    /// `IsDone` (`cxx:694-697`).
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// `Status` (`cxx:701-704`) — OCCT integer codes.
    pub fn status(&self) -> i32 {
        match self.inner.status() {
            WireOrderStatus::Same => 0,
            WireOrderStatus::Reordered => 1,
            WireOrderStatus::Reversed => -1,
            WireOrderStatus::Shifted => 3,
        }
    }

    /// `Ordered` (`cxx:708-716`).
    pub fn ordered(&self, idx: i32) -> i32 {
        if idx <= 0 {
            return idx;
        }
        self.inner.ordered(idx as usize)
    }

    /// `Gap(0)` seed (`cxx:746-749`). Non-zero `num` DISTABS path: UNPORTED
    /// (`ShapeAnalysis_WireOrder.cxx:751-757`).
    pub fn gap(&self, num: i32) -> f64 {
        if num == 0 {
            return self.inner.gap();
        }
        // UNPORTED: DISTABS between Ordered(num) and Ordered(num-1) ends
        // (`ShapeAnalysis_WireOrder.cxx:751-757`).
        0.0
    }

    /// `SetChains` — UNPORTED (`ShapeAnalysis_WireOrder.cxx:762-802`).
    pub fn set_chains(&mut self, _gap: f64) {
        // UNPORTED: ShapeAnalysis_WireOrder.cxx:762-802
    }

    /// `NbChains` — UNPORTED (`ShapeAnalysis_WireOrder.cxx:806-809`).
    pub fn nb_chains(&self) -> i32 {
        0
    }

    /// `Chain` — UNPORTED (`ShapeAnalysis_WireOrder.cxx:813-834`).
    pub fn chain(&self, _num: i32, n1: &mut i32, n2: &mut i32) {
        *n1 = 0;
        *n2 = 0;
    }

    /// `SetCouples` — unimplemented in OCCT (`cxx:838-843`).
    pub fn set_couples(&mut self, _gap: f64) {}

    /// `NbCouples` (`cxx:847-850`).
    pub fn nb_couples(&self) -> i32 {
        0
    }

    /// `Couple` (`cxx:854-868`).
    pub fn couple(&self, _num: i32, n1: &mut i32, n2: &mut i32) {
        *n1 = 0;
        *n2 = 0;
    }

    /// Access the underlying production `WireOrder` (TRUE `Perform` owner).
    pub fn as_wire_order(&self) -> &WireOrder {
        &self.inner
    }

    /// Mutable access to the underlying production `WireOrder`.
    pub fn as_wire_order_mut(&mut self) -> &mut WireOrder {
        &mut self.inner
    }

    fn inner_mode(&self) -> WireOrderMode {
        // WireOrder::mode is private; infer from ModeBoth storage / set_mode path.
        // Use perform-path ModeBoth detection: begins2d length matches when ModeBoth.
        // Expose via a thin helper on WireOrder instead.
        self.inner.mode()
    }
}
