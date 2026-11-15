//! Port of `ShapeAnalysis_WireOrder` (TKShHealing, `ShapeAnalysis_WireOrder.cxx`).
//!
//! Orders the edges of a wire into one connected chain, deciding for each edge
//! whether it must be reversed, and reports a status (`Same` / `Reordered` /
//! `Reversed` / `Shifted`). Used by `BRepMesh_ShapeVisitor::addWire` in 2D
//! pcurve mode: every edge contributes its pcurve start/end `(u, v)`, and the
//! chain is grown by snapping the sequence head/tail to the closest free edge.
//! A wire whose pcurves split into several closed loops (a seam traversed
//! twice) is handled by the loop-joining tail of `Perform`.
//!
//! Mode2D / Mode3D / ModeBoth (`ShapeAnalysis_WireOrder::SetMode`). ModeBoth
//! stores dual `myXYZ` + `myXY` endpoints (`cxx:148-160`) and prefers joints
//! that connect in both spaces (`cxx:341-390`).
//!
//! `Perform` (`cxx:205-690`) covers ModeBoth elect, loop split/join,
//! `myKeepLoops` concatenate, and shift-status detection.

use occt_core::gp::{GpPnt, GpPnt2d, GpXY, GpXyz};
use occt_core::precision::{PCONFUSION, REAL_SMALL, SQUARE_CONFUSION};

/// `DISTABS` (`ShapeAnalysis_WireOrder.cxx:170-173`).
fn distabs(v1: &GpXyz, v2: &GpXyz) -> f64 {
    (v1.x() - v2.x()).abs() + (v1.y() - v2.y()).abs() + (v1.z() - v2.z()).abs()
}

/// `gp_XYZ::IsEqual(Other, Tolerance)` (`gp_XYZ.hxx:164-168`) — strict `<`.
pub(crate) fn xyz_is_equal(a: &GpXyz, b: &GpXyz, tol: f64) -> bool {
    (a.x() - b.x()).abs() < tol && (a.y() - b.y()).abs() < tol && (a.z() - b.z()).abs() < tol
}

/// Result status of the order analysis (mirrors `ShapeAnalysis_WireOrder::Status`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WireOrderStatus {
    /// 0 — order unchanged.
    Same,
    /// 1 — some edges reordered (but none reversed).
    Reordered,
    /// -1 — some edges reversed (`ShapeExtend_DONE3`).
    Reversed,
    /// 3 — edges only shifted (a forward/backward rotation).
    Shifted,
}

/// `ShapeAnalysis_WireOrder::ModeType` (`hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WireOrderMode {
    #[default]
    Mode3D,
    Mode2D,
    ModeBoth,
}

fn sq_dist(a: &GpPnt, b: &GpPnt) -> f64 {
    a.square_distance(b)
}

fn sq_dist2d(a: &GpPnt2d, b: &GpPnt2d) -> f64 {
    a.square_distance(b)
}

/// Ordered chain of wire edges. Mode2D stores `(u, v, 0)`; Mode3D stores
/// `FirstVertex` / `LastVertex` (`ShapeAnalysis_WireOrder` `gp_XYZ`).
pub struct WireOrder {
    begins: Vec<GpPnt>,
    ends: Vec<GpPnt>,
    /// ModeBoth 2D endpoints (`myXY`, `cxx:148-160`).
    begins2d: Vec<GpPnt2d>,
    ends2d: Vec<GpPnt2d>,
    mode: WireOrderMode,
    /// `ord[i]` holds the signed edge number at position `i` (1-based `i`):
    /// positive = forward, negative = reversed.
    ord: Vec<i32>,
    status: WireOrderStatus,
    /// Last closed-gap between chain ends (`myGap` seed).
    gap: f64,
    /// `myKeepLoops` (`KeepLoopsMode`, `cxx:519-528`).
    keep_loops: bool,
}

impl WireOrder {
    pub fn new() -> Self {
        Self {
            begins: Vec::new(),
            ends: Vec::new(),
            begins2d: Vec::new(),
            ends2d: Vec::new(),
            mode: WireOrderMode::Mode3D,
            ord: Vec::new(),
            status: WireOrderStatus::Same,
            gap: 0.0,
            keep_loops: false,
        }
    }

    /// `KeepLoopsMode()` (`cxx:176-182` / `hxx`).
    pub fn keep_loops_mode(&mut self) -> &mut bool {
        &mut self.keep_loops
    }

    /// Current `ModeType` (`hxx` private `myMode`).
    pub fn mode(&self) -> WireOrderMode {
        self.mode
    }

    /// `SetMode(theMode3D, theTolerance, theModeBoth)` (`cxx:74-103`) thin arm.
    pub fn set_mode(&mut self, mode3d: bool, _tolerance: f64, mode_both: bool) {
        let new_mode = if mode_both {
            WireOrderMode::ModeBoth
        } else if mode3d {
            WireOrderMode::Mode3D
        } else {
            WireOrderMode::Mode2D
        };
        if self.mode != new_mode {
            self.clear();
        }
        self.mode = new_mode;
    }

    /// `Clear` (`cxx:117-121` family).
    pub fn clear(&mut self) {
        self.begins.clear();
        self.ends.clear();
        self.begins2d.clear();
        self.ends2d.clear();
        self.ord.clear();
        self.status = WireOrderStatus::Same;
        self.gap = 0.0;
    }

    /// Append an edge by its (start, end) 2D points, in natural edge direction.
    /// `CheckOrder(..., mode3d=false)` stores XY as XYZ with Z=0.
    pub fn add_edge(&mut self, begin: GpPnt2d, end: GpPnt2d) {
        self.begins
            .push(GpPnt::new(begin.x(), begin.y(), 0.0));
        self.ends.push(GpPnt::new(end.x(), end.y(), 0.0));
    }

    /// `CheckOrder(..., mode3d=true)`: 3D `FirstVertex` / `LastVertex`.
    pub fn add_edge_xyz(&mut self, begin: GpPnt, end: GpPnt) {
        self.begins.push(begin);
        self.ends.push(end);
    }

    /// `Add(theStart3d, theEnd3d, theStart2d, theEnd2d)` (`cxx:148-160`).
    pub fn add_edge_both(
        &mut self,
        begin3d: GpPnt,
        end3d: GpPnt,
        begin2d: GpPnt2d,
        end2d: GpPnt2d,
    ) {
        if self.mode != WireOrderMode::ModeBoth {
            self.mode = WireOrderMode::ModeBoth;
        }
        self.begins.push(begin3d);
        self.ends.push(end3d);
        self.begins2d.push(begin2d);
        self.ends2d.push(end2d);
    }

    /// Number of loaded edges.
    pub fn nb_edges(&self) -> usize {
        self.begins.len()
    }

    /// Status of the last `perform()`.
    pub fn status(&self) -> WireOrderStatus {
        self.status
    }

    /// `Gap(0)` — chain end-to-end gap after `perform` (`cxx:746-749`).
    pub fn gap(&self) -> f64 {
        self.gap
    }

    /// Signed edge number at chain position `idx` (1-based): positive = forward,
    /// negative = reversed. Identity when `perform()` has not run yet.
    pub fn ordered(&self, idx: usize) -> i32 {
        match self.ord.get(idx.wrapping_sub(1)) {
            Some(&v) if v != 0 => v,
            _ => idx as i32,
        }
    }

    /// `XYZ(theIdx, start, end)` (`cxx:720-724`).
    ///
    /// `theIdx` is a signed original edge number (positive = forward).
    pub fn xyz(&self, idx: i32) -> (GpXyz, GpXyz) {
        let start = self.point_at(idx, true);
        let end = self.point_at(idx, false);
        (*start.xyz(), *end.xyz())
    }

    /// `XY(theIdx, start, end)` (`cxx:728-742`).
    pub fn xy(&self, idx: i32) -> (GpXY, GpXY) {
        if self.mode == WireOrderMode::ModeBoth {
            let e = idx.unsigned_abs() as usize - 1;
            let (b, en) = (self.begins2d[e], self.ends2d[e]);
            let (s, t) = if idx > 0 { (b, en) } else { (en, b) };
            (GpXY::new(s.x(), s.y()), GpXY::new(t.x(), t.y()))
        } else {
            let (s3, e3) = self.xyz(idx);
            (GpXY::new(s3.x(), s3.y()), GpXY::new(e3.x(), e3.y()))
        }
    }

    /// `Gap(num)` for `num != 0` — DISTABS between end of `Ordered(num-1)` and
    /// start of `Ordered(num)` (`cxx:751-757`).
    pub fn gap_at(&self, num: i32) -> f64 {
        if num == 0 {
            return self.gap;
        }
        let nb = self.nb_edges() as i32;
        let n1 = self.ordered(num as usize);
        let n0 = self.ordered(if num == 1 { nb as usize } else { (num - 1) as usize });
        let (_, end0) = self.xyz(n0);
        let (start1, _) = self.xyz(n1);
        distabs(&end0, &start1)
    }

    /// Traversal start (`want_start == true`) or end (`false`) point of the edge
    /// whose signed chain number is `idx` (positive = forward, negative = reversed).
    fn point_at(&self, idx: i32, want_start: bool) -> GpPnt {
        let e = idx.unsigned_abs() as usize - 1;
        let (b, en) = (self.begins[e], self.ends[e]);
        if idx > 0 {
            if want_start { b } else { en }
        } else if want_start {
            en
        } else {
            b
        }
    }

    /// Make the order analysis (`ShapeAnalysis_WireOrder::Perform`).
    ///
    /// `closed` is unused in OCCT (`cxx:205` `/*closed*/`); kept for API parity
    /// with `CheckOrder(..., isClosed, ...)`. When ModeBoth and the chain is
    /// closed, records the end-to-start gap into [`Self::gap`].
    pub fn perform(&mut self) {
        self.perform_closed(false);
    }

    /// `Perform(closed)` (`cxx:205`).
    pub fn perform_closed(&mut self, closed: bool) {
        self.status = WireOrderStatus::Same;
        let n = self.begins.len();
        self.ord = vec![0; n];
        self.gap = 0.0;
        if n == 0 {
            return;
        }

        let tol2 = SQUARE_CONFUSION;
        // `Precision::SquarePConfusion()` (`cxx:241`).
        let tol_p2 = PCONFUSION * PCONFUSION;
        let mode_both = self.mode == WireOrderMode::ModeBoth
            && self.begins2d.len() == n
            && self.ends2d.len() == n;
        let mut is_used = vec![false; n];

        // Chain under construction; signed edge numbers (negative = reversed).
        let mut edge_seq: Vec<i32> = vec![1];
        is_used[0] = true;
        let mut first_pnt = self.begins[0];
        let mut last_pnt = self.ends[0];
        let mut first_pnt2d = if mode_both {
            self.begins2d[0]
        } else {
            GpPnt2d::new(0.0, 0.0)
        };
        let mut last_pnt2d = if mode_both {
            self.ends2d[0]
        } else {
            GpPnt2d::new(0.0, 0.0)
        };
        let mut loops: Vec<Vec<i32>> = Vec::new();

        loop {
            let mut best_joint_type = 3i32;
            let mut best_min = f64::MAX;
            let mut best_edge_num = usize::MAX;
            let mut is_found = false;
            // `isConnected` (`ShapeAnalysis_WireOrder.cxx:250`, `:396-422`): once a
            // ModeBoth 3D∩2D joint is elected, later candidates only compete on
            // joint type among mask joints; the old 3D elect is skipped.
            let mut is_connected = false;

            for i in 0..n {
                if is_used[i] {
                    continue;
                }
                let seq_tail_edge_head = sq_dist(&last_pnt, &self.begins[i]);
                let seq_tail_edge_tail = sq_dist(&last_pnt, &self.ends[i]);
                let seq_head_edge_tail = sq_dist(&first_pnt, &self.ends[i]);
                let seq_head_edge_head = sq_dist(&first_pnt, &self.begins[i]);

                let (tail_join_type, min_to_tail) = if seq_tail_edge_head <= seq_tail_edge_tail {
                    (0i32, seq_tail_edge_head)
                } else {
                    (2i32, seq_tail_edge_tail)
                };
                let (head_joint_type, min_to_head) = if seq_head_edge_tail <= seq_head_edge_head {
                    (1i32, seq_head_edge_tail)
                } else {
                    (3i32, seq_head_edge_head)
                };

                let (mut cur_joint_type, cur_min) =
                    if (min_to_tail - min_to_head).abs() < tol2 {
                        if tail_join_type < head_joint_type {
                            (tail_join_type, min_to_tail)
                        } else {
                            (head_joint_type, min_to_head)
                        }
                    } else if min_to_tail <= min_to_head {
                        (tail_join_type, min_to_tail)
                    } else {
                        (head_joint_type, min_to_head)
                    };

                // ModeBoth full arm (`cxx:341-424`): 3D∩2D mask joints elect by
                // real squared 3D joint distance (`aBestMin3D`); connected
                // candidates `continue` past the generic 3D elect.
                if mode_both {
                    let mut joint_mask3d = 0u8;
                    let mut joint_mask2d = 0u8;
                    if seq_tail_edge_head < tol2 {
                        joint_mask3d |= 1 << 0;
                    }
                    if seq_tail_edge_tail < tol2 {
                        joint_mask3d |= 1 << 2;
                    }
                    if seq_head_edge_tail < tol2 {
                        joint_mask3d |= 1 << 1;
                    }
                    if seq_head_edge_head < tol2 {
                        joint_mask3d |= 1 << 3;
                    }
                    let seq_tail_edge_head2d = sq_dist2d(&last_pnt2d, &self.begins2d[i]);
                    let seq_tail_edge_tail2d = sq_dist2d(&last_pnt2d, &self.ends2d[i]);
                    let seq_head_edge_tail2d = sq_dist2d(&first_pnt2d, &self.ends2d[i]);
                    let seq_head_edge_head2d = sq_dist2d(&first_pnt2d, &self.begins2d[i]);
                    if seq_tail_edge_head2d < tol_p2 {
                        joint_mask2d |= 1 << 0;
                    }
                    if seq_tail_edge_tail2d < tol_p2 {
                        joint_mask2d |= 1 << 2;
                    }
                    if seq_head_edge_tail2d < tol_p2 {
                        joint_mask2d |= 1 << 1;
                    }
                    if seq_head_edge_head2d < tol_p2 {
                        joint_mask2d |= 1 << 3;
                    }
                    let full_mask = joint_mask3d & joint_mask2d;
                    if full_mask != 0 {
                        cur_joint_type = 3;
                        for j in 0..4 {
                            if (full_mask & (1 << j)) != 0 {
                                cur_joint_type = j as i32;
                                break;
                            }
                        }
                        if !is_connected || cur_joint_type < best_joint_type {
                            is_found = true;
                            is_connected = true;
                            best_min = match cur_joint_type {
                                0 => seq_tail_edge_head,
                                1 => seq_head_edge_tail,
                                2 => seq_tail_edge_tail,
                                _ => seq_head_edge_head,
                            };
                            best_joint_type = cur_joint_type;
                            best_edge_num = i;
                        }
                    }
                    if is_connected {
                        continue;
                    }
                }

                if best_min > tol2 || cur_joint_type < best_joint_type {
                    if cur_min < best_min
                        || ((cur_min == best_min || cur_min < tol2)
                            && cur_joint_type < best_joint_type)
                    {
                        is_found = true;
                        best_min = cur_min;
                        best_joint_type = cur_joint_type;
                        best_edge_num = i;
                    }
                }
            }

            if !is_found {
                break;
            }

            let close_dist = sq_dist(&first_pnt, &last_pnt);
            // `ShapeAnalysis_WireOrder.cxx:451`:
            // `if (aBestMin3D <= RealSmall() || aBestMin3D < aCloseDist)`.
            if best_min <= REAL_SMALL || best_min < close_dist {
                match best_joint_type {
                    0 => {
                        edge_seq.push(best_edge_num as i32 + 1);
                        last_pnt = self.ends[best_edge_num];
                        if mode_both {
                            last_pnt2d = self.ends2d[best_edge_num];
                        }
                    }
                    1 => {
                        edge_seq.insert(0, best_edge_num as i32 + 1);
                        first_pnt = self.begins[best_edge_num];
                        if mode_both {
                            first_pnt2d = self.begins2d[best_edge_num];
                        }
                    }
                    2 => {
                        edge_seq.push(-(best_edge_num as i32 + 1));
                        last_pnt = self.begins[best_edge_num];
                        if mode_both {
                            last_pnt2d = self.begins2d[best_edge_num];
                        }
                    }
                    _ => {
                        edge_seq.insert(0, -(best_edge_num as i32 + 1));
                        first_pnt = self.ends[best_edge_num];
                        if mode_both {
                            first_pnt2d = self.ends2d[best_edge_num];
                        }
                    }
                }
            } else {
                // Better to close the current loop and start a new one.
                loops.push(std::mem::take(&mut edge_seq));
                edge_seq = vec![best_edge_num as i32 + 1];
                first_pnt = self.begins[best_edge_num];
                last_pnt = self.ends[best_edge_num];
                if mode_both {
                    first_pnt2d = self.begins2d[best_edge_num];
                    last_pnt2d = self.ends2d[best_edge_num];
                }
            }
            is_used[best_edge_num] = true;
        }
        loops.push(edge_seq);

        // Handling constructed loops (`cxx:517-633`).
        let main_loop = if self.keep_loops {
            // `myKeepLoops` (`cxx:519-528`): concatenate loops in discovery order.
            let mut main = Vec::new();
            for cur in loops {
                main.extend(cur);
            }
            main
        } else {
            // Connect the loops (`cxx:529-632`).
            let mut main_loop = loops.remove(0);
            while !loops.is_empty() {
                let mut min_dist1 = f64::MAX;
                let mut loop_num1 = usize::MAX;
                let mut cur_loop_it1 = 0usize;
                let mut direct1 = false;
                let mut main_loop_it1 = 0usize;

                for (loop_it, cur_loop) in loops.iter().enumerate() {
                    let mut cur_loop_it2 = 0usize;
                    let mut main_loop_it2 = 0usize;
                    let mut direct2 = false;
                    let mut min_dist2 = f64::MAX;
                    let cur_loop_len = cur_loop.len();

                    for cur_edge_it in 0..cur_loop_len {
                        let prev_edge_it =
                            if cur_edge_it == 0 { cur_loop_len - 1 } else { cur_edge_it - 1 };
                        let cur_edge_idx = cur_loop[cur_edge_it];
                        let prev_edge_idx = cur_loop[prev_edge_it];
                        let cur_loop_first = self.point_at(cur_edge_idx, true);
                        let cur_loop_last = self.point_at(prev_edge_idx, false);

                        let mut min_dist3 = f64::MAX;
                        let mut main_loop_it3 = 0usize;
                        let mut direct3 = false;
                        let main_loop_len = main_loop.len();
                        for cur_edge_it2 in 0..main_loop_len {
                            if min_dist3 == 0.0 {
                                break;
                            }
                            let next_edge_it2 = if cur_edge_it2 == main_loop_len - 1 {
                                0
                            } else {
                                cur_edge_it2 + 1
                            };
                            let cur_edge_idx2 = main_loop[cur_edge_it2];
                            let next_edge_idx2 = main_loop[next_edge_it2];
                            let main_loop_first = self.point_at(cur_edge_idx2, false);
                            let main_loop_last = self.point_at(next_edge_idx2, true);

                            let direct_dist = sq_dist(&cur_loop_first, &main_loop_first)
                                + sq_dist(&cur_loop_last, &main_loop_last);
                            // `aReverseDist` is mutated when direct wins (`cxx:586-590`)
                            // so `aDirect3 = (aDirectDist <= aReverseDist)` stays true.
                            let mut reverse_dist = sq_dist(&cur_loop_first, &main_loop_last)
                                + sq_dist(&cur_loop_last, &main_loop_first);
                            let join_dist =
                                if direct_dist < tol2 || direct_dist < 2.0 * reverse_dist {
                                    reverse_dist = direct_dist;
                                    direct_dist
                                } else {
                                    reverse_dist
                                };
                            if join_dist < min_dist3 && (min_dist3 - join_dist).abs() > tol2 {
                                min_dist3 = join_dist;
                                direct3 = direct_dist <= reverse_dist;
                                main_loop_it3 = cur_edge_it2;
                            }
                        }
                        if min_dist3 < min_dist2 && (min_dist2 - min_dist3).abs() > tol2 {
                            min_dist2 = min_dist3;
                            direct2 = direct3;
                            main_loop_it2 = main_loop_it3;
                            cur_loop_it2 = cur_edge_it;
                        }
                    }
                    if min_dist2 < min_dist1 && (min_dist1 - min_dist2).abs() > tol2 {
                        min_dist1 = min_dist2;
                        loop_num1 = loop_it;
                        direct1 = direct2;
                        main_loop_it1 = main_loop_it2;
                        cur_loop_it1 = cur_loop_it2;
                    }
                }

                let loop_to_insert = loops[loop_num1].clone();
                let factor = if direct1 { 1 } else { -1 };
                let insert_len = loop_to_insert.len();
                for i in 0..insert_len {
                    let value_idx = (cur_loop_it1 + i) % insert_len;
                    main_loop.insert(main_loop_it1 + 1 + i, loop_to_insert[value_idx] * factor);
                }
                loops.remove(loop_num1);
            }
            main_loop
        };

        // Assign the result order and derive the status.
        let mut temp_status = 0i32;
        let len = main_loop.len();
        for i in 0..len {
            let val = main_loop[i];
            if (i as i32 + 1) != val && temp_status >= 0 {
                temp_status = if val > 0 { 1 } else { -1 };
            }
            self.ord[i] = val;
        }

        if temp_status == 0 {
            self.status = WireOrderStatus::Same;
            return;
        }

        let l = len as i32;
        let mut is_shift_forward = true;
        let mut is_shift_reverse = true;
        for i in 0..len.saturating_sub(1) {
            let first = main_loop[i];
            let second = main_loop[i + 1];
            if second - first != 1 && !(first == l && second == 1) {
                is_shift_forward = false;
            }
            if first - second != 1 && !(second == l && first == 1) {
                is_shift_reverse = false;
            }
        }
        let first = main_loop[len - 1];
        let second = main_loop[0];
        if second - first != 1 && !(first == l && second == 1) {
            is_shift_forward = false;
        }
        if first - second != 1 && !(second == l && first == 1) {
            is_shift_reverse = false;
        }
        if is_shift_forward || is_shift_reverse {
            temp_status = 3;
        }
        self.status = match temp_status {
            1 => WireOrderStatus::Reordered,
            -1 => WireOrderStatus::Reversed,
            3 => WireOrderStatus::Shifted,
            _ => WireOrderStatus::Same,
        };

        // Closed-wire gap arm: distance between ordered chain ends.
        if closed && !main_loop.is_empty() {
            let first_signed = main_loop[0];
            let last_signed = main_loop[main_loop.len() - 1];
            let start = self.point_at(first_signed, true);
            let end = self.point_at(last_signed, false);
            self.gap = start.distance(&end);
        }
    }
}

impl Default for WireOrder {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pt(x: f64, y: f64) -> GpPnt2d {
        GpPnt2d::new(x, y)
    }

    /// An already-ordered unit square: identity order, no reversal.
    #[test]
    fn ordered_square_is_unchanged() {
        let mut o = WireOrder::new();
        o.add_edge(pt(0.0, 0.0), pt(1.0, 0.0));
        o.add_edge(pt(1.0, 0.0), pt(1.0, 1.0));
        o.add_edge(pt(1.0, 1.0), pt(0.0, 1.0));
        o.add_edge(pt(0.0, 1.0), pt(0.0, 0.0));
        o.perform();
        assert_eq!(o.status(), WireOrderStatus::Same);
        assert_eq!(o.ordered(1), 1);
        assert_eq!(o.ordered(2), 2);
        assert_eq!(o.ordered(3), 3);
        assert_eq!(o.ordered(4), 4);
    }

    /// A shuffled square must be reordered into the connected chain 1→4→2→3.
    #[test]
    fn shuffled_square_is_reordered() {
        // Store the four edges of a unit square out of order.
        // e1: (0,0)-(1,0); e2: (1,0)-(1,1); e3: (1,1)-(0,1); e4: (0,1)-(0,0)
        let mut o = WireOrder::new();
        o.add_edge(pt(0.0, 0.0), pt(1.0, 0.0)); // 1
        o.add_edge(pt(1.0, 1.0), pt(0.0, 1.0)); // 3
        o.add_edge(pt(1.0, 0.0), pt(1.0, 1.0)); // 2
        o.add_edge(pt(0.0, 1.0), pt(0.0, 0.0)); // 4
        o.perform();
        // Reordered (status 1) — the chain 1,2,3,4 maps back to edge numbers
        // 1,3,2,4 in stored order.
        assert_eq!(o.status(), WireOrderStatus::Reordered);
        let ordered: Vec<i32> = (1..=4).map(|i| o.ordered(i)).collect();
        assert_eq!(ordered, vec![1, 3, 2, 4]);
    }

    /// A single edge is its own (trivial) order.
    #[test]
    fn single_edge() {
        let mut o = WireOrder::new();
        o.add_edge(pt(0.0, 0.0), pt(1.0, 1.0));
        o.perform();
        assert_eq!(o.status(), WireOrderStatus::Same);
        assert_eq!(o.ordered(1), 1);
    }

    /// Empty order is a no-op.
    #[test]
    fn empty_order() {
        let mut o = WireOrder::new();
        o.perform();
        assert_eq!(o.nb_edges(), 0);
        assert_eq!(o.status(), WireOrderStatus::Same);
    }
}
