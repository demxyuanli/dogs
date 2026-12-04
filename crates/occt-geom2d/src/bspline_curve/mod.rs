//! 2D B-spline curve (rational and non-rational). Source: `Geom2d_BSplineCurve.hxx`

mod curve;
mod eval;
mod knot_ops;
mod periodic;
#[cfg(test)]
mod tests;

pub use self::curve::Geom2dBSplineCurve;

/// Diagnostic only (`DOGS_BS2D_TIME`): every `Geom2dBSplineCurve::d0` rebuilds
/// the distinct knots/mults and lifts the poles to 3D (`poles_3d`), while OCCT
/// keeps `myKnots` / `myMults` / `myPoles` on the curve. The 2D intersector
/// discretization calls `d0` millions of times, so the rebuild cost is counted
/// here rather than guessed.
pub mod bs_time {
    use std::cell::Cell;
    use std::sync::atomic::{AtomicU64, Ordering};

    pub const TAGS: usize = 16;
    pub const OTHER: usize = 0;
    pub const POLY_NEW: usize = 1;
    pub const POLY_BOX: usize = 2;
    /// `ShapeFix_Face::Perform` first wire round (`ShapeFix_Face.cxx:365-480`).
    pub const FIX_FIRST: usize = 3;
    /// `ShapeFix_Face::Perform` second wire round (`ShapeFix_Face.cxx:516-660`).
    pub const FIX_SECOND: usize = 4;
    /// `ShapeFix_Face::FixMissingSeam` (`ShapeFix_Face.cxx:482-514`).
    pub const FIX_SEAM: usize = 5;
    /// `ShapeFix_Solid::Perform` `CreateSolids` arm (`ShapeFix_Solid.cxx:577-640`).
    pub const CREATE_SOLIDS: usize = 6;
    /// `BRepLib::EncodeRegularity` (`BRepLib.cxx:2428-2536`).
    pub const ENC_REG: usize = 7;
    /// STEP topology translation (`StepToTopoDS_*`).
    pub const STEP_TRANS: usize = 8;
    /// `ShapeFix_Face::FixFaceOrientation` (`ShapeFix_Face.cxx:620-700`).
    pub const FIX_ORIENT: usize = 9;
    /// `FixSelfIntersectingEdge` (`ShapeFix_Wire.cxx:1096-1119`).
    pub const SI_EDGE: usize = 10;
    /// `FixIntersectingEdges` (`ShapeFix_Wire.cxx:1121-1197`).
    pub const SI_ADJ: usize = 11;
    /// `FixSelfIntersectWire` (`ShapeFix_Wire.cxx:1199-1223`).
    pub const SI_TAIL: usize = 12;
    /// `FixNotchedEdges` (`ShapeFix_Wire.cxx:641-...`).
    pub const NOTCHED: usize = 13;

    pub(super) static N: [AtomicU64; TAGS] = [const { AtomicU64::new(0) }; TAGS];
    pub(super) static T: [AtomicU64; TAGS] = [const { AtomicU64::new(0) }; TAGS];
    pub(super) static POLES: AtomicU64 = AtomicU64::new(0);
    pub(super) static KNOTS: AtomicU64 = AtomicU64::new(0);
    /// `d0` sub-stages: `eval_span` (distinct-knots rebuild + locate),
    /// `poles_3d` materialization, and the `BSplCLib` evaluation itself.
    pub(super) static T_SPAN: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_POLES3D: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_EVAL: AtomicU64 = AtomicU64::new(0);

    thread_local! {
        static TAG: Cell<usize> = const { Cell::new(OTHER) };
    }

    /// Restores the previous caller tag when dropped.
    pub struct Scope(usize);

    impl Drop for Scope {
        fn drop(&mut self) {
            TAG.with(|t| t.set(self.0));
        }
    }

    pub fn scope(tag: usize) -> Scope {
        let old = TAG.with(|t| t.replace(tag));
        Scope(old)
    }

    /// `Some(scope)` when the diagnostic is on, so a caller can write
    /// `let _bs = bs_time::enter(tag);` without paying for it otherwise.
    pub fn enter(tag: usize) -> Option<Scope> {
        if on() {
            Some(scope(tag))
        } else {
            None
        }
    }

    pub fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("DOGS_BS2D_TIME").is_some())
    }

    #[inline]
    pub(super) fn record(t: std::time::Instant, nb_poles: usize, nb_knots: usize) {
        let tag = TAG.with(|x| x.get());
        N[tag].fetch_add(1, Ordering::Relaxed);
        T[tag].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        POLES.fetch_add(nb_poles as u64, Ordering::Relaxed);
        KNOTS.fetch_add(nb_knots as u64, Ordering::Relaxed);
    }

    #[inline]
    pub(super) fn record_sub(
        t0: std::time::Instant,
        t1: std::time::Instant,
        t2: std::time::Instant,
    ) {
        T_SPAN.fetch_add(
            (t1 - t0).as_nanos() as u64,
            Ordering::Relaxed,
        );
        T_POLES3D.fetch_add(
            (t2 - t1).as_nanos() as u64,
            Ordering::Relaxed,
        );
        T_EVAL.fetch_add(t2.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }

    const NAMES: [&str; TAGS] = [
        "other",
        "poly_new",
        "poly_box",
        "fix_first",
        "fix_second",
        "fix_seam",
        "create_solids",
        "enc_reg",
        "step_trans",
        "fix_orient",
        "si_edge",
        "si_adj",
        "si_tail",
        "notched",
        "tag14",
        "tag15",
    ];

    pub(super) fn dump() {
        if !on() {
            return;
        }
        let tot: u64 = N.iter().map(|c| c.load(Ordering::Relaxed)).sum();
        let secs: f64 = T.iter().map(|c| c.load(Ordering::Relaxed)).sum::<u64>() as f64 / 1e9;
        eprintln!(
            "DOGS_BS2D d0={} {:.2}s poles={} knots={} per_call={:.0}ns",
            tot,
            secs,
            POLES.load(Ordering::Relaxed),
            KNOTS.load(Ordering::Relaxed),
            if tot > 0 { secs * 1e9 / tot as f64 } else { 0.0 }
        );
        eprintln!(
            "DOGS_BS2D span={:.2}s poles3d={:.2}s eval={:.2}s",
            T_SPAN.load(Ordering::Relaxed) as f64 / 1e9,
            T_POLES3D.load(Ordering::Relaxed) as f64 / 1e9,
            T_EVAL.load(Ordering::Relaxed) as f64 / 1e9
        );
        for i in 0..TAGS {
            let n = N[i].load(Ordering::Relaxed);
            if n != 0 {
                eprintln!(
                    "DOGS_BS2D tag={} n={} {:.2}s",
                    NAMES[i],
                    n,
                    T[i].load(Ordering::Relaxed) as f64 / 1e9
                );
            }
        }
    }
}

/// Print the 2D B-spline `d0` attribution.
pub fn dump_bspline2d_time() {
    bs_time::dump();
}

/// `Geom2d_BSplineCurve::MaxDegree()` = `BSplCLib::MaxDegree()`
/// (`BSplCLib.lxx:24-27`), same value as the 3D port's `MAX_DEGREE`.
pub(super) const MAX_DEGREE: usize = 25;
