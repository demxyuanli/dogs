//! `ShapeFix_Wire::FixGaps3d` / `FixGaps2d` drivers (`ShapeFix_Wire_1.cxx:76-122`)
//! and shared helpers for `FixGap3d` / `FixGap2d`.

use std::sync::Arc;

use occt_core::gp::{GpDir, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::curve::Curve;
use occt_geom::offset::GeomOffsetCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::offset::Geom2dOffsetCurve;

use crate::shape::{Edge, Face, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_FAIL, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::SharedReShape;
use super::gap2d::fix_gap2d;
use super::gap3d::fix_gap3d;
use super::{wire_edges_nb, WireFixModes};

/// ShapeAnalysis_Curve::IsPeriodic unwrap (`cxx:1450-1469`).
pub(super) fn curve_is_periodic(c: &dyn Curve) -> bool {
    let mut cur: Arc<dyn Curve> = Arc::from(c.clone_dyn());
    for _ in 0..32 {
        if let Some((basis, _)) = cur.offset_curve() {
            cur = basis;
            continue;
        }
        if cur.is_geom_trimmed() {
            if let Some((basis, _, _)) = cur.untrimmed_basis() {
                cur = basis;
                continue;
            }
        }
        break;
    }
    cur.is_periodic()
}

/// `AdjustOnPeriodic3d` (`ShapeFix_Wire_1.cxx:126-152`).
pub(super) fn adjust_on_periodic3d(
    c: &dyn Curve,
    take_first: bool,
    first: f64,
    last: f64,
    param: f64,
) -> f64 {
    if !curve_is_periodic(c) {
        return param;
    }
    let t = c.period();
    if t <= 0.0 {
        return param;
    }
    let mut shift = -(first / t).trunc() * t;
    if first < 0.0 {
        shift += t;
    }
    let sfirst = first + shift;
    let slast = last + shift;
    if take_first && (param > slast) && (param > sfirst) {
        return param - t - shift;
    }
    if !take_first && (param < slast) && (param < sfirst) {
        return param + t - shift;
    }
    param
}

/// `AdjustOnPeriodic2d` (`ShapeFix_Wire_1.cxx:865-891`).
pub(super) fn adjust_on_periodic2d(
    pc: &dyn Curve2d,
    take_first: bool,
    first: f64,
    last: f64,
    param: f64,
) -> f64 {
    if !pc.is_periodic() {
        return param;
    }
    let t = pc.period();
    if t <= 0.0 {
        return param;
    }
    let mut shift = -(first / t).trunc() * t;
    if first < 0.0 {
        shift += t;
    }
    let sfirst = first + shift;
    let slast = last + shift;
    if take_first && (param > slast) && (param > sfirst) {
        return param - t - shift;
    }
    if !take_first && (param < slast) && (param < sfirst) {
        return param + t - shift;
    }
    param
}

/// Peel `Geom_TrimmedCurve` / `Geom_OffsetCurve` wrappers (`cxx:233-285`).
pub(super) fn peel_curve3d(c: Arc<dyn Curve>) -> (Arc<dyn Curve>, bool, bool) {
    let mut cur = c;
    let mut trimmed = false;
    let mut offset = false;
    let mut offval = GpXyz::new(0.0, 0.0, 0.0);
    loop {
        if cur.is_geom_trimmed() {
            if let Some((basis, _, _)) = cur.untrimmed_basis() {
                cur = basis;
                trimmed = true;
                continue;
            }
        }
        if let Some((basis, off)) = cur.offset_curve() {
            if let Some(dir) = cur.offset_curve_direction() {
                let d = dir.xyz();
                offval = GpXyz::new(
                    offval.x() + off * d.x(),
                    offval.y() + off * d.y(),
                    offval.z() + off * d.z(),
                );
            } else {
                offval = GpXyz::new(offval.x(), offval.y(), offval.z() + off);
            }
            cur = basis;
            offset = true;
            continue;
        }
        break;
    }
    if offset {
        let mag = (offval.x() * offval.x() + offval.y() * offval.y() + offval.z() * offval.z())
            .sqrt();
        if mag > CONFUSION {
            let Ok(dir) = GpDir::new(offval.x() / mag, offval.y() / mag, offval.z() / mag) else {
                return (cur, trimmed, offset);
            };
            // `ShapeFix_Wire_1.cxx:280`: the re-wrap runs through
            // `SetBasisCurve`. A rejection is unreachable here - the wrapper
            // being rebuilt already passed the same test when it was created -
            // so the stripped curve is kept instead.
            if let Ok(off) = GeomOffsetCurve::try_new(cur.clone(), mag, dir, false) {
                cur = Arc::new(off);
            }
        }
    }
    (cur, trimmed, offset)
}

/// Peel `Geom2d_TrimmedCurve` / `Geom2d_OffsetCurve` (`cxx:973-1026`).
pub(super) fn peel_curve2d(c: Arc<dyn Curve2d>) -> (Arc<dyn Curve2d>, bool, bool) {
    let mut cur = c;
    let mut trimmed = false;
    let mut offset = false;
    let mut offval = 0.0;
    loop {
        if let Some(basis) = cur.trimmed_basis() {
            cur = Arc::from(basis.clone_dyn());
            trimmed = true;
            continue;
        }
        if let Some(basis) = cur.offset_basis() {
            if let Some(off) = cur.offset_value() {
                offval += off;
            }
            cur = Arc::from(basis.clone_dyn());
            offset = true;
            continue;
        }
        break;
    }
    if offset {
        cur = Arc::new(Geom2dOffsetCurve::new(cur, offval));
    }
    (cur, trimmed, offset)
}


/// `ShapeExtend_WireData::IsSeam(num)` — edge TShape appears at least twice.
pub(super) fn wire_is_seam(edges: &[Edge], num: usize) -> bool {
    if num == 0 || num > edges.len() {
        return false;
    }
    let key = edges[num - 1].0.shape_addr();
    edges
        .iter()
        .filter(|e| e.0.shape_addr() == key)
        .count()
        >= 2
}

/// Result of `FixGaps3d` / `FixGaps2d`.
#[derive(Clone, Copy, Debug, Default)]
pub struct GapsFixStatus {
    pub status: i32,
}

impl GapsFixStatus {
    pub fn done(&self) -> bool {
        decode_status(self.status, SHAPEEXTEND_DONE)
    }
    pub fn fail(&self) -> bool {
        decode_status(self.status, SHAPEEXTEND_FAIL)
    }
}

/// `ShapeFix_Wire::FixGaps3d` (`ShapeFix_Wire_1.cxx:76-97`).
pub fn fix_gaps3d(
    wire: &mut Wire,
    ctx: &mut SharedReShape,
    precision: f64,
    modes: &WireFixModes,
) -> GapsFixStatus {
    let mut status = SHAPEEXTEND_OK;
    let nb = wire_edges_nb(wire);
    if nb < 1 {
        return GapsFixStatus { status };
    }
    let start = if modes.closed_mode { 1 } else { 2 };
    if modes.fix_gaps_by_ranges {
        for i in start..=nb {
            let last = fix_gap3d(wire, ctx, precision, i, false, modes);
            status |= last;
        }
    }
    for i in start..=nb {
        let last = fix_gap3d(wire, ctx, precision, i, true, modes);
        status |= last;
    }
    GapsFixStatus { status }
}

/// `ShapeFix_Wire::FixGaps2d` (`ShapeFix_Wire_1.cxx:101-122`).
///
/// Requires a face (`IsReady`); without one returns OK with no work.
pub fn fix_gaps2d(
    wire: &mut Wire,
    face: Option<&Face>,
    ctx: &mut SharedReShape,
    precision: f64,
    modes: &WireFixModes,
) -> GapsFixStatus {
    let mut status = SHAPEEXTEND_OK;
    let Some(face) = face else {
        return GapsFixStatus { status };
    };
    let nb = wire_edges_nb(wire);
    if nb < 1 {
        return GapsFixStatus { status };
    }
    let start = if modes.closed_mode { 1 } else { 2 };
    if modes.fix_gaps_by_ranges {
        for i in start..=nb {
            let last = fix_gap2d(wire, face, ctx, precision, i, false, modes);
            status |= last;
        }
    }
    for i in start..=nb {
        let last = fix_gap2d(wire, face, ctx, precision, i, true, modes);
        status |= last;
    }
    GapsFixStatus { status }
}
