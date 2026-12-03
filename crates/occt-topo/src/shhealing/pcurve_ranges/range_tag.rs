use super::*;

/// Debug probe: flag a COS range write whose first parameter is `pi/6` plus a
/// whole number of periods (a3n00 Edge 3 on the 169.646 cylinder face). Gated
/// by `OCC_PCRANGE_TAG`.
pub(crate) fn tag_rep_range_shift(who: &str, s: &TopoShape, first: f64, last: f64) {
    if !crate::debug_flags::occ_pcrange_tag() {
        return;
    }
    const TWO_PI: f64 = std::f64::consts::TAU;
    let off = (first - std::f64::consts::FRAC_PI_6).rem_euclid(TWO_PI);
    let shifted = off < 1e-9 || (TWO_PI - off) < 1e-9;
    if !shifted || (first - std::f64::consts::FRAC_PI_6).abs() < 1e-9 {
        return;
    }
    eprintln!(
        "PCRANGE-REP {who} edge={:p} first={first:.17e} last={last:.17e}\n{}",
        std::sync::Arc::as_ptr(&s.tshape),
        std::backtrace::Backtrace::force_capture()
    );
}
