//! `ShapeFix_Wire::FixSeam` (`ShapeFix_Wire.cxx:1615-1637`).

use super::*;
use crate::shhealing::shape_analysis_wire::ShapeAnalysisWire;

/// `ShapeFix_Wire::FixSeam(num)` (`ShapeFix_Wire.cxx:1615-1637`).
///
/// `num` is 1-based; `0` selects the last edge (`cxx:1631`). When
/// `CheckSeam` reports the forward/reversed pcurves need swapping
/// (`SelectForwardSeam == 2`), the seam representations are rewritten as
/// `UpdateEdge(E, C2, C1, Face(), 0.)` and ranged to `[cf, cl]`.
/// Returns true when the swap lands (`LastFixStatus |= DONE1`, `cxx:1634`).
pub(in crate::shhealing) fn fix_seam(wire: &Wire, face: &Face, num: usize, preci: f64) -> bool {
    // `cxx:1617-1621`: `myLastFixStatus = OK`; `!IsReady()` returns false.
    let mut analyzer = ShapeAnalysisWire::new();
    analyzer.init(wire, face, preci);
    if !analyzer.is_ready() {
        return false;
    }
    let Some((c1, c2, cf, cl)) = analyzer.check_seam_curves(num) else {
        return false;
    };
    let edges = edges_of_wire(wire);
    let n = if num == 0 { edges.len() } else { num };
    let Some(idx) = n.checked_sub(1) else {
        return false;
    };
    let Some(edge) = edges.get(idx) else {
        return false;
    };
    // `cxx:1632-1633`: `B.UpdateEdge(E, C2, C1, Face(), 0.)` then
    // `B.Range(E, Face(), cf, cl)`.
    let reg = GeometryRegistry::global();
    let face_key = GeometryRegistry::shape_key(&face.0);
    reg.set_edge_pcurves(&edge.0, face_key, vec![c2, c1]);
    reg.set_pcurve_range(&edge.0, face_key, cf, cl);
    true
}
