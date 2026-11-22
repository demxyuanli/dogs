use super::super::*;

/// `StepToTopoDS_TranslateEdgeLoop::CheckPCurves`
/// (`StepToTopoDS_TranslateEdgeLoop.cxx:114-186`).
///
/// Plane early-return / 2D range clamp / `XSAlgo_ShapeProcessor::CheckPCurve`
/// only. This is **not** `ShapeFix_Wire::Perform`: FixReorder / FixSmall /
/// FixConnected / FixEdgeCurves belong on `ShapeFix_Face::Perform` ->
/// `myFixWire->SetContext(Context())` then `Perform()` (`ShapeFix_Face.cxx:360`,
/// `:446`), which the STEP FixShape path reaches through
/// `ShapeFix_Shell::Perform` (`ShapeFix_Shell.cxx:116`).
///
/// Callers that historically used this name for a hybrid Perform fragment must
/// go through [`crate::shhealing::perform_wire_first_round`] (with context)
/// instead — inventing FixConnected here without `Context()->Replace` splits
/// shared edges (TDB SCV write/read E+2).
pub fn check_pcurves_and_shift(wire: &mut Wire, face: &Face, preci: f64, _modes: &WireFixModes) {
    check_pcurve_rep_range(wire, face, preci);
}
