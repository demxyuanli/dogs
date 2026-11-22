# P023 — Geom_Curve::IsClosed on Project range-widen

**At:** 2026-11-21

**Gap:** `project_on_curve_range` / `next_project_on_curve_range` used
`is_periodic || ends@Confusion` while OCCT uses `!C3D->IsClosed()`
(`ShapeAnalysis_Curve.cxx:192` / `:551`).

**Fix:**
- `iso_param.rs`: widen iff `!iso.is_closed()`
- `bspline_curve/eval.rs`: `Curve::is_closed` → Computational square distance
  (`Geom_BSplineCurve_1.cxx:146-149`)

**Verify:** `cargo check` occt-topo 0 errors; `step_obj_gates` 4/4 PASS (~251s).
