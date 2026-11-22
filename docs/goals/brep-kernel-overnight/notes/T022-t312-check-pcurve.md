# P022 — enable T312 XSAlgo CheckPCurve

**At:** 2026-11-21

**Change:** `T312_WIRE_XSALGO_CHECKPCURVE = true` in
`crates/occt-topo/src/shhealing/wire_fix/same_parameter.rs`
(`TranslateEdgeLoop.cxx:175` / `XSAlgo_ShapeProcessor.cxx:344-505`).

**Judge:** cxx-live arm; prior Offset/reversed-pcurve blockers cleared; cost not
a park after soft wall; Shape-1 v/f drift alone not a park if bbox/area PASS.

**Verify:**
- `cargo check --manifest-path crates/occt-topo/Cargo.toml --offline` — 0 errors
- `cargo test … --test step_obj_gates` — 4/4 PASS (~332s)
