# P020 — G2/G3 Inventor SRR empty document

**At:** 2026-11-18 ~06:30 Asia/Shanghai

**Symptom:** `step_obj_gates` 3/4 FAIL — `occ/T0M.stp: parsed to no shapes` (also acs10 empty).

**Cause:** Inventor AUTOMOTIVE_DESIGN uses SDR→placement SHAPE_REPRESENTATION + SRR→ABSR. `SsrComposer::rep_shape` / `transfer_srr` walked SRR but skipped `PrepareUnits` (`STEPControl_ActorRead.cxx:1014` / `:1259` / `:1384-1390`). Cone/circle angles stayed in degrees → empty solids.

**Fix:** Call `prepare_units_for_rep` + `clear_units_override` on SR/SRR paths in `srr_composer.rs`; related notes in `step_file.rs`.

**Verify:** `rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test step_obj_gates -- --nocapture` — 4/4 PASS (~301s).

**Parked this wave:**
- `T312_WIRE_XSALGO_CHECKPCURVE=false` (cost + Shape-1 risk)
- overnight T001 parks frozen

**Follow-up P021 (2026-11-21):** `actor_read::transfer_srr` now takes `nb_rep`
(`cxx:2704-2705` / `:1337-1433`); `TransferRelatedSRR` passes
`aNbRep = (theRep == Rep1) ? 2 : 1`.
