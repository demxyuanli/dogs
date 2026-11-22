# P021 — actor_read TransferRelatedSRR aNbRep

**At:** 2026-11-21

**Gap:** `transfer_srr` always transferred both Rep1+Rep2; `TransferRelatedSRR`
ignored `aNbRep = (theRep == Rep1) ? 2 : 1` (`ActorRead.cxx:2704-2705`).

**Fix:** `srr_rep12` + `transfer_srr(..., nb_rep)` in
`crates/occt-exchange/src/step/control/actor_read/transfer_shape.rs`.
Direct SRR transfer keeps `nb_rep=0` (both).

**Verify:** `cargo check` occt-exchange 0 errors; `step_obj_gates` 4/4 PASS (~355s).
