# T003 Judge — first Worker slice

## Decision

**Largest safe package:** `topopebrep` / BOP closed-solid path (residual ~103 markers; live G1 + G5 pave gates).

| Field | Value |
|---|---|
| Task | T004 Worker |
| Why largest | Highest UNPORTED mass with existing verify (not brep_fill, which has no MODELS row) |
| Why safe | `fuse_box_cylinder_is_closed_solid` + `pave_filler_gates` already green baselines — no new `#[test]` |
| Secondary | If T004 finds no cxx-equivalent reachable arm under those gates → switch to `brep_offset` (`offset_polygon_and_shell` + `Offset.step` / `OffsetPlaneHoleEdge.step` step_obj) without inventing fixtures |

## allowed_files (T004 envelope)

- `crates/occt-topo/src/topopebrep/**`
- `crates/occt-topo/src/bop_builder/**`
- `crates/occt-topo/src/pave_filler/**` (only if same cxx branch as gap)
- Touch notes under `docs/goals/brep-kernel-parity/notes/` for receipt only

Out of scope: `occt-exchange` STEP OwnParams; new test modules; brep_fill invent fixtures.

## verify

```
rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline
rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline fuse_box_cylinder_is_closed_solid
rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test pave_filler_gates
```

If package switches to offset:

```
rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test intersection_offset_exchange_gates offset_polygon_and_shell
rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test step_obj_gates -- --nocapture
```

(or export_data_obj covering Offset* only if full gates too heavy — prefer named step_obj rows when tooling allows)

## stop_if

- No OCCT `.cxx` equivalent for the chosen gap → mark UNPORTED with file:line, do not invent branch
- Gate mismatch → stop, report diff
- Package complete → report + gate 4 stop

## Queued after T004

T005 PM; then next Worker on remaining topopebrep or offset secondary.
