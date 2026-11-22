# T999 Judge — oracle audit

## Goal Oracle (goal.md)

| # | Requirement | Evidence | Verdict |
|---|---|---|---|
| 1 | `cargo check` occt-topo 0 error | T004 + T006 runs | PASS |
| 2 | G0 modeling_gates when construct touched | Not touched this tranche | N/A |
| 3 | G1 fuse_box_cylinder + pave_filler when BOP/topopebrep touched | both PASS after P001/P002 | PASS |
| 4 | G2/G3/G4 when those paths touched | Not touched | N/A |
| 5 | No new `#[test]`; no STEP OwnParams | only `grid.rs` + `make_faces.rs` | PASS |

## Deliverables

- Canvas: `brep-kernel-residual-parity.canvas.tsx` — residual map + G0–G5 matrix
- Board: `docs/goals/brep-kernel-parity/`
- Packages: P001 GParamOnReference conics; P002 make_faces SetTrim

## Residual backlog (follow-on, not blocking this oracle)

- topopebrep still holds the bulk of UNPORTED (many debug / parked)
- brep_offset `shell_offset` general path registered park
- brep_fill park (no MODELS row)

`full_outcome_complete: true` for the stated Goal Oracle (analysis + fixture
arrangement + verified residual packages on existing baselines).
