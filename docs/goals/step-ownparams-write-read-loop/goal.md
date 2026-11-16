# STEP OwnParams write+read closed loop

## Objective

Close the ActorWrite ↔ WriteCtx OwnParams write path for STEP geometry (assembly placement, BREP FACE/EDGE/AXIS, elementary surfaces, swept/offset), then prove a **write → read** roundtrip against existing parity examples and real geometry: written STEP re-enters via `read_step` / assembly read paths and matches pre-write OwnParams / solid semantics (including cone positive `SemiAngle` / VReverse rules already landed).

Overnight soft wall: keep advancing verified packages until **2026-11-17 08:00 Asia/Shanghai** or until the Goal Oracle is fully proven, whichever comes first. At the soft wall, leave a tranche receipt and queued next Worker; do not invent a fake `full_outcome_complete`.

Tranche boundary:

- In scope: `crates/occt-exchange` STEP write (`WriteCtx` / ActorWrite / OwnParams / helpers), related STEP read paths needed for roundtrip, existing `actor_writectx_*_parity` / assembly parity examples, and extending those examples for roundtrip proof **without** new `#[test]` modules.
- Out of scope: IGES; Visualization/Draw/CAF feature expansion; inventing OCCT-absent heuristics; mesh deflection density tuning; unrelated `occt-topo` BOP/meshing drift work; push/tag/rebase.

## Original Request

能不能开始一个大的任务，实现完整的闭环，至少任务持续到明天早上8点也行 → chose option **2** (write+read full closed loop).

## Intake Summary

- Input shape: `specific` (option 2 + overnight duration)
- Audience: project owner (OCCT→Rust STEP exchange port)
- Authority: `approved` — edit sources, run parity examples, **local commit per verified package**; **no push**, no force, no rewrite of unrelated dirty tree
- Proof type: `metric` (existing parity examples) + `artifact` (written STEP + readback comparisons)
- Completion proof: write-side OwnParams parity examples PASS; at least one write→read roundtrip path per covered surface/assembly class proves OwnParams/geometry agreement; `cargo check` on touched crates 0 error; T999 maps oracle items with `full_outcome_complete: true` **or** soft-wall tranche receipt if wall hit first
- Goal oracle: see Goal Oracle below
- Likely misfire:
  1. Declaring roundtrip done from OwnParams string equality alone without read path / solid semantics.
  2. Adding area-ratio / length-filter / volume-gate / per-STEP special cases.
  3. New `#[test]` modules to "prove" alignment (forbidden by OCCT port gates).
  4. Stopping after write-side emit without readback.
  5. Touching unrelated dirty worktree files outside `allowed_files`.
- Blind spots considered:
  - Roundtrip oracle must use **existing** example/parity harnesses or extend them; not new unit-test crates.
  - Swept/offset WriteCtx emit may lack a dedicated fixture yet — Scout must find or name the smallest same-branch proof path.
  - Cone VReverse / EDGE_CURVE `$` / SEAM fixes already landed; do not regress them.
  - Soft wall at 08:00 is a **tranche pause**, not success.
  - Worktree may contain unrelated dirty files; Workers stage only their paths.
  - Code comments/strings ASCII English; docs may be Chinese.
- Assumptions (labeled; user chose option 2, defaults for rest):
  - Local GoalBuddy board (default).
  - Soft stop 2026-11-17 08:00 +08:00.
  - Local commits OK; no push.
  - Prefer largest vertical slice per Judge (write gap → parity → roundtrip).

## Goal Oracle

Existing baselines only; no new `#[test]`:

1. `rtk cargo check --manifest-path crates/occt-exchange/Cargo.toml --offline` (and any other crate touched in the package) — 0 error.
2. Write-side parity examples already in-tree PASS, including at least:
   - `actor_writectx_assembly_parity` (or current assembly OwnParams example name)
   - `actor_writectx_box_parity`
   - `actor_writectx_elementary_parity`
   Extend/repair only as needed for swept/offset if Scout finds an existing example path; do not invent STEP-specific heuristics.
3. **Write→read roundtrip**: for each closed surface/assembly class in this tranche, ActorWrite (or WriteCtx) writes STEP → `read_step` / assembly read recovers OwnParams / axis / solid semantics consistent with the pre-write model (cone positive semi-angle preserved). Prefer extending existing `*_parity` examples over new binaries.
4. Regression: do not break prior closed OwnParams commits (assembly / box / elementary / cone SEAM/EDGE_CURVE).

Any mismatch → stop the package, report diff, fix via same `.cxx` branch only.

## Goal Kind

`specific`

## Current Tranche

1. T001 Scout — inventory write OwnParams gaps vs OCCT `.cxx` and existing parity examples.
2. T002 Scout — inventory read/roundtrip hooks and fixtures for write→read proof.
3. T003 Judge — pick largest safe first Worker slice (`allowed_files` / `verify` / `stop_if`).
4. T004 Worker — execute T003 decision (first vertical slice).
5. T005 PM — after each verified package: commit if green, advance board, keep looping until oracle or soft wall.
6. T999 Judge — final audit vs Goal Oracle (`full_outcome_complete` or soft-wall incomplete tranche).

## Non-Negotiable Constraints

- `.cursor/rules/occt-port-gates.mdc` five gates.
- No OCCT-absent predicates/heuristics/area ratios/length filters/volume gates.
- No new unit-test modules for alignment proof.
- English-only code comments/strings.
- Windows + `rtk` prefix for cargo.
- One active write Worker; `allowed_files` only.
- No push.

## Stop Rule

Stop the whole goal only when:

- T999 records `full_outcome_complete: true` against all oracle items, **or**
- Soft wall **2026-11-17 08:00 Asia/Shanghai** is reached — then T999 (or PM) records incomplete tranche + next queued Worker, status stays `active` or `blocked` as appropriate, **not** fake-complete.

Do not stop the whole goal for missing credentials, a single blocked slice, or environment flakiness — mark that task blocked and continue local safe work.

## Slice Sizing

Prefer vertical slices: one OwnParams class (or one roundtrip class) end-to-end with compile + parity in one Worker package. After two tiny tasks, Judge reorients to a larger slice.

## Canonical Board

Machine truth: `docs/goals/step-ownparams-write-read-loop/state.yaml`. On conflict, `state.yaml` wins.

## Starter Command

```text
/goal Follow docs/goals/step-ownparams-write-read-loop/goal.md.
```
