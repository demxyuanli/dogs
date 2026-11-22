# Overnight BRep geometry-core residual closure

## Objective

Automatically advance Scout → Judge → Worker packages overnight until every **actionable** L5 BRep geometry-core residual is closed or explicitly parked (OCCT file:line, no inventable branch), verified only against existing G0–G5 baselines.

Soft wall: **2026-11-18 08:00 Asia/Shanghai**. At the wall, leave a tranche receipt and queued next Worker; do not invent `full_outcome_complete`.

## Original Request

开始夜间任务，启动一个自动推进任务，自动按照一步一步推进，直到所有关于brep核心的任务闭环完成。

## Intake Summary

- Input shape: `specific`
- Audience: project owner (OCCT→Rust BRep core)
- Authority: `approved` — local edit + verify loop overnight; **no push**; no new `#[test]` / alignment `.md` invent
- Proof type: `metric` (existing gates) + `artifact` (receipts + canvas updates)
- Completion proof: actionable residual backlog empty (closed or parked with cites); named gates green for packages run; T999 `full_outcome_complete` **or** soft-wall incomplete receipt
- Goal oracle: see below
- Likely misfire:
  1. Declaring done while actionable cxx-aligned gaps remain untriaged.
  2. Treating OCCT_DEBUG / Message_Msg / intentional Arc parks as “must close”.
  3. New unit tests or STEP OwnParams drift.
  4. Heuristics (area ratio, length filter, volume gate).
- Blind spots:
  - Prior board closed analysis+two packages; backlog remains (topopebrep mass, offset general, fill park).
  - `fuse_box_cylinder` is BOPAlgo; TopOpeBRep packages still use G1/G5 as regression.
  - Soft wall is pause, not success.
- Assumptions:
  - Soft wall 08:00 next morning.
  - Prefer largest vertical slice each Judge turn.
  - English code; Chinese UI OK.
  - Canvas: update `brep-kernel-residual-parity.canvas.tsx` when bindings change.

## Goal Oracle

1. `rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline` — 0 error after each package.
2. Package verify uses **only** existing baselines from G0–G5 (see prior matrix):
   - G0 `modeling_gates`
   - G1 `fuse_box_cylinder_is_closed_solid` / BOP lib / `bopalgo_builder_gates`
   - G5 `pave_filler_gates` / `curved_boolean_xcaf_gates` / `intersection_offset_exchange_gates`
   - G2/G4 `step_obj_gates` (esp. Offset*) and/or `export_data_obj`
3. Actionable residual definition: `UNPORTED` (or equivalent control-flow gap) where OCCT `.cxx` has a live non-debug branch **and** an existing G0–G5 instance can regress the change. Debug-only / Message_Msg / documented intentional parks count as **parked**, not open.
4. No new `#[test]`; no STEP OwnParams scope; no OCCT-absent heuristics.
5. T999 maps every previously open actionable item to closed/parked with evidence, **or** soft-wall receipt names remaining actionable items + next Worker.

## Goal Kind

`specific` + overnight continuous

## Current Tranche

1. T001 Scout — refresh actionable residual backlog vs G0–G5 (exclude debug parks).
2. T002 Judge — largest safe first Worker.
3. T003+ Workers — close packages in loop; PM advances until oracle or soft wall.
4. T999 Judge — full_outcome or soft-wall incomplete.

## Non-Negotiable Constraints

- `.cursor/rules/occt-port-gates.mdc` five gates.
- One active write Worker; `allowed_files` only.
- Complete package → report → next largest slice (overnight loop); soft wall pauses.
- Windows + `rtk` cargo.

## References

- Prior: `docs/goals/brep-kernel-parity/`
- Canvas: workspace `canvases/brep-kernel-residual-parity.canvas.tsx`
