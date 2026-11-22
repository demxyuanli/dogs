# BRep kernel residual analysis + parity fixtures

## Objective

Analyze L5 `occt-topo` BRep geometry-core residuals (`UNPORTED` and control-flow gaps vs OCCT `.cxx`), then **arrange existing BRep model parity instances** (G0–G5) to drive and verify residual closure. STEP OwnParams / exchange write loops are out of scope.

## Original Request

对 BRep 内核残差进行分析，安排 brep 模型的对拍实例来测试 brep 几何核心。先创建画板，创建任务。

## Intake Summary

- Input shape: `specific`
- Audience: project owner (OCCT→Rust BRep port)
- Authority: `approved` — edit BRep residual packages under Judge slices; **no push** unless asked; no new `#[test]` / `.md` for alignment proof
- Proof type: `metric` (existing gates) + `artifact` (canvas + board receipts)
- Completion proof: residual map current; fixture matrix G0–G5 frozen against existing baselines; at least one Worker residual package verified on a named existing gate/instance; T999 maps oracle or pause receipt
- Goal oracle: see Goal Oracle below
- Likely misfire:
  1. Drifting back into STEP OwnParams / exchange write work.
  2. Inventing new unit tests or STEP fixtures instead of arranging existing MODELS / modeling_gates / BOP gates.
  3. Adding OCCT-absent heuristics (area ratio, length filter, volume gate).
  4. Declaring residual closed without running the named baseline.
- Blind spots:
  - `step_obj_gates` stresses BRep after STEP **read** — useful mesh/heal signal, not construct-side proof alone.
  - topopebrep has the largest `UNPORTED` mass; G1 is mostly planar/faceted.
  - Canvas: `canvases/brep-kernel-residual-parity.canvas.tsx`.
- Assumptions:
  - Local GoalBuddy board.
  - Prefer largest vertical slice (residual domain → named gate).
  - English code comments/strings; Chinese UI OK.

## Goal Oracle

Existing baselines only:

1. `rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline` — 0 error on touched packages.
2. **G0** `modeling_gates` — six prims vs `data/modeling` oracle when construct path touched.
3. **G1** `fuse_box_cylinder_is_closed_solid` and related BOP lib / `bopalgo_builder_gates` when BOP path touched.
4. **G2/G3/G4** `step_obj_gates` and/or `export_data_obj` for the specific model row that stresses the residual (Offset / HoledPlate / rev / occ/* as mapped).
5. No new `#[test]` modules; no STEP OwnParams scope creep.

Mismatch → stop package, report diff, fix via same `.cxx` branch only.

## Goal Kind

`specific`

## Current Tranche

1. T001 Scout — UNPORTED / control-flow residual map vs gates.
2. T002 Scout — freeze fixture matrix G0–G5 (existing instances only).
3. T003 Judge — largest safe first Worker slice.
4. T004 Worker — first residual package.
5. T005 PM — report, stop (gate 4), queue next.
6. T999 Judge — oracle audit.

## Non-Negotiable Constraints

- `.cursor/rules/occt-port-gates.mdc` five gates.
- No OCCT-absent predicates/heuristics.
- No new unit-test modules for alignment proof.
- English-only code comments/strings.
- Windows + `rtk` prefix for cargo.
- One active write Worker; `allowed_files` only.
- Complete → report → stop (gate 4).

## References

- Canvas: workspace `canvases/brep-kernel-residual-parity.canvas.tsx`
- MODELS: `crates/occt-topo/tests/common/mod.rs`
- Modeling prims: `crates/occt-topo/tests/common/modeling.rs`
- README L5: `occt-topo` main battlefield
