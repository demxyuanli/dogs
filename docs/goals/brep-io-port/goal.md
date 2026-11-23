# BRep ASCII/Binary .brep read/write port

## Objective

Port OCCT `BRepTools::Write` / `BRepTools::Read` (ASCII `.brep` via `BRepTools_ShapeSet` + `GeomTools_*` + `TopTools_ShapeSet`) and, in a later tranche, `BinTools` binary `.brep`, so the port can emit and ingest native BRep files. Prove with roundtrip / cross-oracle against **existing** G0 modeling baselines (`data/modeling/*`, `modeling_gates` observables) — no new `#[test]`, no OwnParams/heuristics.

## Original Request

那就完整规划brep读写的移植任务，需移植代码量，创建画板文档跟踪，详细任务列表，对拍测试门禁，以及开始移植任务

## Intake Summary

- Input shape: `existing_plan` + start execution
- Audience: project owner (OCCT→Rust BRep IO)
- Authority: `approved` — local edit + verify; no push
- Proof type: `artifact` (.brep files) + `metric` (reuse G0 census / gprop / mesh thresholds)
- Completion proof: ASCII Write+Read roundtrip on G0 prims matches `data/modeling/*.txt` L1/L2; optional OCCT-written `.brep` Read path; BinTools phase parked until ASCII oracle green
- Goal oracle: see below
- Likely misfire:
  1. Treating triangulation dump (`brep_tools_write.rs`) as shape `.brep`.
  2. Byte-identical text compare (representation order differs); must use geometry observables.
  3. New `#[test]` / STEP OwnParams / heuristics.
  4. Declaring done after Write-only without Read rebuild.
- Blind spots:
  - `TopLocLocation` may lack `FirstPower` for complex LocationSet entries; G0 uses identity/elementary.
  - Triangle blocks optional for G0 exact geometry (`WithTriangles=false` first).
  - BinTools ~6k LOC is phase B after ASCII.
- Assumptions:
  - ASCII first (phase A); binary phase B.
  - ShapeSet lives in `occt-topo` / topology; GeomTools in `occt-geom`; LocationSet next to TopLoc (`occt-gp`).
  - English code; Chinese UI OK.
  - Canvas: `canvases/brep-io-port.canvas.tsx`.

## Goal Oracle

Existing baselines only; no new `#[test]`:

1. `rtk cargo check --manifest-path crates/occt-geom/Cargo.toml --offline` (and every crate touched) — 0 error after each package.
2. **G0-RT (ASCII roundtrip)**: for each `prim-*` in `data/modeling/`, build with existing modeling APIs → `BRepTools::Write` → `BRepTools::Read` → same L1 topology census and L2 gprop thresholds as `modeling_gates` vs `data/modeling/<prim>.txt`. Prefer a cargo **example** / harness extension (like `export_data_obj`), not a new unit-test module.
3. **G0-XR (cross-oracle, when fixtures exist)**: OCCT `modeling_probe` (or Draw) Write `.brep` under `data/modeling/` → port Read → same L1/L2. Do not invent fixtures without regenerating via existing probe path.
4. Regression: `modeling_gates` stays green; do not break STEP/IGES paths.
5. BinTools phase B oracle: same G0-RT on binary streams once ASCII is closed.

Mismatch → stop package, report diff, fix via same `.cxx` branch only.

## Scope / code volume (LOC from early inventory; port baseline = OCCT 8.0.1 / V8_0_1)

| Block | Files (cxx) | ~LOC | Phase |
|-------|-------------|------|-------|
| GeomTools Curve/Curve2d/Surface + GetReal + Undefined | 5 | ~2,482 | A |
| TopTools LocationSet + ShapeSet | 2 | ~901 | A |
| BRepTools_ShapeSet + Write/Read entry (subset of BRepTools.cxx) | 2 | ~1,520 usable | A |
| **ASCII subtotal** | | **~4.9k** | A |
| BinTools ShapeSet + Curve/Surface sets + streams + Writer/Reader | 11 | ~~6.4k | B |
| **Full A+B** | 20 | **~11.3k** | |

Already present (not counted as remaining): triangulation dump only in `brep_tools_write.rs`.

## Status (2026-11-21; re-verified 2026-11-23)

- **Phase A ASCII**: closed — `brep_tools_io` + ShapeSet/GeomTools; G0-RT ascii PASS 6/6.
- **Phase B BinTools**: closed — `bin_tools` (streams, sets, ShapeSet, mesh_sets); G0-RT bin PASS 6/6.
- **Oracle command**: `rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`
- **Tracking canvas**: IDE canvas `brep-io-port.canvas.tsx` (Cursor projects canvases dir).
- Bezier/BSpline surface ASCII+binary IO: landed (GeomTools/BinTools SurfaceSet, OCCT 8.0.1).
- ASCII mesh tables (Polygon3D / POT / Triangulation): landed — `notes/T013-ascii-mesh.md`.
- G0-XR: landed — geom + WithTriangles fixtures; `notes/T014-g0-xr.md`, `notes/T015-g0-xr-tri.md` (`G0-XR PASS 24`).
- PolygonOnSurface / `myPolygons2D`: AddGeometry-only landed (`notes/T016-polygons2d-add-only.md`); no stream IO in cxx — closed as intentional gap.
- 2026-11-23: ASCII write no longer clamps periodic 3d ranges or COS ranges to 3d domain; re-ran oracle → `G0-RT PASS ascii+bin (6 models)` + `G0-XR PASS (24 fixture reads)`.
- 2026-11-23: TDB shade — `UpdateParam3d` uses `Geom_BoundedCurve && !IsClosed()` (not `preci` chord); regenerated `data/output/occ/TDB.brep`; OCCT whole mesh `with=2170`; `step_obj` 2 passed.
- 2026-11-23: Audit a3 — A-04 default `WithTriangles=true`; A-05 binary `CURRENT=V4` + `with_normals` API; A-06 `format_ostream_real` (precision 17). Oracle: `G0-RT` + `G0-XR` + A-04/A-05/A-06 PASS.
- 2026-11-23: Audit a4 — removed `DOGS_SF_OFF` from production ShapeFix paths (A-09). `G0-RT/XR` PASS; `step_obj_parity` 1 passed.
- 2026-11-23: Audit a5 — B-01 CDSR TransferEntity: one NAUO-side rep + SRRReversed Trsf/Inverted; complex SRRWT ComputeSRRWT via members.

## Non-Negotiable Constraints

- `.cursor/rules/occt-port-gates.mdc` five gates.
- No new `#[test]` for alignment; no OCCT-absent heuristics.
- English-only code comments/strings.
- Windows + `rtk` cargo.
- One active write Worker; `allowed_files` only.

## References

- OCCT canonical: `D:\source\OCCT-src\src\` (tag `V8_0_1` / 8.0.1). Do not use `_occt_src_tmp/OCCT-7_9_3` (stale vcpkg extract).
- Existing G0: `crates/occt-topo/tests/modeling_gates.rs`, `data/modeling/`, `specs/modeling_probe/`
- Prior canvas (why modeling gates skipped `.brep`): `canvases/modeling-brep-format.canvas.tsx`
- Tracking canvas: Cursor IDE `brep-io-port.canvas.tsx` (projects canvases dir)
- **OCCT baseline: 8.0.1 only** — `D:\source\OCCT-src` tag `V8_0_1`. `_occt_src_tmp/OCCT-7_9_3` was a stale extract and must not be used.
