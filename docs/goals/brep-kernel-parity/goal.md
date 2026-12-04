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
- Method lessons (read before grading a cell): `## Method lessons` below
- Residual detail: `notes/T001-residual-map.md`

## Method lessons from the record-parity rung

Written 2026-12-04 after a long stretch in which dozens of hours produced few
real fixes. Everything below is measured, and each item is here because it cost
time in exactly that form. Read this before opening a residual cell.

### L1 The harness does not build. Build before you grade.

`specs/record_parity/run_record_parity.ps1` runs
`target\<profile>\examples\record_dump.exe` and never invokes cargo. A stale
binary silently grades the *old* code and reports the *new* conclusions.

Measured cost: a `debug` example from 2026-12-03 19:16 was still on disk while
the tree was at `78610339`. It wrote `TDB` without the 2-pole `LINE` on
`FACE[278]`'s `u=0` edge (whole-file census 4862 `B_SPLINE_CURVE_WITH_KNOTS`
against 4863), read its own file back as `37.0428` instead of `37.0676`, and
made one cell look *build-profile dependent*. A whole "profile sensitivity"
conclusion plus a registry entry were written, then retracted. After
`cargo build --example record_dump` the two profiles agree to the last digit.

Rules:
- `cargo build --offline --example record_dump` (and `--release` when using
  `-Profile release`) before any run whose numbers will be quoted.
- Compare the example's mtime against `git log -1 --format=%cI` for the touched
  crate. Older binary = the run proves nothing.
- `Honda` / `end4` reports in `.target-gate/record` predate several fixes; treat
  them as "measured once", not as current.

### L2 Aggregate first, drill second.

The per-cell drill (patch `TKShHealing`, add `Replace` hooks, read a 200k-line
STEP twice per hypothesis) costs 1-3 hours and closes one cell. The aggregate
costs one command.

Measured: parsing every `.target-gate/record/*.diff.txt` under the strict
`1e-6` criteria gives **648 cells = 8 STRUCT / 109 REAL / 41 KNIFE / 234 THRESH /
256 TINY**, and those 109 REAL cells collapse into **six physical causes**
(below). Twenty-five distinct problems, not one hundred and nine. These are the
current numbers: the relaxed band that briefly reclassified 66 of them (L6) was
reverted, so the harness reports 109 again.

Rule: before opening any cell, run the aggregate and count *distinct causes*.
If a cause already has an explanation on file, the cell is not new work.

### L3 One physical cause is reported once per mode; the registry is keyed per cell.

`specs/record_parity/knife_edge.txt` keys on
`(stem, mode, label, occ value, port value)` as printed by G17. Consequences
measured 2026-12-04 (the 41 hits span every band, not only REAL):

| | count |
|---|---|
| registry keys | 73 |
| keys currently hit | 41 |
| REAL cells with **no** key at all | 106 |
| REAL cells with a key whose last digits drifted | 3 (`T0M` 64/224/1760, 4e-14) |

So the same physical cause is `KNIFE` in `read` and `REAL` in `rt-brep`, because
the value differs in the last digits between modes. Do not read "REAL" as "new
problem", and do not read "106 unregistered REAL" as "106 open defects".

### L4 Never attribute a cell from an order-of-magnitude coincidence.

The `TDB` `FACE[278]`/`[313]` section of `notes/T001-residual-map.md` was first
written as "the pcurve endpoint distance (~2e-3) ties with `preci` (2e-3), so
`CheckPCurve` drops it". It reads well and is **wrong**. Printing the actual
predicate operands gave `d1 = 1.308075e1` - thirteen units, not two thousandths.
The real mechanism was `ShapeFix_EdgeProjAux::Init2d`'s window start.

Rule: an attribution must quote the numbers the branch actually compares, taken
from a trace, not a value that happens to share an exponent with the tolerance.

### L5 The remaining REAL cells are pcurve-last-digit amplification, not porting gaps.

Six causes cover the 109 cells: three strict-inequality amplifications below, one
port-writer pcurve fit, one OCCT-writer non-idempotency, and one OCCT reader defect.
The first three each turn a `1e-13..1e-14` pcurve difference into that much larger
geometric one:

| family | amplification site | what it moves |
|---|---|---|
| Extrema feet on a degenerate row | `Extrema_GenExtPS` keeps one of several feet; `ShapeAnalysis_Surface::ValueOfUV` (`cxx:1357-1369`) then picks | which `u` the boundary pcurve ends on, so the trimmed contour gains/loses a notch: `T0M` 44/45/46/53/180/238/255, `end4` 275/276, `Honda` 527/2010/2250, `TDB` 213 |
| `BRepTools::AddUVBounds` clamp | `cxx:270-280` `(aXmin < aUmin) && (aUmin < aXmax)` | hull vs 20x20 grid in `GeomBndLib_BSplineSurface::Box`: all the `bbox` cells |
| `ShapeFix_EdgeProjAux::Init2d` window | `cxx:285-350` `cfi = (uf - Pnt.X()) / Dir.X()` on a 2D line whose X part is projection residue | pcurve kept vs reprojected as a 25-pole interpolate: `TDB` 278/313 |
| Port writer pcurve fit on the port's own files | the `approxPCurve` C2 interpolant endpoint lands 1e-4 outside the patch on both sides, so the *reader* of either file lands on a different last digit | only the `rt-step`/`x-step` cells that vanish on a cross-read: `Honda` 1482/1722/1724/1737/1739/1740/1821/2312 area, 9060/9064/9071 bbox |
| OCCT writer non-idempotency | OCCT's own round trip moves an edge tolerance and inflates it | `TDB` 2074 bbox - reproducing it would mean writing *worse* tolerances |

Note the asymmetry that identifies the port-writer row without any tracing: a cell
that appears in `rt-step`/`x-step` but **not** in `rt-brep` cannot be a reader
defect, because ASCII BREP carries the pcurves verbatim. That is what split the
`Honda` written-file set into 7 reader cells and 9 writer cells.

A sixth cause is correctly excluded: `acs10` `rt-iges` / `x-iges` is an
OCCT IGES reader defect (a face collapses), so it fails on the OCCT side and must
not be "fixed" in the port. Six causes, 109 cells.

### L6 A relaxed band was tried, measured, and reverted - do not re-open it.

`VOLUME`, `AREA`, `CENTROID`, `BBOX`, `FACE[i] area` and `FACE[i] bbox` are
integrals or hulls over a trimmed B-spline domain, so they inherit the pcurve to
its last digits, and the strict `1e-6` comparison on them reports cells that are
one double-precision tie, not a porting gap. The obvious remedy is a relative
band. It was implemented (`ClassifyMagnitude`, per component, `1e-3` relative,
band name `MAGN`, reported but not failing) and then **removed on 2026-12-04 by
owner decision**, because the measurement below shows it does not pay for
itself. `run_record_parity.ps1` is back to the strict rule
(`Classify`: `1e-7` absolute plus `1e-9` relative) and `MAGN` no longer exists in
it. Structural fields (STAGE, TYPE, VALID, COUNTS.*, VOLUME.sign, FACE
type/wires/edges) were never candidates and stay exact.

#### Why the band was rejected

Re-grading every `REAL` cell in the recorded `.target-gate/record/*.diff.txt`
with the band's own rule gives **109 cells -> 66 inside the band / 43 still
`REAL`**, and the 43 are six families sitting *just above* the threshold:

| family | cells | measured relative |
|---|---|---|
| `T0M` `FACE[44..53]` area, all modes | 16 | 1.09e-3 .. 1.10e-3 |
| `T0M` `FACE[148]` bbox, all modes | 5 | 1.18e-3 |
| `TDB` `FACE[214]` bbox, all modes | 4 | 1.68e-2 |
| `Honda` rt-brep/rt-iges bbox 1671/1691/2019/1376/1851/8488 | 8 | 1.10e-3 .. 4.36e-2 |
| `Honda` rt-step/x-step bbox 9060/9064/9071 (writer side) | 6 | 1.05e-2 .. 3.73e-1 |
| `acs10` rt-iges/x-iges area + centroid (OCCT reader defect) | 4 | 3.7e-1 .. 1.00 |

So `1e-3` buys a shorter *report*, not a green gate: it would have to reach
`2e-3` to take `T0M`'s area cells, and `T0M` `FACE[148]` is a **0.137-unit**
coordinate difference that no band should hide, while `Honda FACE[2019]` is off
by `4.2e-2` in absolute terms. A threshold whose only visible effect is to relabel
a subset of the same cells is a suppression mechanism, not a resolution
statement, which is why it was removed.

Consequence to keep in mind: the record rung is **red**, by 8 STRUCT and 109
REAL, and that is the correct state. Do not reintroduce a band, and do not read
"the same cause" as "no work" - it means the queue is 25 physical causes, not
109, and the queue is worked one cause at a time against the strict rule.

### L7 What this rung actually fixed

Real defects, each committed, each verified on an existing baseline:

| commit | defect |
|---|---|
| `10ab7119` | B-spline weight constructors skipped OCCT's `CheckRational`: the port wrote 16 constant-weight rational curves OCCT does not |
| `3974b62b` | `APPLICATION_PROTOCOL_DEFINITION` written with EXPRESS attributes swapped (`name`, `status`, schema) |
| `c7c6f9f2` | `MakeStepEdge`'s pcurve line arm gated on the *pcurve* type where OCCT tests the *3D adaptor* (`CA.GetType() == GeomAbs_Line`), making the arm unreachable on the no-3D-curve path |
| `c7d1424a` | entity-census method: `TYPE(` not bare name (`B_SPLINE_` contains `LINE`), which had been manufacturing false deltas |
| `3b9edf3f` | mesh: register world frontier nodes, key edges by shape+location |
| `eeab3d4a` | mesh: sample edge interiors in the frame `Tessellate3d` uses |
| `9edb833b` | `BRep_Tool::UVPoints` planar fallback projected the unplaced vertex |
| `95038d68`, `78610339` | `Geom_OffsetSurface::SetBasisSurface`, `Geom_OffsetCurve::SetBasisCurve` + the nine OCCT call sites |
| `a3330d83` | `BSplCLib` derivative rows reduced in OCCT's decreasing Bohm order |
| `60766e10` | `BRepGProp` shared-solid cache branch of `volumeProperties` |
| `848d45aa` | built a local OCCT 8.0.1 oracle and **refuted** the "version skew explains the pole cells" excuse: 8.0.0 and 8.0.1 records are byte-identical on Honda |
| `631241f0` | `-ProbeLauncher`, so a cell can be graded against 8.0.1 without touching the port |

### L8 Dead ends - do not re-walk these

- `ZZ_IE_CTX` (`ShapeFix_Edge::FixVertexTolerance` / `FixIntersectingEdges`
  `Context()->CopyVertex`): it **adds** vertices (Honda read 14868 -> 14870) and
  does not move the written-file count at all. It is a duplicator, not the
  merger behind Honda `COUNTS.V` 14890/14889.
- Honda `COUNTS.V` round 3 (2026-12-04): two entries in this file had flatly
  contradicted each other - one said a single wire holds both duplicate vertices
  and retracted the "two bounds" reading, the other said the two sit in separate
  bounds and no wire can reach them. Resolving `EDGE_LOOP` -> `ORIENTED_EDGE` ->
  `EDGE_CURVE` -> `VERTEX_POINT` over the written file shows both are true of
  *different faces*: the original face `#704227` has the two vertices in its
  19-edge and 4-edge bounds, while the duplicate faces `#756583` / `#756610` each
  have one wire holding both. So the fix does reach them, and the cell is a
  **writer** sharing question (one read-shape vertex written as two
  `VERTEX_POINT`s), not a missing read-side merge. Do not re-derive the wire
  topology; it is tabulated in `notes/T001-residual-map.md`.
- `shhealing/shape_analysis_surface/mod.rs::value_of_uv` is a thin wrapper with
  no window/tail, and it is only reached from
  `step/read_topology/translate_poly_loop.rs` - it is **not** on the pcurve path.
- `Extrema_ExtFlag` (MIN/MAX gates) already exists in the port
  (`gen_ext_ps/engine.rs:700,:771`) and matches `Extrema_GenExtPS.cxx:978,:1081`.
- `pcurve_full/surface_projector/newton_uv.rs::value_of_uv` is faithful
  (`myUDelt` via `IsUClosed` cxx:672, the `du = min(myUDelt, UResolution)` window
  cxx:1345-1346, the offset-surface skip, the `disSurf > preci` Newton tail).
- The "port's `myCache` lacks the seeding projection" theory is **retracted**: a
  `TRACE getLineCache` proved the corner *is* in the cache at distance 0 with the
  correct UV, and a correct seed is then discarded. `occt_probe` cannot show the
  OCCT cache, so this line has no measurable end.
- "Reader bakes the assembly transforms, so the writer cannot dedup" is
  **retracted**: `SHARING_CENSUS=1` reports Honda `Solid occ=180 tshapes=151`, so
  the placement is a `TopLoc_Location`. `resolve_mapped_item` already keeps it.
- Filtering stderr for `PCSETRB` / `FIXADDPC` matches nothing - those tags never
  existed. The live ones are `PCSET`, `PCDIST`, `ZZ_UVB`, `ZZ_VBIND`, `ZZ_STEP_VP`,
  `ZZ_PORT_FC`.
- Don't try to match `TDB` `FACE[2074]`: OCCT's own writer is not idempotent
  there; matching it means degrading the port's stored tolerances.

### L9 Stop rule

A cell that has been drilled for more than one working hour with no new measured
fact is done: write the family, the mechanism and the cxx line into
`notes/T001-residual-map.md`, register it if the pair is stable, and move on.
Twenty-five physical causes are known; the remaining work is choice of scope, not
discovery.
