# T001 Scout — BRep residual map (2026-11-17)

> **Read `../../goal.md` -> `## Method lessons from the record-parity rung` first.**
> It records why the 109 `REAL` record-parity cells are six physical causes and
> not 109 defects, which four pcurve families they belong to, the harness trap
> (the script does not build), and the dead ends that must not be re-walked.
> This file is the per-cause evidence ledger; it is not a to-do list.

## CLOSED: G0 `modeling_gates` was red on `prim-prism` (mesh only) — 2026-12-04

`cargo test --offline --test modeling_gates` used to report

```text
mesh gate:
prim-prism: bbox max[2] ours 8 occt 4 (tol 0.000001)
```

`modeling_topology_matches_occt` and `modeling_gprop_matches_occt` always passed on
the same model, so the **shape** was right (volume `24`, area `52`, centroid exact)
and only the **tessellation** was wrong: all `6` faces / `24` nodes / `12`
triangles were present, everything was simply translated `+4` in `z`, with the far
corner of every lateral face at `z=8` instead of `z=4`.

Two independent defects, both in the mesh pipeline, neither in the sweep builder and
neither in the reader (so the earlier "the sweep applies `myLocation` twice" reading
was wrong):

1. **`BRep_Tool::UVPoints`'s planar fallback** (`BRep_Tool.cxx:1096-1109`) projects
   `BRep_Tool::Pnt` of the **placed** vertex (`Vf.Move(L.Inverted())` first). The
   port's `brep_tool/uv_parameter.rs::uv_points` dropped `V.Location()` whenever the
   *face* location was identity, so on this seed every edge reported `v = 0`:

   | edge | before (`UVPTS`) | after | OCCT branch |
   |---|---|---|---|
   | u=0 vertical | `(0,0)-(0,0)` | `(0,0)-(0,-4)` | `BRep_Tool::Pnt` of the placed vertex |
   | u=2 vertical | `(2,0)-(2,0)` | `(2,0)-(2,-4)` | same |
   | v=0 (bottom) | `(0,0)-(2,0)` | unchanged | same |
   | v=-4 (top) | `(0,0)-(2,0)` | `(0,-4)-(2,-4)` | same |

2. **Frontier nodes applied the wire-edge location to an already-world polyline.**
   `discretize_pcurves` fills the `MeshEdge` polyline as `Tessellate3d` does
   (`BRepMesh_EdgeDiscret.cxx:250-270`): the ends are `BRep_Tool::Pnt` of the edge
   vertices (world) and the interiors are `BRepAdaptor_Curve` samples at
   `BRep_Tool::Curve(E, L)`'s `L` (world). `collect_boundary_uv` then multiplied the
   point by the pcurve occurrence's `TopoDS` location a second time. On this seed the
   top edges are the profile's `TShape` under one `(0, 0, 4)` instance, so their
   polyline already read `z = 4` and the extra transform produced `z = 8`
   (`BPUV` showed `p3d=[..,4]` with `occ_z=4` on the same edge). Both registration
   loops now take the polyline verbatim, which is what
   `BRepMesh_NodeInsertionMeshAlgo` does with `ICurve::GetPoint`.
   Related and needed for the same reason: the model builder's edge map was keyed by
   the `TShape` address alone; `BRepMesh_ModelBuilder` uses
   `TopTools_DataMapOfShapeInteger`, i.e. `TopTools_ShapeMapHasher` = `TShape` +
   `Location`, so one profile edge reused under a second location is **two** mesh
   edges each with its own `BRep_Tool::Curve(E, L)`. The key is now
   `topo_tools::shape_map_key`.

The seed's format is what exposes all of this: `data/modeling/prim-prism.brep` carries
`Curve2ds 0` (**no pcurves**, so they are computed on read) and exactly `Locations 1` —
a single translation `(0, 0, 4)`. The file lists only `8` curves: the 4 vertical lines
plus the 4 **base** horizontal lines, so the top edges reuse the base 3D curves and are
placed purely by that location (`BRepSweep_Translation` `myCopy == false`,
`BRepSweep_Translation.cxx:152-162` copies and translates only for
`aDirV.Index() == 2`).

Verification after both fixes:

| gate | result |
|---|---|
| `--test modeling_gates` | `3 passed` (was 1 failing) |
| `--test step_obj_gates` | `4 passed` |
| `record_parity -Set l0 -Modes read,rt-brep` | `10 / 10 OK` |
| `record_parity -Set l1 -Modes read,rt-brep` | `8 / 8 OK` |
| `record_parity -Set l2 -Modes read,rt-brep` | `0 STRUCT / 0 REAL`, `3 THRESH` + `1 TINY` (subset of the recorded 9 THRESH / 3 TINY full matrix) |
| `record_parity -Set iges -Modes read,rt-brep` | `0 STRUCT / 0 REAL`, `2 THRESH` (`hammer` mesh counts; the recorded full matrix has 7) |
| `record_parity -Set brep -Modes read,rt-brep` | `24 / 24 OK` |
| `record_parity -Set occ -Modes read` | `0 STRUCT / 1 REAL` (`T0M` strip family, unchanged) |
| `--lib` | `966 passed, 6 failed`, all 6 pre-existing in `bopds` / `pave_blocks` (they fail identically with the meshing change stashed) |

A third, latent instance of the same frame confusion was closed with them: the
interior samples of the polyline were taken from `MeshEdge::curve` (the registry curve,
no instance location) while the ends came from `BRep_Tool::Pnt` (world). No seed
exercises it — the prism's located edges are lines, so the polyline is `n = 2` — but a
located *curved* generating curve would have put its interiors back at the origin.
`discretize_pcurves` now samples the composed curve, keeping the same `Arc` when the
location is identity (`modeling_gates` `3 passed`, `step_obj_gates` `4 passed`, and
the `l0` / `l1` / `l2` / `iges` / `brep` rungs re-run afterwards, all `0 STRUCT`,
`0 REAL`, with only the recorded `THRESH` / `TINY` mesh-count cells).

The `modeling_probe.cpp` header claims the deflection-0.1 mesh "matches exactly" for
this model; it is now true again. The header's other prism claim is stale in the
opposite direction (it recorded volume `16` vs `24`, which passes).

## Counts (`crates/occt-topo/src`, literal `UNPORTED`)

| Domain | Markers | Gate that already exercises path |
|---|---|---|
| topopebrep | ~103 | `pave_filler_gates` (box DS); G1 BOP lib (`fuse_box_cylinder_is_closed_solid`) — planar/faceted only |
| brep_offset | ~29 | `intersection_offset_exchange_gates::offset_polygon_and_shell`; G4 `Offset.step` / `OffsetPlaneHoleEdge.step` via `step_obj_gates` |
| brep_fill | ~17 | No MODELS row; park unless a live gate already calls fill |
| shhealing | ~13 | G3 `T0M` / `acs10` / `TDB` / `a3n00` (heal+seam drift tolerances) |
| blend | ~9 | `curved_boolean_xcaf_gates::curved_face_fillet_sphere_plane`; `fillet_curved` lib |
| meshing | ~8 | G2/G3 `step_obj_gates` + `export_data_obj` |
| pcurve | ~6 | Same G2/G3; put_pcurve / make_pcurve arms |
| bop_* | ~6 | G1 + `bopalgo_builder_gates` + `boolean_mesh_exchange_gates` |

Total ~245 markers in `occt-topo` src.

## Hot spots (sample)

- topopebrep: `face_edge_filler`, `kpart`, `line_inter`, `shape_intersector2d` (HBoxTool arms)
- brep_offset: `shell_offset` general offset registered; `allow_c0` now ported (see the `SetBasisSurface` section below), and the `Geom_OffsetCurve` counterpart (`SetBasisCurve`) is ported as well
- brep_fill: `UnifySameDomain`, some `MakeFace` / ExtPC project arms
- bop: polygon/triangulation arms; CUT21; planar gate notes (audit A5)

## Verdict

Largest **actionable** residual with a live baseline is **brep_offset** (offset_shell
gate + Offset* MODELS). brep_fill stays parked (no fixture).

The marker count above must not be read as work remaining. Sampling the
`topopebrep` ~103 (2026-12-04) shows they are overwhelmingly *not* missing
behaviour: the files' own `UNPORTED:` headers say so in almost every case -
`make_faces.rs` / `corr_iso` / `curve_topology_wes` / `ffsfs` / `fregu` /
`grid_ff` / `grid_ff_edges` / `grid_ss_faces` / `grid_ss_split` /
`gwes_make_faces` / `make_solids` / `section_edge_split` list only the
`OCCT_DEBUG` trace/dump blocks; `fill_2d` / `on_parts` / `pieces_on` list only the
commented-back-out C++ lines OCCT keeps beside the live ones; `fregu`'s
`FUN_setInternal` sits inside a `/* */` in OCCT; `merge_iskole` and
`ds/export` are unreachable from the build pipeline. Several say "UNPORTED:
nothing" outright. The two biggest citation blocks are already done and their
comments are stale: `on/wes2.rs` states "nothing left in the `yapXX` chain" while a
`Wes2Ctx` field comment still cites `cxx:1605-3123`, and `wes2_fcx.rs` says the same
for `cxx:2074-3123`. So `topopebrep` is effectively ported and the ~103 figure is a
trace/dead-code census, not a backlog.

The one genuinely red gate found while sampling was the `prim-prism` mesh cell
recorded at the top of this file, now closed.

## Record-parity mode matrix (2026-12-02, release)

Full ladder run of 2026-12-02 18:53-21:26 (release, **OCCT 8.0.0 probe**: the
installed distribution is `D:\source\occt-8.0.0` and `specs/occt_probe/probe.bat`
links it; `Standard_Version.hxx` there is `OCC_VERSION_COMPLETE "8.0.0"`. No 8.0.1
install exists on the machine, so every number below is against 8.0.0. The
`D:\source\OCCT-src` tree used to read control flow is 8.0.1, which is where the
few documented source/probe skews come from).

Every rung is run as one matrix over the seven modes the round trip defines:

```text
powershell -NoProfile -File specs\record_parity\run_record_parity.ps1
    -Set l0|l1|l2|iges|brep|occ|flex
    -Modes read,rt-step,x-step,rt-brep,x-brep,rt-iges,x-iges
```

| mode | what it grades |
|---|---|
| `read` | source file -> in-memory BRep + heal, both readers |
| `rt-step` / `rt-brep` / `rt-iges` | each engine writes the format, both engines read that file back |
| `x-step` / `x-brep` / `x-iges` | the **port** writes the format, both engines read that file back |

A record is graded in four bands: `STRUCT` and `REAL` fail the gate; `KNIFE`
(documented exact pair in `specs/record_parity/knife_edge.txt`), `THRESH`
(mesh counts, a deflection tie-break) and `TINY` (below 1e-6 relative) do not.
The run's summary line counts each record under its **leading** band, so a
`STRUCT` record can still carry `REAL` cells; the per-cell lists below are read
from `.target-gate/record/<stem>.occ|<port>.<mode>.txt` and the `.diff.txt`
beside them.

### Small and medium rungs: zero STRUCT, zero REAL

Re-run 2026-12-02 (release, OCCT 8.0.0 probe), full seven-mode matrix per rung,
after the `BRepGProp` shared-solid cache and the one-`SHAPE_REPRESENTATION`-per-
assembly-level writer fixes:

| rung | models | records | STRUCT | REAL | KNIFE / THRESH / TINY |
|---|---|---|---|---|---|
| `l0` | Cube, Cylinder, Cone, Sphere, Torus | 35 | 0 | 0 | 2 TINY (`Torus` centroid) |
| `l1` | Extrusion, rev, OffsetPlaneHoleEdge, HoledPlate | 28 | 0 | 0 | none |
| `l2` | Offset, screw, Shape, Shape-1, Shape-2, linkrods | 42 | 0 | 0 | 9 THRESH, 3 TINY |
| `iges` | hammer, bearing | 14 | 0 | 0 | 7 THRESH |
| `brep` | 12 `data/modeling/prim-*` seeds | 84 | 0 | 0 | 4 THRESH |
| `occ` | a3n00, acs10, ATU01038, bottom, motoc, T0M, TDB, top | 56 | 2 | 7 | 4 `read` + 3 write-mode records, all the `T0M` `FACE[44]/[46]/[47]/[52 or 53]` strip family at `OCCT +/- 3.5e-4` (one contour sliver, audited 2026-12-04); everything else `T0M`/`TDB` KNIFE- or THRESH-only; `acs10` carries 5 REAL cells under its STRUCT |

`flex` is the last rung and the only one with `REAL` cells **inside a registered
family**; its per-mode table is the next section. Ladder totals: **39 models x 7
modes = 273 records**, which is exactly the record count the seven rung runs
produced, so no cell is missing from the matrix.

Re-run 2026-12-03 on a fresh `release` build of the then-current tree (the one
carrying the `--ptuv` `SetFlag(MIN)` diagnostic change and the uncommitted
`shhealing`/`step-format` work; the `DOGS_FIX_TIME`/`DOGS_PCCHECK_TIME`
instrumentation that landed later in `gen_ext_ps/engine.rs`,
`projection_cache/line_pcurve.rs` and `surface_projector/curve_projection.rs` is
gated off by default and cannot change these numbers): **every rung reproduced
the table above cell for cell** - `l0` 35 records / 2 TINY, `l1` 28 / none, `l2`
42 / 9 THRESH + 3 TINY, `iges` 14 / 7 THRESH, `brep` 84 / 4 THRESH - so there is
no regression to attribute and the rung table may be quoted from either date.

The `occ` rung does **not** reproduce that day's reading any more and the "0 REAL
outside `read`" phrasing in the table must not be quoted: measured on `release`
at HEAD `6d7ac598` (2026-12-04, OCCT 8.0.0 probe), `occ` `read` alone is **2 REAL
records / 16 REAL cells**, and it is identical with the `allowC0` port stashed,
so it is the committed state and not a regression from that change:

```text
REAL T0M read  FACE[18] [60] [64] bbox  FACE[44] [46] [47] [53] area
               FACE[68] [75] [114] [143] [148] [247] [265] bbox
REAL TDB read  FACE[214] [325] bbox
records: 8  structural: 0  real: 2  knife-only: 0  threshold-only: 3  tiny-only: 1
```

Re-verified 2026-12-04 on a fresh `release` build of HEAD `ab53e1ae`
(`-Only T0M,TDB -Set occ -Modes read`): `T0M` is **14 REAL cells** (the ten bbox
cells listed above plus the four strip areas) with `FACE[224]` and `FACE[1760]`
KNIFE, and `TDB` is the two bbox cells with four TINY areas. So the bbox family is
**12 cells** (`T0M` 10 + `TDB` 2) plus the KNIFE twin `[224]`, not the nine `T0M`
cells an earlier note listed: `FACE[64]` is REAL (all twelve are measured below
and every one is the same straddle flip). They are **not** part of the four-cell
strip family recorded below.

#### The `BndLib` window `bbox` cells: an arm flip, not a missing branch

The cell is `BRepBndLib::Add(face, box, false)` (`BRepBndLib.cxx:81-138`) ->
`BndLib_AddSurface::Add(BRepAdaptor_Surface(face), tol, box)`
(`BndLib_AddSurface.cxx:24-32`; `Initialize(F)` defaults `Restriction = true`, so
the window is `BRepTools::UVBounds`) -> `GeomBndLib_BSplineSurface::Box(uv, tol)`
(`GeomBndLib_BSplineSurface.cxx:71-182`). That last function has exactly two arms
with a hard `1e-9` gate between them: the **control-point hull** of the selected
pole range (`:88-151`) when every window bound is within
`aPTol = Precision::Parametric(Confusion()) = 1e-9` of the surface's own range
(`:85-86`), otherwise a `GeomGridEval_Surface` **sample grid** over the window
(`:153-181`). The port carries both arms and the same
`PARAMETRIC_CONFUSION = CONFUSION * 0.01` (`geom_bnd_lib/surface3d.rs:43`,
`:435-523`: gate `:442-445`, hull `:447-508`, grid `:510-523`).

Evidence that OCCT's value is the hull arm and exact: `T0M` `FACE[148]` is surface
`#190` of `data/occ/T0M.stp` (4x5 poles, U knots `(0,1)` mult `(4,4)`, V knots
`(0,0.25872656356107,0.60369531497583)` mult `(4,1,4)`). Its 20 control points
`#48028..#48047` hull to `x[10.7768086833997,16.8228980699472]`
`y[-116.066556677879,-114.107953473341] z[-216.915207917512,-211.457079317419]`,
and OCCT's box is that hull enlarged by exactly the face tolerance `1e-7` on all
six sides (`zz_facebox_dbg` / `--facepc` / port `FACEBOX` all agree on the face
identity: OCCT index 484, port index 485, same knots and pole counts). The port's
box for the same face is **not** that hull: its y range
`[-115.9296625,-114.1331423]` is strictly inside it (a sampled grid cannot reach
the control net), while x max / z min overshoot the hull by `1.5e-7` / `2.1e-7`
because the port's window `VMin = -2.704354448e-8` is below the surface start, so
the grid evaluates the first span outside its domain. Both sides run the arm their
own window selects; nothing in the branch or the hull is wrong.

Why the windows differ: `BRepTools::AddUVBounds` (`BRepTools.cxx:126-158`) unions
the per-edge pcurve boxes, and the per-edge box (`:172-367`) clamps a bound to the
surface range only when the box **straddles** it
(`(aXmin < aUmax) && (aUmax < aXmax)`, `:276-279`). Both sides build the same 2-pole degree-1
line pcurve for the same edge, but the near UV endpoint differs in the last bits,
so one box straddles the exact surface bound and one does not. Measured on `T0M`
`FACE[143]` edge 4: port box `(0.99999999999994427 .. 1.000000016155139)`, OCCT
box `(1.0000000000000331 .. 1.0000000161551399)` - `8.9e-14` apart, one just below
and one just above `u = 1`. OCCT therefore keeps `UMax = 1.000000016155` (outside
by `1.6e-8 > 1e-9` -> grid arm), the port clamps to `1.0` (inside -> hull arm).
The port's `ZZ_UVB` trace prints the same decision:
`verified=false ... box=(0.99999999999994427,...,1.00000000000000000,...)`.

The arms therefore swap **per face and in both directions** - neither side is
uniformly the port's error:

| side | faces | arm |
|---|---|---|
| OCCT window outside, port window inside | `T0M` `[68]` `[143]`, `TDB` `[214]` | OCCT grid, port hull |
| port window outside, OCCT window inside | `T0M` `[148]`, `TDB` `[325]` | port grid, OCCT hull |

`TDB` `FACE[214]` is the cleanest pair: `BRepTools::UVBounds` `VMin` is
`-2.7044e-8` on the OCCT side and `0.0` on the port side for the same surface, so
OCCT samples (y min `14.80638467`) and the port hulls (y min `14.55694477`,
i.e. the loose control-net value). `TDB` `FACE[325]` is the mirror: OCCT
`UMax = 1.0` (hull) against the port's `1.0000006835371722` (grid).

All twelve cells were then traced arm for arm: `T0M` `[68]` `[143]` `[148]`,
`TDB` `[214]` `[325]` earlier, and on 2026-12-04 the six that had never been
measured (`T0M` `[18]` `[60]` `[75]` `[114]` `[247]` `[265]`, `probe --facepc` for
`UVBOUNDS` plus `record_dump --faceuv` for the port window):

| face | OCCT window | port window | arm |
|---|---|---|---|
| `T0M[18]` | `U=[0,1]` (hull out) | `UMin=-2.3668e-4` | OCCT hull, port grid |
| `T0M[60]` | `UMin=-3.6479e-3` | `U=[0,1.00000000000000111]` | OCCT grid, port hull |
| `T0M[68]` | `UMax` outside | `UMax` clamped | OCCT grid, port hull |
| `T0M[75]` | `UMin=-5.9561e-4` | `U=[0,1.00000000000000089]` | OCCT grid, port hull |
| `T0M[114]` | `U=[0,1.0000000000000704]` | `UMin=-3.1771e-5` | OCCT hull, port grid |
| `T0M[143]` | `UMax=1.000000016155` | `UMax=1.0` | OCCT grid, port hull |
| `T0M[148]` | `VMin=0` | `VMin=-2.7044e-8` | OCCT hull, port grid |
| `T0M[247]` | `U=[0,1]` (hull out) | `UMin=-4.1042e-5` | OCCT hull, port grid |
| `T0M[265]` | `U=[0,1]` (`VMin=-2.3e-15`) | `UMin=-1.4740e-4` | OCCT hull, port grid |
| `TDB[214]` | `VMin=-2.7044e-8` | `VMin=0` | OCCT grid, port hull |
| `TDB[325]` | `UMax=1.0` | `UMax=1.0000006835371722` | OCCT hull, port grid |

Five windows sit exactly on the surface range and seven carry an overshoot between
`2.3e-15` and `3.6e-3`, and the arms split 7/5 in both directions. On `T0M` 584
faces have a finite surface range and OCCT puts 38 of them on the grid arm, so the
arm itself is normal; only these twelve flips are graded.

`T0M` `FACE[64]` first looked like an exception - the port's window is
`U=[-0.00393553857376185, 1.00000000000000266]` against OCCT's `[0,1]`, a `3.9e-3`
gap, four orders above the other ties - and measurement refutes that: the `3.9e-3`
is the **shared** bow of the pcurve, not a port error. Both sides build the same
2-pole `u~0` pcurve and its far endpoint agrees to the last bit:

| side | pcurve | near endpoint | far endpoint |
|---|---|---|---|
| OCCT | `Geom2d_BSplineCurve deg=1 npoles=2` | `(2.7097886444628942e-14, -5.4590954464662707e-15)` | `(-0.0039355385737618528, 0.053745488420478271)` |
| port | `npoles=2` (`c3d=Ellipse`) | `(-7.362e-14, 3.5e-16)` | `(-0.00393553857376185, 0.05374548842047827)` |

Only the **near** endpoint's sign differs, by `1.0e-13`. OCCT's box therefore
straddles `u = 0` (`xmax = +2.7e-14`), the clamp fires and the window becomes
`[0,1]`; the port's stops `7.4e-14` short of the bound, the straddle test cannot
fire, and `UMin = -0.00394` survives into the gate. `UVEDGE` prints the port's
clamped box verbatim:
`(-0.00393553857376185, 3.5e-16, -7.36e-14, 0.05374548842047827)`.

Every one of the twelve rows is therefore the same statement: one 2-pole pcurve
whose corner endpoint lands within `1e-13` of a surface bound, one side's straddle
test firing and the other's not, and the hull/grid arm following. There is no
missing `.cxx` branch, no predicate and no epsilon to add; the whole family is the
round-off class and is parked. `t0m-face64-pcurve` is closed as a misreading.

| band | cells | meaning |
|---|---|---|
| `STRUCT` | 4 | 2 `acs10` (OCCT IGES reader defect, below) + 2 Honda `COUNTS.V` |
| `REAL` | 16 in `occ` `read` (14 `T0M` + 2 `TDB`; see the correction above) | the 12 `BndLib` window bbox cells (all twelve round-off straddle flips) and the four `T0M` strip areas (one contour sliver) |

The two `occ` `STRUCT` records are both `acs10` `rt-iges` / `x-iges`, three fields
each (`VALID 0/1`, `COUNTS.E 3764/3763`, `FACE[0] edges 5/4`), plus the five cells
`VOLUME`, `AREA`, `CENTROID`, `FACE[0] area`, `FACE[0] bbox` that follow from the
one collapsed face: OCCT-side non-idempotency, analysed below.

### `flex` rung: per-mode REAL cells

`flex` is the only rung with `REAL` cells left. Neither model fails a decision
(`STRUCT`) except Honda's written files, and neither model is clean. `end4` is
fully clean in all seven modes as of 2026-12-02 (its last `REAL` cell,
`FACE[399]` bbox on `rt-step`/`x-step`, is now the `end4-xs-pcurve-pick` KNIFE
family, section below).

| model | mode | STRUCT | REAL cells |
|---|---|---|---|
| `end4` | `read` | 0 | clean; `FACE[434]`/`[435]`/`[436]` bbox + `FACE[275]`/`[276]` area are KNIFE |
| `end4` | `rt-step` | 0 | clean; `FACE[243]`/`[245]`/`[246]`/`[531]`/`[532]`/`[533]`/`[399]` bbox + `FACE[275]`/`[276]` area are KNIFE |
| `end4` | `x-step` | 0 | clean; `FACE[399]` bbox is KNIFE |
| `end4` | `rt-brep` | 0 | clean; `FACE[434]`/`[435]`/`[436]` bbox + `FACE[275]`/`[276]` area are KNIFE |
| `end4` | `x-brep` | 0 | clean |
| `end4` | `rt-iges` | 0 | clean; `FACE[275]`/`[276]` area KNIFE only |
| `end4` | `x-iges` | 0 | clean |
| `Honda` | `read` | 0 | 3: `FACE[527]`/`[2010]`/`[2250]` area; 9 KNIFE; `VOLUME`/`CENTROID` now TINY |
| `Honda` | `rt-step` | 1: `COUNTS.V` 14890/14889 | 14: 10 FACE area (`[1482]`, `[1722]`, `[1724]`, `[1737]`, `[1739]`, `[1740]`, `[1821]`, `[2010]`, `[2250]`, `[2312]`), 4 FACE bbox |
| `Honda` | `x-step` | 1: `COUNTS.V` 14890/14889 | 5: `FACE[1482]`/`[2312]` area, 3 FACE bbox |
| `Honda` | `rt-brep` | 0 | 12: `FACE[527]`/`[2010]`/`[2250]` area, 9 FACE bbox |
| `Honda` | `x-brep` | 0 | clean |
| `Honda` | `rt-iges` | 0 | 8: 3 FACE area, 5 FACE bbox |
| `Honda` | `x-iges` | 0 | 1: `FACE[8458]` bbox |

Four families account for all of it: (a) the degenerate-pole pcurve endpoint
(`end4` `FACE[275]`/`[276]`, Honda `FACE[527]`/`[2010]`/`[2250]` — the parked
`pole-endpoint-rule` / `pole-window-rule`; measured split and the still-unpinned
tie-break in the next section);
(b) writer-side pcurves, which
only show on files the port wrote (Honda `COUNTS.V`, and the `rt-step`/`x-step`
FACE area cells);
(c) the same `BSplCLib::Hunt` pole-range tie on a bbox whose area matches
exactly, in three measured flavours: `end4-bbox-knot-hunt` (`read`/`rt-brep`
`FACE[434]`/`[435]`/`[436]`, the trim window's `umax` lands on the knot on one
side and one ulp above it on the other), and `end4-rtstep-line-tilt` (`rt-step`
`FACE[243]`/`[245]`/`[246]`/`[531]`/`[532]`/`[533]`, where the written
`Geom2d_Line` pcurve's direction component decides the same thing), and
`end4-xs-pcurve-pick` (`rt-step`/`x-step` `FACE[399]`, where the `XSAlgo`
pcurve-check re-projection verdict picks a different pcurve on each side, so
`umax` is the knot bit for bit on one engine and the knot plus 1.8e-13 on the
other; section below).

`flex` totals for the 2026-12-02 run: 14 records, 2 `STRUCT`, 4 `REAL`-leading
records, 5 `KNIFE`-only. `end4` contributes neither a `STRUCT` nor a `REAL`
record in any of the seven modes — every cell it still shows is registered
knife. All four remaining `REAL`-leading records are Honda, and every one of them
is an already-analysed family above whose `read` twin is registered while the
written-file modes are not:

* `read` 3 area (`FACE[527]`/`[2010]`/`[2250]`, `pole-endpoint-rule`): the same
  record used to carry 13 `REAL` cells. Its 9 bbox cells are now the registered
  `uv-clamp-equality` knife family, and `VOLUME` / `CENTROID` became `TINY` after
  the `BRepGProp` shared-solid cache, so this row is a reduction in failing cells
  rather than a re-grading of them.
* `rt-brep` / `rt-iges` bbox cells: the same `uv-clamp-equality`
  (`BRepTools.cxx:270-280` strict-inequality clamp feeding the
  `GeomBndLib_BSplineSurface::Box` hull/grid switch) and `BndLib` torus
  `pi/4`-sampling families the `read` mode already documents cell by cell. They
  are **reported here, not registered in `knife_edge.txt`**: each written-file
  mode sees different pcurve text, so their value pairs are new numbers that need
  their own measured evidence first, and adding entries to turn the gate green
  would be re-grading a single model.
* `rt-step`/`x-step` area cells (`FACE[1482]`, `FACE[1722]`/`[1724]`/`[1737]`/
  `[1739]`/`[1740]`/`[1821]`, `FACE[2312]`, and the pole-row `FACE[2010]`/
  `[2250]`): writer-side pcurves on the file the port wrote — `x-step` keeps only
  `FACE[1482]` and `FACE[2312]`, and the rest match exactly when both readers open
  the port's own text.

### Honda `FACE[527]` area 0.369245 vs 0.369086: one boundary-edge pcurve, one bad foot

Untangled 2026-12-03 on the `read` instance (`pole-endpoint-rule` family). First time
this cell is pinned to one specific edge rather than "pole row" in general.

Pairing is not the issue. On `data/occ/flex/Honda GX390 horizontal shaft.stp` the
OCCT face carrying the recorded area is `TopExp` index 5064: `BRepGProp` area
`0.369245284`, `BRepTools::UVBounds` `(0,1) x (-0.0423563357033492,
0.00027862086290915411)` — exactly the port's `FACEUV idx=8030`. Same face, same
domain.

The source holds no pcurves (`PCURVE` 0, `SURFACE_CURVE` 0, `SEAM_CURVE` 0 against
21127 `EDGE_CURVE`), so all four boundary pcurves are computed on both sides.
Per-edge class (`specs/occt_probe/zz_face_pc_compare` vs `record_dump --faceuv`).
`zz_face_pc_compare` is untracked scratch by the same
`specs/occt_probe/.gitignore:74-81` policy; it selects the face by `BRepGProp` area
bracket and, per edge of that face, prints `BRepAdaptor_Curve2d`'s
`GetType()` / `Degree()` / `NbPoles()` plus the `BRep_Tool::Curve` class, which is all
this table needs:

| edge | OCCT | port |
|---|---|---|
| `v = vmin`, 3D `Circle`, range `0..1.439006823439` | `Geom2d_BSplineCurve` deg 1 poles 2 | identical (deg 1 poles 2) |
| `u ~ 1`, 3D `BSpline` deg 3 poles 47 | deg 3 poles 47 | deg 3 poles 47, poles agree to 1e-10 |
| `v = vmax`, no 3D curve | `Geom2d_Line` | straight UV line at `v = vmax` |
| `u ~ 0`, 3D `BSpline` deg 3 poles 47 | deg 1 poles 2: `P1 (-6.26e-15, -0.0423563357033492)`, `P2 (1.1363636363721372e-4, 0.00027862086290915411)` | deg 3 poles 47, `u` wanders as far as 0.5814 |

Exactly one of the four differs, and it is the boundary on the strip's degenerate
`u = 0` row. A 2-point line there versus a 47-pole wander is what moves the UV
contour enclosure and hence the 4.3e-4 relative area.

The branch is the `getLine` shortcut (`ShapeConstruct_ProjectCurveOnSurface.cxx:1119`),
and what fails is the port's *probe*, not its line test. `IGES_TRACE=1
record_dump <src> --faceuv ...` prints one `TRACE getLine` per edge:

```
u~0 edge: n=45 hit=false  curve=(-197.73453543718202,-59.14612781403599,-49.827525948)-(-197.23772769575197,-58.7091891172497,-49.192525948)
          probes=(0.0000,-0.0424)(0.0000,0.0000)(0.0000,0.0000)(0.5814,0.0003)
u~1 edge: n=45 hit=false  probes=(0.5814,0.0003)(0.0000,0.0000)(0.0000,0.0000)(1.0000,-0.0424)
```

The shared far corner `(-197.23772769575197, -58.7091891172497, -49.192525948)` is
projected to `u = 0.5814` on *both* edges, so the probes are not collinear, `getLine`
bails, and both edges drop to the n=45 sampled fit. The twin face the port also
carries (`v = (-0.042354643321, 0.000280195808)`) takes the same code path and gets
the right answer:

```
TRACE getLineOk kind=bspline2 p1=(0.000000000000,-0.042354643321) p2=(0.000113636364,0.000280195808)
```

which is exactly OCCT's shape. So the machinery is capable of it: the `FACE[527]`
cell reduces to **one wrong foot at one corner**, `u = 0.5814` where OCCT returns
`u = 1.1364e-4`.

#### That corner is on a degenerate row, so `u` is not determined by projection

`v = vmax` is a collapsed row: the surface maps `u ∈ [0,1], v = 0.000278620863` to a
single point, so every `u` on it is an equally valid foot and the winner is decided
by roundoff. **Corrected 2026-12-03: the first oracle measurement here was wrong.**
`zz_extps` ran `Extrema_ExtPS` with a hard-coded `preci = 1e-7`, but the port's
`ValueOfUV` runs at `preci = 1e-2` (that `preci` is printed by `ZZ_VOU`). `preci`
scales `UResolution` / `VResolution` and therefore the expanded window, so the two
runs were not comparable and the `u = 0.4767` figure is **withdrawn**.

`zz_extps` now takes `preci` (`argv[7]`) and explicit `du` / `dv` overrides
(`argv[8]` / `argv[9]`) and calls `ShapeAnalysis_Surface::ValueOfUV` itself, which is
the authoritative oracle. At the port's own `preci` and window
(`preci = 1e-2`, `du = 0`, `dv = 1.326017966e-4`):

> **Reproducing this oracle.** `specs/occt_probe/.gitignore:74-81` deliberately keeps
> `zz_*.cpp` / `build_zz_*.bat` as untracked scratch, so `zz_extps.cpp` does not exist
> for anyone else. To rebuild it, the whole probe is the calls below against the face
> `TopExp` finds by `BRepGProp` area, with `P` the corner point:
>
> ```cpp
> GeomAdaptor_Surface aAdapt; aAdapt.Load(BRep_Tool::Surface(aFace));
> aAdapt.Bounds(uf, ul, vf, vl);
> // du/dv = min(0.05, UResolution(preci) / VResolution(preci)) by default; the
> // overrides exist because ShapeAnalysis_Surface::myUDelt can drive them to 0
> // when the two u boundary pole rows coincide on a collapsed v row.
> Extrema_ExtPS anExt; anExt.SetFlag(Extrema_ExtFlag_MIN);
> anExt.Initialize(aAdapt, uf - du, ul + du, vf - dv, vl + dv,
>                  Precision::PConfusion(), Precision::PConfusion());
> anExt.Perform(P);
> // per solution s: anExt.Point(s).Parameter(u, v) / anExt.SquareDistance(s)
> ShapeAnalysis_Surface aSAS(BRep_Tool::Surface(aFace));
> aSAS.ValueOfUV(P, preci);   // and aSAS.Gap()
> ```
>
> The `preci` argument is the whole point: it feeds `UResolution` / `VResolution` and
> therefore both the window and the resolution used below. Running the same probe at
> `1e-7` answers a different question.

```
VALUEOFUV preci=0.01 uv=(0.00011363636363721372,0.00027862086290915411) gap=7.5531728873092518e-14
performed=1 done=1 nbext=3
  sol 1 uv=(0.000113636364,0.000278620863) sqdist=5.705042067e-27 dist=7.553172887e-14
  sol 2 uv=(0.581376849894,0.000278620863) sqdist=8.077935669e-27 dist=8.987733680e-14
  sol 3 uv=(0.999886363636,0.000278620863) sqdist=8.532319551e-27 dist=9.237055565e-14
```

So OCCT's `ValueOfUV` returns `u = 1.1363636363721372e-4` — **bit-identical to the
endpoint it stored in the pcurve**. The earlier claim that `1/8800` "is not a
`ValueOfUV` answer" and must come from a cache seed is **retracted**; nothing outside
`ValueOfUV` is needed to explain OCCT's endpoint.

`du = 0` is also not a port defect. `sa_u_delt` returns `0` because the BSpline arm
reduces `delt` by `0.5 * UResolution(sqrt(distmin))` (`closed_state.rs`, mirroring
`cxx:785-786`), and `distmin = 0` here because the two `u` boundary pole rows coincide
at the collapsed `v = vmax` row. `ZZ_VOU` shows `sa_u_delt = 0`, `sa_v_delt =
2.131747828e-3`, `u_resolution(1e-2) = 7.600747289e-3`, `v_resolution(1e-2) =
1.326017966e-4`, `u_closed = false` — the resolutions match OCCT's exactly, and
`du = min(0, 7.6e-3) = 0` is the same formula OCCT uses.

#### The two sides enumerate the same three feet; only `v` and the stored residual differ

Same window, same `preci`, both dumps at 17 digits. `u` is **bit-identical on all
three feet**; only `v` moves, and with it the evaluated point by about one ulp of the
`197`-magnitude coordinate (`~2.8e-14`):

| # | `u` (both sides, identical) | `v` OCCT | `v` port | `sqdist` OCCT | `d2` port |
|---|---|---|---|---|---|
| 1 | `1.13636363637213719e-4` | `...90933615` | `...909414264` | `5.705042067e-27` | `9.744009901e-27` |
| 2 | `5.81376849894291725e-1` | `...90774947` | `...907429036` | `8.077935669e-27` | `8.532319551e-27` |
| 3 | `9.99886363636363629e-1` | `...9064687` | `...904432518` | `8.532319551e-27` | `8.532319551e-27` |

(`v_max = 0.00027862086290625`; every foot sits *above* it by `1e-15 .. 3e-15`, i.e.
inside the `dv = 1.326e-4` expansion, where the surface is no longer exactly
collapsed.)

`ValueOfUV` selects with a strict `dist2Min > dist2` scan
(`ShapeAnalysis_Surface.cxx:1359-1371`), so OCCT's ordering `5.70 < 8.08 < 8.53` keeps
foot 1 while the port's `9.74` pushes it to the back and foot 2 wins. The selection
rule on both sides is faithful; the *residual ordering* is what moves, and it moves
because of a sub-ulp difference in the converged `v`.

The port's `sol3` residual and its evaluated point are already bit-identical to OCCT's
`sol3`, so the surface evaluation itself is aligned. Confirmed independently: asking
OCCT to evaluate its own surface at the port's `u` values with `v` pinned to `v_max`
returns one and the same residual for all three:

```
EVAL portU[0] u=0.00011363636363721372 q=(-197.23772769575197,-58.709189117249792,-49.192525947999997) sqdist=8.53231955087046369e-27
EVAL portU[1] u=0.58137684989429173 q=(-197.23772769575197,-58.709189117249792,-49.192525947999997) sqdist=8.53231955087046369e-27
EVAL portU[2] u=0.99988636363636363 q=(-197.23772769575197,-58.709189117249792,-49.192525947999997) sqdist=8.53231955087046369e-27
```

i.e. `8.53231955087046369e-27` — exactly the port's `sol2`/`sol3` value. So the
port's dominant residual is the value the collapsed row really has, and the divergence
is confined to *how far off the row* each Newton run lands.

#### The `getLine` endpoint cache is real but not the cause

The cache census below is still valid: a hit occurs and `NextValueOfUV` is called with
a good seed. It is listed only to keep the dead end closed.

`getLine`'s `projectPoint` (`cxx:944-965`) tries `myCache` *before* `ValueOfUV`:

```cpp
for (int j = 0; j < aNbCache; ++j)
  if (aCachePnt.first.SquareDistance(thePoint) < aTol2)
  {
    theResult = aProjector.NextValueOfUV(aCachePnt.second, thePoint, ...);
```

A cache hit keeps the *previous* pcurve's `u` on the degenerate row instead of
re-projecting, so the endpoint is whatever `u` the preceding edge left there.

The port has this branch (`line_pcurve.rs:139-157`, byte-for-byte the same
`find` / `next_value_of_uv` / `value_of_uv` split) **and the hit does occur**.
Instrumenting the existing `IGES_TRACE` line with a cache census
(`TRACE getLineCache`) settles it — the corner is in `myCache` at distance 0:

```
TRACE getLine kind=Other n=45 cache_n=2 ... probes=(0.0000,-0.0424)(0,0)(0,0)(0.5814,0.0003)
TRACE getLineCache j=0 p3d=(-197.900234255846,-58.645634823564,-49.827525948000) uv=(1.000000000000,-0.042356335703) d0=5.272090e-1 d3=9.198799e-1
TRACE getLineCache j=1 p3d=(-197.237727695752,-58.709189117250,-49.192525948000) uv=(0.999983713580,0.000278620863) d0=9.170378e-1 d3=0.000000e+0
```

So "the port never seeds the cache" is **wrong and retracted**: `j=1` is the corner
itself with `d3 = 0`, and `NextValueOfUV` was called with
`prev = (0.999983713580, 0.000278620863)`. The seed is not what decides the answer
either, because `ShapeAnalysis_Surface::SurfaceNewton` immediately gives up on both
sides and both fall through to the global `ValueOfUV`:

```
ZZ_VOU2 in prev=(0.00000000000000000,0.00027862086290625) p=(-197.237727696,-58.709189117,-49.192525948)
ZZ_NEWT start prev=(0.00000000000000000,0.00027862086290625) win=[-0.00760074728918588,1.00760074728918592]x[-0.04248893749998253,0.00041122265953959] rsfirst2=8.532319551e-27
ZZ_NEWT it=0 break nrm2=5.888461187e-38
ZZ_VOU preci=1.000e-2 du=0.000000000e0 dv=1.326017966e-4 uclos=0 delt=(0.000000000e0,2.131747828e-3) res=(7.600747289e-3,1.326017966e-4) p=(-197.23772769575197117,-58.70918911724970002,-49.19252594799999656) win=[0.00000000000000000,1.00000000000000000]x[-0.04235633570334920,0.00027862086290625] ext=(0.5813768498942917,Some(0.00027862086290742904)) d=0.000000000
ZZ_VOU out=(0.58137684989429173,0.00027862086290743)
ZZ_VOU2 fallthrough -> (0.58137684989429173,0.00027862086290743)
```

`SurfaceNewton` breaks on iteration 0 because the normal degenerates
(`nrm2 = 5.89e-38`). That threshold is **not** the divergence: OCCT's
`SurfaceNewton` bails on exactly the same test, `nrm2 < 1e-10`
(`ShapeAnalysis_Surface.cxx:1093-1096`), and `NextValueOfUV` then falls through to
`ValueOfUV` (`cxx:1240`) on both sides.

`BRep_Tool::Curve` is null for all four edges of OCCT's `FACE 5064`
(`zz_face_pc_compare` prints `PCURVE_DEV` for 71 of 159 edges of this model, none
here), so every pcurve here comes from the projection path on both sides.

#### What is actually left: an ill-posed Newton right-hand side, now measured to the bit

Both sides run the same pipeline (`myCache` hit → `NextValueOfUV` → `SurfaceNewton`
bails on `nrm2 < 1e-10` → `ValueOfUV`), both enumerate the same three feet with
bit-identical `u` in the same window, and both apply the same strict-min scan. The
`v` each foot converges to differs by `1e-16 .. 2e-15`, which is what reorders the
residuals.

**Traced to the surface evaluation on 2026-12-03.** Feeding the *same* `(u, v)` to
both sides (`UVDBG` on the port, `zz_extps` argv 10/11 on OCCT) at the port's own k=2
point `(1.13636363637213718531e-4, 2.78620862907364634335e-4)`:

| quantity | port | OCCT | note |
|---|---|---|---|
| `d0.x` | `-197.237727695751971` | `-197.23772769575194` | differs by `3.1e-14` ≈ 1 ulp (`ulp(197) = 2.84e-14`) |
| `d1u` | `(5.277e-15, -1.780e-14, -7.9e-21)` | `(5.281e-15, -1.780e-14, -4.2e-20)` | `|Su| ≈ 1.9e-14`, both are cancellation residue |
| `d1v` | `16.95511654982109` | `16.95511654996772` | `8.6e-12` relative |
| `d2uu` | `-1.35e-22` | `2.73e-20` | both are noise around zero |
| `d2vv` | `34.88270282279019` | `34.88270536614375` | `7e-8` relative |
| `d2uv` | `4.74566656622647010` | `4.7456665662264683` | agrees |
| `jac` | `[[3.4452e-28, 9.8270e-13],[9.8270e-13, 476.05034037974]]` | `[[3.4477e-28, 1.2313e-12],[1.2313e-12, 476.05034038259]]` | |
| `ff` | `(1.264e-27, -9.757e-13)` | `(1.541e-27, -5.914e-13)` | |

The chain is now closed and it is **not** a missing branch:

1. The patch is catastrophically ill-conditioned. `Su ≈ 1.9e-14` while the poles span
   `197`, so `d11 = |Su|² + (S-P)·Suu ≈ 3.4e-28` is pure cancellation; the `d1v`
   discrepancy of `8.6e-12` relative is what the alternating basis-derivative sum
   (terms `~5e4`, result `17`, cancellation `~3000`) leaves behind, not an algorithm
   difference — `d2uv` and the mixed term agree to `1e-16`.
2. More importantly, the point being projected lies **about 3.6 ulp from the surface**:
   `|S - P| ≈ 1e-13` against `ulp(197) = 2.8e-14`. The Newton right-hand side is
   `ff = ((S-P).Su, (S-P).Sv)`, i.e. a dot product of a 3.6-ulp vector with a
   finite-difference scale. A 1-ulp difference in `d0.x` alone feeds
   `1 ulp x |Suv| ≈ 2.84e-14 x 4.75 = 1.35e-13` into `d12` and `ff2` — the exact
   magnitude of the observed `ff2` gap (`3.8e-13`) and of the `d12` gap (`2.5e-13`).
3. With the large singular value at `476`, a `3.8e-13` change in `ff2` moves the step
   by `8e-16` — the observed `1e-16`-scale `v` drift. From there the residual ordering
   flips, `ValueOfUV` keeps another foot, `getLine`'s collinearity test correctly
   rejects the line, and the pcurve becomes 47 poles instead of 2.

So the `v` tail is a *symptom* of a right-hand side that is roundoff-dominated by
construction: `ff` is `~1e-13`, i.e. a few ulp of the coordinates it is built from.
Its bits are not a portable property of the algorithm, so no branch, tolerance, window
or solver change can make them agree. `d0` itself already differs by 1 ulp at
magnitude `197` (a `3e-14` absolute `d0` difference is `4e-15` relative).

This also explains why the port's three residuals are all at or above OCCT's *worst*
one: it is not converging worse, it is stepping on a surface where the residual floor
is set by `ulp(coordinate)` against `|S-P|`, not by the algorithm.

Not registered and not re-graded. Recording it as a `KNIFE` entry would change this
model's verdict on the strength of an argument rather than a changed number, and the
same argument would then have to be re-litigated for `end4` `FACE[275]`/`[276]` and the
T0M/TDB pole families, so the cell stays `REAL` in the ladder. Nothing was patched:
there is nothing to patch without matching one compiler's rounding.

### Honda `FACE[2010]` / `FACE[2250]` area: the same one-edge signature, measured, and it points both ways

The other two Honda `read` `REAL` area cells were previously attributed to the
`FACE[527]` mechanism by family membership rather than by measurement. Both are
measured here. `FACE[2010]` (area `37.349744297676295` vs the port's
`37.354622304454928`, `1.3e-4` relative) is the **same signature on a different
surface class**: a full angular band, not a thin degenerate strip.

Pairing is exact. Port `--faceuv` on the port bbox
(`-5.32313146110214053, 69.6659552040233052, -179.065273444089968,
1.09941678248394004, 77.43224983397279, -169.544999899999993`) selects
`FACEUV idx=7313 type=BSpline U=[0,1] V=[-1.57079632679490011,-0.35675570466134199]`
`tol=1e-7`; `zz_face_pc_compare` on the area bracket `37.3496..37.3498` selects
OCCT face `4347` with `uv=(0.000000000000,1.000000000000,
-1.5707963267949028,-0.356755704661)` - same surface, same domain, same four edges.

`u` here is the angular direction (`u` in `[0,1]` wraps one full turn: the
`v = vmax` edge is a 3D `Circle`), so `u = 0` and `u = 1` are the same seam. Per
edge, port `--faceuv` against OCCT `zz_face_pc_compare`:

| edge | OCCT | port |
|---|---|---|
| `v = vmax`, 3D `Circle` | `Geom2d_BSplineCurve` deg 1 poles 2, `P1 (1.000000000000008, -0.35675570466135509)`, `P2 (-7.3675115953139873e-15, -0.35675570466134038)` | deg 1 poles 2, `UVPTS (1.00000000000000799, -0.35675570466135526) -> (-7.9e-16, -0.35675570466134354)` - agrees to `6.5e-15` |
| `u ~ 0`, 3D `Ellipse` | deg 3 poles 25, `P1 (0, -0.35675570466134199)`, `P19 (-0.00018795055656313544, -1.2948387237486985)`, `P25 (-2.3215279230526322e-05, -1.5707963267949001)` | deg 3 poles 25, `pcb [-0.00018795055655748, -1.57079632679490011, 0.00001472891302465, -0.35675570466134199]`, `UVPTS (0, ...) -> (-0.00002321527923402, -1.57079632679490011)` - every checked pole agrees to `2e-15` |
| `v = vmin`, no 3D curve | `Geom2d_Line` at `v = -1.570796326795`, from `u = -0.000023215279` to `u = 0.999886363636`, parameter range `(0, 0.999909578916)` | straight UV line at `v = -1.57079632679490011`, from `-0.00002321527923402` to **`1.00000000000000000`**, range `(0, 1.00002321527923410)` |
| `u ~ 1`, 3D `Ellipse` | **`Geom2d_BSplineCurve` deg 1 poles 2**, `P1 (0.9998863636363633, -1.5707963267949028)`, `P2 (0.99999999999999811, -0.35675570466134243)` | **deg 3 poles 25**, `pcb [0.99997706913816142, -1.57079632679490011, 1.00019063237836803, -0.35675570466134199]`, `UVPTS (1.0, -1.57079632679490011) -> (1.0, -0.35675570466134199)` |

So two of the four edges are identical to `1e-15` and exactly **one** differs, the
boundary on the `u = 1` seam - and it differs the same way as `FACE[527]`: OCCT
keeps a **2-pole deg-1 chord** whose span in `u` is `1.1e-4`, the port stores a
**25-pole deg-3** interpolant whose `u` wanders from `0.99997707` up to
`1.00019063`, i.e. `1.9e-4` *outside* the patch. The `v = vmin` line inherits the
moved corner, which is why its end reads `1.0` instead of `0.99988636`.

`0.9998863636363633 = 1 - 1/8800` and `1/8800 = (1/44)/100/2` is exactly
`Extrema`'s **last** grid sample for `[0,1]` with `usample = 44` - the mirror of
`FACE[527]`, where OCCT's winning foot was the *first* sample `+1/8800`. Both
faces therefore show the same signature: OCCT's corner `u` sits on an `Extrema`
grid sample because the solver never moves along the flat/periodic direction,
while the port's lands on `1.0` (a window bound). From there `getLine`'s
collinearity test rejects the chord on the port side and `Perform`'s tail stores
the interpolant (`ShapeConstruct_ProjectCurveOnSurface.cxx:769-771`), whose
overshoot contributes the `4.878e-3` of contour area.

`FACE[2250]` (area `5.7574322968056864` vs `5.7561973928486401`, `2.1e-4`
relative) is the third cell and it carries the **mirror image** of that signature,
which is the strongest evidence that the mechanism is a coin flip and not a
missing branch.

Pairing: port `--faceuv` on the port bbox selects `FACEUV idx=7856 type=BSpline
U=[1.1363636373605e-4, 1.0] V=[-1.57079632679490833, 1.57079632679489034]
tol=1e-7`; `zz_face_pc_compare` on `5.7574..5.7575` selects OCCT face `4890`
`uv=(0, 1, -1.5707963267948899, 1.5707963267948899)`. Seven edges per side:

| edge | OCCT (face `4890`) | port (`idx=7856`) |
|---|---|---|
| `e1` `0..0.17224`, 3D `BSpline` | `BSpline` deg 3 poles 25, `P1 (1.0000000000000033, 0.86955444318907316)`, `P25 (0.36770219344102478, 0.18093931357206552)` | poles 25, `UVPTS 1.00000000000000333,0.86955444318907249 -> 0.36770219344102650,0.18093931357208035` - agrees |
| `e2` `0.86954..1.57080` | `BSpline` deg 3 poles 25, `P1 (1.0000162499215282, 0.86955783888488658)`, `P25 (1.0000052257010508, 1.5707963267948899)` | poles 25, `UVPTS 1.00001624992154037,0.86955783888488869 -> 1.00000522570112116,1.57079632679488990` - agrees |
| `e3` `0..1.000005225701` | `Geom2d_Line`, `uv` from `1.000005225701` to **`-0.000000000000`** | line, `UVPTS 1.00000522570112116 -> 0.00011363636375905` (**`1/8800`**) |
| `e4` `4.71239..7.85398`, 3D `Ellipse` | **`BSpline` deg 3 poles 25**, `P1 (-3.2686877615048542e-15, 1.5707963267948899)`, `P25 (-4.689141944223036e-05, -1.5707963267948899)` | **analytic** (`npoles=None`), `pcb [1.1363636373605e-4, -1.57079632679490544, 1.1363636375904e-4, 1.57079632679489034]` |
| `e5` `0..1.000046891419`, no 3D curve | `Geom2d_Line`, `uv` from **`-0.000046891419`** to **`1.000000000000`** | line, `UVPTS 0.00011363636373605 -> 0.99988636363626349` |
| `e6` `4.71239..5.23726`, 3D `Ellipse` | **`BSpline` deg 3 poles 25**, `P1 (1.0, -1.5707963267948899)`, `P25 (0.99998693894300961, -1.045943787156828)` | **deg 1 poles 2**, `UVPTS 0.99988636363626349,-1.57079632679490833 -> 0.99998693894300450,-1.045943787156818` |
| `e7` `0..0.23476`, 3D `BSpline` | `BSpline` deg 3 poles 47, `P1 (0.36770219344102828, 0.18093931357206336)` | deg 3 poles 47, `UVPTS 0.36770219344103050 -> 0.99998693894298463,-1.045943787156819` - agrees |

Three of seven agree; the two seam edges (`u ~ 0`, `u ~ 1`) are where the sides
part, and here it is the **port** that stores the simple `2-pole` / analytic
pcurve while **OCCT** stores the 25-pole deg-3 interpolant - exactly reversed
from `FACE[527]` and `FACE[2010]`, on the same model, through the same code. That
is a direct demonstration that `getLine`'s accept/reject at a degenerate seam is
decided by rounding rather than by a ported branch, and it is consistent with the
tilt census already recorded for `end4` (the port has 101 exact `(0.,1.)`
directions against OCCT's 78, and 20 tilted against OCCT's 43 - both sides take
both outcomes).

The `v = +-pi/2` lines show the second-order consequence: OCCT's corner `u` is
exactly `0.0` and `1.0`, the port's is `1/8800 = 1.1363636373605e-4` and
`0.99988636363626349 = 1 - 1/8800`. Both values are again `Extrema` grid samples
for `usample = 44` (`(1/44)/100/2`), i.e. the corner projection stays on its
starting sample.

The cell therefore stays `REAL`, unpatched: matching either side's choice means
reproducing one compiler's rounding on a right-hand side built from a few ulp of
the coordinates.

### Honda `COUNTS.V` 14890/14889: one vertex in, two `VERTEX_POINT`s out

Measured 2026-12-02 on `.target-gate/record/Honda GX390 horizontal shaft.port.rt-step.step`
(the file the port wrote; `x-step` reads that same text with both engines and
reports the identical 14890/14889, so this is one file, two readers).

`record_dump <step> <out> --vertexrep` and `occt_probe <step> --vertexrep` give
14890 / 14889 vertices. Comparing the two censuses as multisets, every point
matches except one:

| | count at (218.13154181552, 91.674868726223, -31.11383601752) |
|---|---|
| port | 2 (`tol` 1e-7 and 8.515147360956e-4) |
| OCCT | 1 (`tol` 8.515147360956e-4) |

`SHARING V=94294` is equal on both sides, so the two engines put the same five
edge-endpoint slots on that point: the port splits them 3+2 over two vertices,
OCCT puts all five on one. The read shape has **one** vertex there
(`record_dump data/occ/flex/Honda\u2026.stp` census: single `n=10540`,
`tol=8.5151473529e-4`), so the two `VERTEX_POINT`s are produced while writing that
one vertex out; whether that is right is settled below.

The written text carries the duplicate explicitly:

```text
#702400=CARTESIAN_POINT('',(218.13154181552,91.674868726223,-31.11383601752));
#702401=VERTEX_POINT('',#702400);
#703421=CARTESIAN_POINT('',(218.13154181552,91.674868726223,-31.11383601752));
#703422=VERTEX_POINT('',#703421);
#703440=CARTESIAN_POINT('',(218.13154181552,91.674868726223,-31.11383601752));  <- unreferenced
```

Two distinct `VERTEX_POINT`s plus an orphaned point. Both faces that carry them
live in **one** `CLOSED_SHELL` (`#781749`, 908 faces), so on read they are reached
from **one** transfer root, not two: the `ZZ_STEP_VP` trace prints
`root=Some(781750)` for both `#702401` and `#703422`. The root-scoped bind is
therefore **not** where the two engines part (`resolve_vertex`
`step/read_topology/translate_tool.rs:112-157` makes one `TopoDS_Vertex` per
`VERTEX_POINT` per root, mirroring `StepToTopoDS_TranslateVertex.cxx:108`), and the
earlier "duplicated across roots" reading of the `#702xxx` / `#756xxx` blocks is
retracted.

What the port actually does inside that one root (traced with `ZZ_STEP_VP` +
`ZZ_VBIND`, both env-gated):

| event | loop | face |
|---|---|---|
| `ZZVP new #702401` | `#703417` | `#704079` |
| `ZZVP new #703422` | `#703721` | `#704079` |
| `VBIND2 vs2=702401 -> vs1=703422 (ec2 free)` | `#756433` | `#756435` |
| `ZZVP reuse #702401` returns the bound vertex | `#756460` | `#756462` |

`#703417` and `#703721` are the two bounds of the same face `#704079`, so each
`VERTEX_POINT` is created by its own loop. The cross-face bind of
`TranslateEdgeLoop.cxx:466-477` (`aTool.Bind(Vs2, V1)`) *does* fire, in loop
`#756433` of the duplicate face `#756435`, but only after both vertices exist:
`aTool.Bind` redirects later lookups (`#756460` already returns the merged vertex)
and cannot un-create the one the earlier loops used. That is exactly what the
`cxx` code says it does.

Face order is ruled out as the difference: all four faces belong to shell
`#781749`, where `#704079` is entry 79 and `#756129` / `#756435` / `#756462` are
entries 541 / 543 / 544, so OCCT visits `#704079` first too and runs the same
create-then-late-bind sequence.

**The collapse on the OCCT side is `ShapeFix_Wire::FixConnected`, measured**
(2026-12-03, patched `TKShHealing` with `zzReplace` hooks on every
`Context()->Replace` site, `specs/occt_probe/_dbg/run_patched.bat` with `ZZCTX`
+ `ZZREPL` + `ZZWIRE`, reading the port-written `rt-step` file). Near that point
the trace holds exactly four replaces, and the vertex one is

```text
ZZREPL old=000001DFCB572580 t7 new=000001DFCB5719A0 t7
ZZCTX wire-fixconnected-done1-b rec old=...572580 tol=0.000851515 -> new=...5719A0 tol=0.000851515
ZZREPL old=000001DFBF8B0900 t6 new=000001DFC0E70D00 t6 fv=...5719A0 lv=...5714A0
```

`t7` is `TopAbs_VERTEX`, `t6` is the edge; one vertex plus one `E2` replace and
**no** `E1` replace is exactly the DONE1 shape of
`ShapeFix_Wire.cxx:1519-1526` (`V = V1` when `V2` is not `E2`'s last vertex, so
`Replace(V2, V1)`) followed by `cxx:1760-1780`. The wire that carries it is a
**5-edge** bound whose junction pairs `lv=5719A0` with `fv=572580`, both
`tol = 8.515147e-4`:

```text
 ZZW m=3 e=...0F80 ori=0 fv=...572620 lv=...5719A0
 ZZW m=4 e=...0900 ori=0 fv=...572580 lv=...5714A0
```

So OCCT's DONE1 arm does span the two vertices, and the earlier "no per-wire fix
can reach them" reading is wrong as stated. **But it is only wrong about which
wire**: this 5-edge wire is not one of the two bounds of the original face, it is
the single bound of a *duplicate* face. The topology was resolved from the written
text on 2026-12-04 (one pass over
`.target-gate/record/Honda GX390 horizontal shaft.port.rt-step.step`, resolving
`EDGE_LOOP` -> `ORIENTED_EDGE` -> `EDGE_CURVE` -> `VERTEX_POINT`), with
`A = #702549` (tol `1e-7`) and `B = #703570` (tol `8.515147360956e-4`):

| face | bound | loop | edges | holds |
|---|---|---|---|---|
| `#704227` (original) | `#703566` | `#703565` | 19 | `A` |
| `#704227` (original) | `#703870` | `#703869` | 4 | `B` |
| `#704227` (original) | `#704226` | `#704225` | 5 | neither |
| `#756583` (duplicate) | `#756582` | `#756581` | 5 | **`A` and `B`** |
| `#756610` (duplicate) | `#756609` | `#756608` | 4 | **`A` and `B`** |

Both statements on file are therefore true of *different* faces and the
contradiction between them was only a missing qualifier:

- in the original face the two vertices are in **separate** bounds (19-edge outer,
  4-edge hole), so nothing inside that face can merge them;
- in the two duplicate faces each wire holds **both**, which is where OCCT's
  DONE1 replace actually fires (the `ZZW` trace above is the `#756581` shape).

That also explains the `ZZ_PORT_FC same=true` reading without a second theory: the
port's translation had already unified that junction in the duplicate wire, so its
own DONE1 arm had no split to fix there, while `A` and `B` both survive in the
original face's two bounds. The count therefore stays two on the port side.

This is a structural map only. It does **not** reopen the cell: the duplication is
produced by the writer from a read shape that holds a single vertex, and deciding
whether the writer may share one `VERTEX_POINT` across the two bounds of one face
is a scope decision, not a ported-branch gap - no graded cell outside Honda
`COUNTS.V` depends on it (verified on `hammer`/`bearing`/`a3n00` below).

Duplicate `VERTEX_POINT`s are not themselves the problem. Scanning the 74
port-written `.rt-step` / `.x-step` files of the small and medium rungs for
`VERTEX_POINT`s that land on one `CARTESIAN_POINT`, 42 carry some — `hammer` 142
raw (`VERTEX_POINT` rows, up to 4 on one point), `bearing` 484, `TDB` and `T0M`
thousands — and every one of those rungs is **0 STRUCT**.

Verified positively on three of them (`--vertexrep` census of the port-written file,
port vs `occt_probe`, points bucketed at 1e-6):

| model | vertices | distinct points | coincident points | multiplicity diff | tolerance diff |
|---|---|---|---|---|---|
| `hammer` | 208 / 208 | 65 | 64 | 0 | 6 |
| `bearing` | 925 / 925 | 285 | 260 | 0 | 0 |
| `a3n00` | 367 / 367 | 366 | 1 | 0 | 0 |

Counts, coincidence multiplicity and (except `hammer`) tolerances agree exactly, so
two engines given the same coincident `VERTEX_POINT`s produce the same set of
vertices — the read side has no dial to turn here. The six `hammer` cells are
relative 1.2e-6..1.3e-6 on tolerances around 3e-6..8e-6, e.g.
`5.50926236674818e-6` vs `5.50926952347645e-6`; they come from the max-deviation
search that seeds `FixVertexTolerance`, are not a graded field, and `hammer` is
0 REAL. The Honda cell is therefore one junction on one written file, not a
missing read-side dedup rule.

Residual, stated precisely: within one root, OCCT ends with **one** vertex carrying
all five edge-endpoint slots at that point, the port with **two** (3+2, tolerances
1e-7 and 8.515147360956e-4). Structurally the two sit in the *same* face
`#704079`: `#703417` is its 19-edge outer bound and `#703721` its 4-edge hole
bound, and each `EDGE_CURVE` that ends there is shared with a duplicate face further
down the shell. Both engines create the second vertex before the bind that would
have suppressed it. (The parenthetical ids in this paragraph are the ones the
2026-12-02 `--vertexrep` census printed; the 2026-12-04 topology table above keys
the same structure to `#704227` / `#703566` / `#703870` / `A = #702549` /
`B = #703570` in the current written file, so read them as "the original face and
its two bounds", not as stable entity numbers.)

Within that face nothing can merge the two, but a wire that holds both does exist:
the single bounds of the duplicate faces `#756583` and `#756610` each contain both
vertices, and that is the wire on which OCCT's DONE1 arm fires. So the cell is not
"a fix that cannot reach them"; it is a writer that puts one read-shape vertex on
two different `VERTEX_POINT`s and lets a duplicate face's wire carry both.

The one named candidate, the `ShapeFix_Edge::FixVertexTolerance` /
`FixIntersectingEdges` `Context()->CopyVertex` arm behind `ZZ_IE_CTX`, is now
**measured and excluded**:

| run | `ZZ_IE_CTX` off | `ZZ_IE_CTX` on |
|---|---|---|
| Honda written file, vertices | 14890 | **14890** |
| `hammer` written file, vertices | 208 | **208** |

The arm changes nothing on either file. On Honda *read* the same switch moves
14868 -> 14870, i.e. it **adds** vertices (it copies a vertex per incident edge
before raising the tolerance); a merge would have to move the written-file count to
14889/14888, and it does not move at all. So the arm is a duplicator, not the
collapse.

Residual position, honest: the collapse is not attributable to any ported branch
on the **read** side. The port reproduces both `cxx` translation steps (per-loop
`MakeVertex` at `TranslateVertex.cxx:108`, and the `cxx:466-477` `aTool.Bind` that
only redirects later lookups), no pre-index-79 face of shell `#781749` binds either
`VERTEX_POINT` (verified with `ZZ_VBIND`, the only bind is at loop `#756433`), and
the port's own reader agrees with OCCT on every other file that carries coincident
`VERTEX_POINT`s. Because a wire holding both vertices **does** exist (the duplicate
faces' single bounds, table above), the remaining explanation is on the write side:
one read-shape vertex became two `VERTEX_POINT`s, so the two bounds of the original
face were written from two different writer bindings while a duplicate face's wire
carries both. Settling who is right needs a decision on that writer sharing rule
(`TopoDSToStep_MakeStepVertex` reuses its `myVertexMap` per vertex+root), not more
read-side tracing.

Parked as `honda-write-counts-v1`: one vertex, one 66 MB written file, no small or
medium rung affected.

One earlier premise of this entry is **retracted** by the 2026-12-02 census: the
port's read shape does share located instances. `SHARING_CENSUS=1 record_dump` on
the source file reports

```text
CENSUS Solid    occ=180 pairs=180 tshapes=151
CENSUS Compound occ=7   pairs=1   tshapes=7
CENSUS Face     occ=9119 pairs=9119 tshapes=8244
```

i.e. 151 distinct solid `TShape`s across 180 occurrences — the same split OCCT has
(151 `ADVANCED_BREP_SHAPE_REPRESENTATION` instances plus duplicates), and the
written file now carries 149 `MANIFOLD_SOLID_BREP` / 151 `ADVANCED_BREP_SHAPE_
REPRESENTATION` / 167 `CLOSED_SHELL` / 13655 `VERTEX_POINT` / 21542 `EDGE_CURVE` /
8244 `ADVANCED_FACE`, matching OCCT record for record. So `resolve_mapped_item`
already keeps the assembly placement as a `TopLoc_Location`
(`step/read_topology/translate_mapped_item.rs:66-78`) and `ShapeBuild_ReShape` runs
with `ModeConsiderLocation` (`resolver_context.rs:191-201`); the "reader bakes the
transforms" reading behind the old `location-aware-geometry` / `honda-writer-dedup`
premise no longer holds. The +1 vertex is the same one junction described above.

The writer side is now also excluded by measurement, in two independent censuses.
First, the read shapes themselves are identical: `--vertexrep` on the source gives
**14868 vertices, 197 coincident coordinate buckets, same multiplicities** on both
engines (`record_dump` stdout vs `occt_probe` stdout, points compared exactly). So
the port's reader reproduces OCCT's in-memory vertex set before anything is
written. Second, the two written files have the same vertex graph: a record-aware
two-pass scan (the streams wrap long records, so a single-pass line parser reports
false "0 coincident" — do not use one) gives

| | `VERTEX_POINT` | distinct coords | coincident buckets | multiplicities |
|---|---|---|---|---|
| port `rt-step` file | 13655 | 13325 | 229 | 4, 3, 3, 3, ... |
| OCCT `rt-step` file | 13655 | 13325 | 229 | 4, 3, 3, 3, ... |

Both writers keep the same 229 coincident groups, so the port's writer is not
emitting a duplicate the OCCT one avoids. With `x-step` reading one single text
and still splitting 14890 / 14889, the residual is confined to how each reader
collapses that junction.

### `location-aware-geometry`: accessor layer verified; one semantic hazard recorded

`resolve_mapped_item` was the only missing piece and it is in place. What was never
written down is the accessor/adaptor half, checked here against 8.0.1 line by line.
On the Honda source read the port carries **9658 of 14868 vertex locations
non-identity** (`record_dump --vertexrep`), so the located path is exercised and not
dead code.

The mapping is **not** one-name-per-overload, and that is the hazard worth
recording: OCCT's *no-location* `BRep_Tool::Surface(F)` is the **world** accessor,
while the `(F, L)` overload is the one that hands out the unlocated surface.

| OCCT | port |
|---|---|
| `BRep_Tool::Surface(F)` (`BRep_Tool.cxx:123-141`) — `L = F.Location() * TF->Location()`, then **`S->Transformed(L.Transformation())`**, i.e. a world copy | `BRepTool::face_surface_world` (`brep_tool/world.rs:58-72`) |
| `BRep_Tool::Surface(F, L)` (`cxx:110-115`) — `L = F.Location() * TF->Location()`, returns the **unlocated** `TF->Surface()` | `BRepTool::face_surface` (`brep_tool/accessors.rs:182`) |
| `BRep_Tool::Curve(E, L, f, l)`: `L = E.Location() * GC->Location()` (`cxx:511`) | `edge_curve_with_location` (`registry_core.rs:340`) |
| `BRep_Tool::Pnt(V)` transforms by `V.Location()` (`cxx:60-65`) | `BRepTool::vertex_point_world` |
| `ShapeFix_Face::Init` builds `ShapeAnalysis_Surface` from `BRep_Tool::Surface(theFace)` (`ShapeFix_Face.cxx:213`), which is the **world** copy above | `shape_fix_face/mod.rs:370` uses `face_surface` — divergence, see below |

So `BRepTool::face_surface` is the *unlocated* handle and corresponds to no public
OCCT accessor on its own; it is the surface part of `Surface(F, L)`. Any port site
that mirrors an OCCT `BRep_Tool::Surface(F)` should be reading
`face_surface_world`, and `shape_fix_face/mod.rs:370` is one such site, as are the
`shhealing` projectors that call `face_surface`.

That divergence is *usually* invisible, and it is worth recording exactly why it is
allowed to sit there instead of being swept. A rigid motion applied to a surface and
to the points projected onto it preserves the nearest `(u, v)` exactly, because
`dist(T*P, T*S(u,v)) == dist(P, S(u,v))`. The healing code is also frame-consistent
inside itself, e.g. `wire_fix/small.rs:52-76` takes `vertex_point`, `edge_curve` and
`face_surface` — all three local — so its `prec` comparisons see the same distances
OCCT sees in world. So the thousands of `face_surface` sites keep producing OCCT's
UVs.

The failure mode is **mixing**, not the choice: a world 3D point fed to a local
surface returns a foot tens of units away, not a perturbation. That is precisely the
bug that `--ptuv` had, which is why `face_uv_census` now projects on
`face_surface_world` (`record_dump.rs`). Any future mixed-frame report should be
checked for that shape — a huge `d` — before anything else.

`shhealing/shape_analysis_edge.rs` was mixing, in four places, and is now fixed to
the OCCT frames. OCCT's three vertex checks all take `BRep_Tool::Pnt(V)`, i.e. the
**world** point (`ShapeAnalysis_Edge.cxx:458-459`, `:521-522`, `:587-588`), and
compare it against geometry that is likewise world: `Curve3d` is pre-transformed by
the edge location (`cxx:107-114`), `checkAll` lifts by
`edge.Location() * GC->Location()` (`cxx:622-628`), and the face branches lift by
`L` from `BRep_Tool::Surface(face, L)` (`cxx:637-643`). The port had
`vertex_point` (local) against `edge_curve_world`, and `face_surface` (local)
against a world curve, so a located edge would have compared two different frames.
The stale comment "`face_surface` is already world-located" is gone with it.

A second sweep over the same class found five more, each pinned to a `.cxx` line:

| site | OCCT | port before |
|---|---|---|
| `shape_upgrade_unify_same_domain/union_pcurves.rs:299` | `BRep_Tool::Curve(anEdge, …)` (world, `BRep_Tool.cxx:239-253`) projected on `RefSurf = BRep_Tool::Surface(theRefFace)` (`UnifySameDomain.cxx:1075`, `:1212-1216`) | `edge_curve` (local) on a world surface |
| `brep_offset/tool/inter3d_statics.rs:152` | `PntVtx = BRep_Tool::Pnt` vs `BRepAdaptor_Curve(anEdge, theFace)` (`BRepOffset_Tool.cxx:4624`, `:4646-4658`) | `vertex_point_world` vs a local `face_surface` |
| `topopebrep/tool/c2d.rs:248` | `C2 = C1->Transformed(eloc)` then `MakePCurveOnFace`, whose `BRepAdaptor_Surface` carries `myTrsf` (`TopOpeBRepTool_2d.cxx:290-302`, `TopOpeBRepTool_CurveTool.cxx:1056`) | `edge_curve_world` on a local `face_surface` |
| `brep_offset/tool/mod.rs:145` | `S1/S2 = BRep_Tool::Surface(F1/F2)` world, vs a world `T1` (`BRepOffset_Tool.cxx:495-516`) | local surfaces, so `Prod` was a different scalar |
| `topopebrep/build/wire_edge_set.rs:347` | `S = BRep_Tool::Surface(F)` world with a world `d3dE` (`WireEdgeSet.cxx:421-434`) | world `d3d` dotted with local `d1u/d1v` |
| `brep_offset/tool/try_project.rs:51` | `Bouchon = BRep_Tool::Surface(F1)` world vs a world `C` (`BRepOffset_Tool.cxx:1961`, `:1979-1985`) | local `Bouchon` |
| `brep_offset/tool/pcurve_builder.rs:73` | `theSurf = BRep_Tool::Surface(F)` world, `BRepLib_MakeFace` of it, `Extrema_ExtPC` against world `fpoint` (`BRepOffset_Tool.cxx:343-354`) | local `theSurf` |

`brep_builder_api_sewing/closed_surface.rs:55` is **not** one of them: its only
`edge_curve` use is `curve_length_range`, and arc length is invariant under a rigid
motion, so pairing it with a world vertex distance is consistent.

Re-measured 2026-12-03 on the current tree (fresh `release` build), Honda source
read with `SHARING_CENSUS=1`:

```text
  CENSUS Vertex   occ=94288 pairs=14868 tshapes=13631
  CENSUS Edge     occ=47144 pairs=23575 tshapes=21613
  CENSUS Face     occ=9119  pairs=9119  tshapes=8244
  CENSUS Shell    occ=196   pairs=196   tshapes=167
  CENSUS Solid    occ=180   pairs=180   tshapes=151
  CENSUS Compound occ=7     pairs=1     tshapes=7
```

`Solid occ=180 tshapes=151` is the read-side proof that the assembly placement is
a `TopLoc_Location` and not baked into geometry: 151 distinct solid `TShape`s
across 180 occurrences is exactly the `ADVANCED_BREP_SHAPE_REPRESENTATION` count
both writers emit. So this item is closed on evidence, not on inspection alone,
and the old `location-aware-geometry` / `honda-writer-dedup` pending framing
("the reader bakes the transforms") must not be re-opened. The only part left
unported is `GeomAdaptor_TransformedSurface::EvalD0`'s lazy-then-transform
ordering, recorded above as deliberately not patched.

### `BRepAdaptor_*` replicas must compose `TF->Location()`

Three sites replicate a `BRepAdaptor_Surface`/`BRepAdaptor_Curve(E, F)` lazy
transform by hand as "local surface + `face.location()`". OCCT's `myTrsf` is the
full `L` from `BRep_Tool::Surface(F, L)`, which is
`F.Location() * TF->Location()` (`BRep_Tool.cxx:110-115`). The two differ whenever
`TF->Location()` is not identity, and the ASCII BREP reader sets it straight from
its location table (`brep_tools_shape_set/read_geometry.rs:435` calls
`update_face_surface_at`, which stores `loc.predivided(F.Location())`), so this is
reachable on `data/modeling/*.brep` rather than hypothetical.

`BRepTool::face_absolute_location` (`brep_tool/world.rs`) now exposes that `L`, and
`face_surface_world` is defined in terms of it so the two cannot drift. Used by
`tshape_continuity.rs` (the `(surface, location)` Continuity key),
`brep_lib_inner_tolerances.rs` (both `BRepAdaptor_Curve` replicas). The two pcurve
representations that were reading `edge.location()` alone now use
`edge_curve_with_location` / `edge_pcurve_reps_with_location`, which carry
`cr->Location()` (`BRepLib.cxx:1894`: `L = Eloc * cr->Location()`, per
representation), in `brep_lib_inner_tolerances.rs::center_curve` and
`brep_lib_update_tolerances.rs`.

Not fixed, deliberately: `GeomAdaptor_TransformedSurface::EvalD0`'s lazy-evaluate-
then-transform ordering (`cxx:237-244`) has no port counterpart because the port's
`face_surface_world` eagerly re-derives the primitive. Both orderings live inside
the same OCCT class, so neither is the spec; only multiply-add order differs.

Verified a no-op on the measured geometry, which is expected: the healing path is
reached with identity locations on both flex models. Honda `read` and end4 `read`
records are **byte-identical** to the pre-fix baseline
(`Honda GX390 horizontal shaft.port.read.txt`, `end4.port.read.txt`), and the `l0`
(10 records, 0 STRUCT / 0 REAL), `l1` (8, 0/0), `l2` (12, 0/0), `brep` (24, 0/0)
and `occ` (16 records, 1 STRUCT = the parked `acs10 rt-iges`, 0 REAL) rungs are
unchanged.

`BRepAdaptor_Surface` itself changed shape in 8.0: it now derives
`GeomAdaptor_TransformedSurface` (`BRepAdaptor_Surface.hxx:49`) instead of depending
on a `Load(S, Trsf)` overload — `GeomAdaptor_Surface::Load` no longer has one
(`GeomAdaptor_Surface.hxx:150-181`). The two halves of that class behave
differently and both have a port counterpart:

* `GetType()` answers the **base** type, ignoring the transform
  (`GeomAdaptor_TransformedSurface.hxx:199`), and `Plane()`/`Cylinder()`/`Cone()`/
  `Sphere()`/`Torus()` answer `transformedAdaptor().Plane()` etc
  (`cxx:320-351`), where that cache is literally
  `Geom_Plane(mySurf.Plane().Transformed(trsf))` (`cxx:157-163`). This is exactly
  the port's eager `s.transformed(&t)` plus `GeomPlane::transform` mutating the
  `gp_Pln` position, and it is why `gp_pln()`/`surface_kind` stay analytic on a
  located face.
* `EvalD0`/`EvalD1`/`EvalD2` (`cxx:237-279`) instead evaluate the base surface and
  then `Transform` the point and every derivative. The port evaluates the
  re-derived primitive, i.e. `T*(L + u*X + v*Y)` against
  `(T*L) + u*(T*X) + v*(T*Y)`. Rigid transforms make these equal; the multiply-add
  order differs by ulps. **Not patched**: OCCT runs both orderings inside one class
  (`EvalD0` lazy, `Plane()` eager), so neither ordering is the spec, and every
  located rung model is already `0 STRUCT` on read.

The `BRepAdaptor_Curve` pcurve-only arm is also already faithful. OCCT's
`Initialize(E)` (`BRepAdaptor_Curve.cxx:93-111`) loads the **unlocated** surface `S`
into a `CurveOnSurface` adaptor and sets `myTrsf = L` from
`BRep_Tool::CurveOnSurface`, so the composition is `L * S_local`. The port's
`edge_curve_adaptor_world` (`brep_tool/world.rs:38-53`) uses `e.0.location()` on a
`geom.curve` that already has the curve-representation placement baked in, which is
the same composition. Do not "fix" this to `edge_curve_world`: that accessor answers
`None` on `curve3d_null` edges.

### Honda written-file assembly graph: one `SHAPE_REPRESENTATION` per level

Entity census of the two `rt-step` files (same healed shape, `Honda GX390`):

| entity | OCCT | port before | port after |
|---|---|---|---|
| `SHAPE_REPRESENTATION` | 7 | **193** | **7** |
| `ADVANCED_BREP_SHAPE_REPRESENTATION` | 151 | 151 | 151 |
| `SHAPE_DEFINITION_REPRESENTATION` | 158 | 158 | 158 |
| `PRODUCT_DEFINITION` / `_FORMATION` / `_CONTEXT` | 158 each | 158 | 158 |
| `PRODUCT_DEFINITION_SHAPE` | 344 | 344 | 344 |
| `NEXT_ASSEMBLY_USAGE_OCCURRENCE` | 186 | 186 | 186 |
| `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` | 186 | 186 | 186 |

Every count already matched except the plain `SHAPE_REPRESENTATION`: the port
had one extra per assembly link (193 = 7 + 186), i.e. one per `CDSR`.

`STEPConstruct_Assembly::Init` (`cxx:45-74`) takes `thesr0` from
`SDR0->UsedRepresentation()`, and `TransferCompound` creates that representation
**before** its component loop (`ActorWrite.cxx:1817-1823`), filling
`SetItems`/`SetContextOfItems` only afterwards (`cxx:1878-1885`). So all
components of one compound name the same entity; only the nesting level decides
a new one — 1 root + 6 nested = 7.

The port synthesised `parent_sr` inside `TransferSubShape`
(`transfer_compound.rs`), which is one new entity per component. Fixed by
reproducing the two-phase handle:

* `ActorWrite::parent_sr_stack` holds the representation of the compound
  currently being transferred (`push`/`pop` in `transfer_compound`, same shape as
  the existing `parent_pd_stack`); `TransferSubShape` reads it instead of
  building one.
* The representation handle is created before the loop and receives its item
  list afterwards through `StepGeomItem::set_late_refs` — the Rust stand-in for
  `ShapeRepresentation::SetItems` on an already-shared handle. Replacing the
  `Arc` instead would orphan the `CDSR`s that already name it, which is exactly
  the duplicate being removed. `add_geom_item_with_refs` emits
  `effective_refs()`, so the shared `Arc` still lands as one record.

Verified: Honda `rt-step`/`x-step` keep the identical REAL cell set (no
regression), `l0` 15/15, `brep` 36/36, `occ` 24 records with 0 STRUCT / 0 REAL.

### The assembly writer is exact on every model in the ladder, not just Honda

Re-measured 2026-12-04 on the current tree, because two queue items
(`writer-parent-pd`, `writer-parent-sr`) were still listed as open. Both are stale:
they describe the *before* column of the censuses above and were fixed by
`9f7f7ddb` (one `SHAPE_REPRESENTATION` per assembly level, not per component) and
`3ff9a411` (the `NAUO` / Placement-`PDS` `OwnParams` `MakeRelationship` specifies).

The new information is the breadth of the check. Counting the entity *instances*
(`^#\d+\s*=\s*<TYPE>(`, so a reference inside a string cannot match — the mistake
recorded in the earlier `#N` census) on every OCCT-written vs port-written
`rt-step` pair in the ladder:

| model | `PD` | `NAUO` | `SDR` | `CDSR` | `PDS` | `SR` | `PRODUCT` | `ABSR` |
|---|---|---|---|---|---|---|---|---|
| `bearing` | 214 / 214 | 213 / 213 | 214 / 214 | 213 / 213 | 427 / 427 | - | 214 / 214 | 0 / 0 |
| `hammer` | 46 / 46 | 45 / 45 | 46 / 46 | 45 / 45 | 91 / 91 | - | 46 / 46 | 0 / 0 |
| `motoc` | 18 / 18 | 17 / 17 | 18 / 18 | 17 / 17 | 35 / 35 | - | 18 / 18 | 17 / 17 |
| `a3n00` | 3 / 3 | 2 / 2 | 3 / 3 | 2 / 2 | 5 / 5 | - | 3 / 3 | 2 / 2 |
| `ATU01038` `bottom` `linkrods` `top` `T0M` `TDB` `Shape-2` `screw` | 1 / 1 | 0 / 0 | 1 / 1 | 0 / 0 | 1 / 1 | - | 1 / 1 | 1 / 1 |
| Honda (86 MB) | 158 / 158 | 186 / 186 | 158 / 158 | 186 / 186 | 344 / 344 | 7 / 7 | 158 / 158 | 151 / 151 |

(OCCT / port, identical on every row and every column.) Two assemblies with genuine
multi-component structure are in that set — `bearing` at 213 `NAUO` and `hammer` at
45 — so this is not a degenerate single-solid sample. Honda adds the checks
`SHAPE_REPRESENTATION` 7 / 7 and `PRODUCT_DEFINITION('design','',$,$)` **0 / 0**, i.e.
no synthesised draft survives anywhere.

Consequence: the STEP assembly writer (`STEPConstruct_Assembly` / `TransferCompound`
structure) has no residual on any graded model. A future note that attributes a
`PD` / `SR` / `NAUO` count difference to a missing writer branch must first show the
count in this table disagreeing. Note the one cosmetic difference that is *not* a
defect: OCCT prints `#4 = TYPE(...)` with spaces around `=`, the port prints
`#4=TYPE(...)` — both are legal ISO 10303-21 and no graded field reads them.

### NAUO / PDS OwnParams: three attributes, not entity counts

Re-measured on the current tree because an older note claimed the port
"synthesises 186 `PRODUCT_DEFINITION('design','',$,$)` drafts (373 PD vs OCCT's
158)". **That premise is dead** — the census above already shows `PRODUCT`,
`PRODUCT_DEFINITION_FORMATION`, `PRODUCT_DEFINITION` and
`SHAPE_DEFINITION_REPRESENTATION` at 158 each on both sides, so the
`transfer_compound.rs` `PRODUCT_DEFINITION` fallbacks (the only places that can
emit the `$,$` form) are never reached on Honda. Do not re-open the entity-count
framing of this residual.

What did differ was the OwnParams inside `STEPConstruct_Assembly::
MakeRelationship` (`STEPConstruct_Assembly.cxx:85-143`):

| field | OCCT | port before | port after |
|---|---|---|---|
| `NAUO.id` | `++id` from `static int id` (`cxx:96-97`) | the product name | 1..186 |
| `NAUO.name` | `""` (`cxx:98`) | the product name | `""` |
| `NAUO.description` | `""` (`cxx:99`) | `""` | `""` |
| carrying `PRODUCT_DEFINITION_SHAPE.name` | `"Placement"` (`cxx:107`) | `""` | `"Placement"` |
| carrying `PRODUCT_DEFINITION_SHAPE.description` | `"Placement of an item"` (`cxx:108`) | `""` | `"Placement of an item"` |

Measured on the OCCT-written Honda file: 186 `PRODUCT_DEFINITION_SHAPE` records
matching `'Placement','Placement of an item'`, and `NEXT_ASSEMBLY_USAGE_OCCURRENCE
('1',...)` … `('186',...)`. The port had 0 `Placement` records and repeated
`'Open CASCADE STEP translator'` as both id and name on every link.

`NAUO.name` is *not* always empty in OCCT: `STEPCAFControl_Writer::WriteNames`
overwrites it with the component's label name (`STEPCAFControl_Writer.cxx:1731`
`aNAUO->SetName(aHName)`). So the emitter takes an `Option<&str>` fed only by
`AssemblyOccurrence::instance_name` (set by the XCAF writer,
`step_caf_control/writer/transfer.rs:409`), never by the product name.

The id counter is a function-local `static` in OCCT, so it runs on across every
assembly one process writes. The requirement stated at `cxx:96` (`TR10: writing
unique names for NAUOs`) is uniqueness inside the file, and each file has its own
entity space, so the port scopes the counter to the writer (`WriteCtx::nauo_id`
and `ContextTool::nauo_id`) — a second write in one process starts again at 1
instead of continuing, which keeps the output reproducible.

Both emitters were wrong and both are fixed: `WriteCtx::
emit_assembly_placement_link_ids` (the `StepAssembly` API) and
`actor_write/helpers.rs::make_assembly_cdsr_ownparams` (the path
`transfer_compound.rs` actually takes for a multi-solid shape, i.e. Honda's).

The ids are assigned in transfer order, which is not file order on the port side:
the first `NAUO` record in the Honda file carries id 112 and the rest follow
1..111, 113..186. The set is a permutation of 1..186 on both sides and nothing
reads the attribute (`read_geometry/assembly.rs:179` stores the *record* id in
`source_id`), so this is cosmetic.

Graded effect: zero. The Honda `rt-step` record re-read from the corrected file
is **byte-identical** to the baseline (`1840263` bytes both), and the harness
verdicts are the recorded baseline exactly — `rt-step` STRUCT:COUNTS.V with the
same 14 REAL cells, `x-step` STRUCT:COUNTS.V with the same 5. `l0` 10 records
0 STRUCT / 0 REAL, `occ` 16 records with only the parked `acs10 rt-iges` STRUCT.

### Honda written-file unit / representation-context graph

A second census pass over the same two `rt-step` files (2026-12-02, after the
assembly-representation fix) found the geometry scaffolding already aligned and
the *context* graph not:

| entity | OCCT | port before | port after |
|---|---|---|---|
| `MANIFOLD_SOLID_BREP` | 149 | 149 | 149 |
| `ADVANCED_BREP_SHAPE_REPRESENTATION` | 151 | 151 | 151 |
| `CLOSED_SHELL` | 167 | 167 | 167 |
| `VERTEX_POINT` | 13655 | 13655 | 13655 |
| `EDGE_CURVE` | 21542 | 21542 | 21542 |
| `ADVANCED_FACE` | 8244 | 8244 | 8244 |
| `GLOBAL_UNIT_ASSIGNED_CONTEXT` | 158 | **59** | **158** |
| `UNCERTAINTY_MEASURE_WITH_UNIT` | 158 | **59** | **158** |
| `LENGTH_UNIT` / `PLANE_ANGLE_UNIT` | 158 each | 59 | **158** |
| `SI_UNIT` | 474 | **177** | **474** |
| `DIMENSIONAL_EXPONENTS` | 0 | **177** | **0** |

Two shared-path writer defects, both fixed:

* **One context per representation, not one per tolerance.** OCCT constructs the
  maker on the stack at every `SetContextOfItems` site — `STEPConstruct_UnitContext
  mk; mk.Init(Tol, aStepModel, theLocalFactors);` at `ActorWrite.cxx:1686-1688`
  (`TransferCompound`), `:1880-1882` (`TransferShape`), `:1610`/`:1655`
  (tessellated arms) — and `Init` allocates a brand-new
  `StepGeom_GeomRepContextAndGlobUnitAssCtxAndGlobUncertaintyAssCtx` plus a new
  unit triple every time (`STEPConstruct_UnitContext.cxx:66-190`). The port cached
  one context keyed on `tol.to_bits()` in `ActorWrite::geom_rep_context`, so every
  representation sharing an uncertainty also shared a `GLOBAL_UNIT_ASSIGNED_CONTEXT`
  (59 distinct uncertainties across 158 representations). Now the function builds
  a fresh context per call, which is also why `SI_UNIT` lands at exactly
  474 = 158 x 3.
* **SI units carry no `DIMENSIONAL_EXPONENTS`.** `StepBasic_SiUnitAndLengthUnit::
  Init(true, siPref, sunMetre)` (`cxx:123-126`),
  `StepBasic_SiUnitAndPlaneAngleUnit::Init` and the solid-angle twin
  (`cxx:152-167`) leave the inherited `NamedUnit::Dimensions` null, which the
  writer prints as `*`: `( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )`.
  `make_geom_rep_context_with_units` nevertheless put a `DIMENSIONAL_EXPONENTS`
  in each unit's ref list, emitting an entity per unit that nothing referenced
  (177 orphan records and no `#` token in the body). Dropped for the SI arm; kept
  where OCCT really uses it, the conversion-based arm
  (`StepBasic_ConversionBasedUnitAndLengthUnit::Init(theDimExp, ...)`,
  `cxx:138-145`), whose record is
  `(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(#1))` — the same
  layout the reader hands back for a degree angle,
  `(CONVERSION_BASED_UNIT('DEGREE',#20)NAMED_UNIT(#19)PLANE_ANGLE_UNIT())`. That
  arm previously passed three arguments to `CONVERSION_BASED_UNIT` (name plus
  both refs) and is corrected with the `#N` numbering.

Verification: the graded cells are unchanged (Honda `rt-step` keeps the same 1
STRUCT / 14 REAL, all listed above), and `l0` 35, `l1` 28, `l2` 42, `brep` 84,
`occ` 56, `iges` 14 records stay 0 STRUCT / 0 REAL (the only structural cells in
that set are the two `acs10` `rt-iges`/`x-iges` ones, already attributed to the
OCCT-side IGES re-windowing). `occt-exchange` 128 tests pass.

Entities the earlier record-start census mis-reported as zero are in fact aligned;
`REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`, `SHAPE_REPRESENTATION_RELATIONSHIP`
and `ITEM_DEFINED_TRANSFORMATION` are 186 each in both files,
`CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` 186, `NEXT_ASSEMBLY_USAGE_OCCURRENCE` 186,
`PRODUCT_DEFINITION_SHAPE` 344, `SHAPE_DEFINITION_REPRESENTATION` 158. The census
had keyed on the type name at line start, which misses the members of a complex
instance body.

A record-aware pass over both `rt-step` files (statements split on `;`, so the
line wrapping no longer matters) leaves **one** entity type with a different
count. The earlier `-16 / -6` rows were an artefact of a census that counted the
`B_SPLINE_CURVE_WITH_KNOTS` *sub-member* of a complex instance but compared it
against a per-line count; the totals are equal, as are the rational forms once
`CheckRational` is applied (see the next section):

| entity | OCCT | port | delta |
|---|---|---|---|
| `CARTESIAN_POINT` | 525126 | 525170 | +44 |
| `B_SPLINE_CURVE_WITH_KNOTS` | 21732 | 21732 | 0 |
| `B_SPLINE_SURFACE_WITH_KNOTS` | 2415 | 2415 | 0 |
| `RATIONAL_B_SPLINE_CURVE` | 2040 | 2040 | 0 |
| `RATIONAL_B_SPLINE_SURFACE` | 211 | 211 | 0 |

No orphaned points: every `CARTESIAN_POINT` in both files is referenced at least
once (unreferenced = 0 on both), so the `+44` is not a leaked/recycled point.

The `+44` is exactly one curve. The poles-per-curve histogram over the same
record split is identical except two buckets: `poles=25` is 3610 in OCCT against
3609 in the port, and `poles=69` is 227 against 228. `69 - 25 = 44`, so a single
curve that OCCT writes with 25 poles is written with 69 poles here, and no other
curve, surface or vertex entity moves. Both files hold 3837 curves in {25, 69}.

The `Segment` arm that could shorten a curve is present on the port's write path
(`geom_to_step/curve.rs:43-68`, mirroring `GeomToStep_MakeCurve.cxx:68-92`
`BS->Segment(FirstParameter, LastParameter)`), so this is not a missing
trimmed-curve branch; the identification of *which* curve it is needs a
per-`EDGE_CURVE` pairing that first/last-pole and full-signature matching both
fail on (the source has ~3.5k curves sharing endpoints, and the two writers
disagree in the last printed digit, so neither key isolates it).

Count residuals are not graded cells: `read` / `rt-step` / `x-step` reach the
counts comparison on the written files with 0 STRUCT, so the `+44` is a writer
bookkeeping residue, not a parity failure.

### Trivial rational weights: `CheckRational` is missing on read

The per-entity pass named above found the cause of the `-16 / -6` and of part of
the point delta. `B_SPLINE_CURVE_WITH_KNOTS` occurs **21732** times in *both*
files; only its split between the plain and the
`BOUNDED_CURVE ... RATIONAL_B_SPLINE_CURVE` complex form differs. The port writes
16 more complex (rational) curves than OCCT. Per model (written `rt-step`):

| model | source rational | OCCT written | port written |
|---|---|---|---|
| `Shape-2` | 50 | 42 | 50 |
| `bottom` | 327 | 163 | 387 |
| `top` | 329 | 200 | 388 |
| `TDB` | - | 1014 | 1052 |
| `Honda` | - | 2040 | 2056 |

On `Shape-2` the pole sequences of the 8 extra curves are **identical** between
the two files — the port writes them as rational with the same poles, OCCT writes
them plain. Six of the eight have all-1 weights; the port reproduces the *source*
exactly (50 rational, 6 unit-weight, 44 non-trivial), OCCT loses all 8.

Cause: OCCT's `Geom_BSplineCurve` weight constructor runs a "really rational"
test. `Rational(Weights)` (`Geom_BSplineCurve.cxx:96-108`) scans adjacent weights
at `gp::Resolution()` (= `REAL_SMALL`, DBL_MIN) and the constructor then replaces
`myRational` with its result when `CheckRational` is true
(`cxx:173-232`, default `true` per `Geom_BSplineCurve.hxx`) — on failure it
stores `BSplCLib::UnitWeights` and `IsRational()` answers false. The surface twin
is `Rational(Weights, U, V)` (`Geom_BSplineSurface.cxx:110-138`, neighbours
compared at `Epsilon(|w|)`) called unconditionally from its weight constructor
(`cxx:272`, grid kept only when a flag is set, `cxx:289`).

`StepToGeom::MakeBSplineCurveCommon` reaches that constructor with the default
`CheckRational` — `new TBSplineCurve(Poles, aUniqueWeights, aUniqueKnots,
aUniqueKnotMultiplicities, aDegree, shouldBePeriodic)` (`StepToGeom.cxx:900-912`)
— so a `RATIONAL_B_SPLINE_CURVE` with a trivial weight array enters the shape as
a *non-rational* curve. The port's `GeomBSplineCurve` stored whatever
`weights` the file carried, and its `is_rational()` is `weights.is_some()`
(`occt-geom/src/bspline_curve/curve.rs:136`), so the writer echoed the file
instead of the shape.

Fix: `GeomBSplineCurve::rational` now applies `really_rational` (`curve.rs:4-16`,
the literal `Rational(Weights)` above) and `GeomBSplineSurface::rational` now
keeps the grid only when `u_rational || v_rational` — both predicates already
existed in the port and mirror `Geom_BSplineSurface.cxx:110-138`.

Verification (release, 2026-12-02): `Shape-2` `rt-step` rational curves **42/42**
and rational surfaces **28/28**, and every simple-instance entity type is now
equal between the two files. Ladder: `l0` 35, `l1` 28, `l2` 42, `iges` 14, `brep`
84 records all keep their previous 0 STRUCT / 0 REAL and their previous
THRESH/TINY counts.

An A/B on `a3n00` (`rt-step`, pre-fix build at `8bad3073` against this one) shows
the rule is not merely plausible but exactly what OCCT does:

| `a3n00` rational curves | constant weights | varying weights | total |
|---|---|---|---|
| OCCT | **0** | 198 | 198 |
| port, pre-fix | **12** | 197 | 209 |
| port, post-fix | **0** | 197 | 197 |

OCCT never writes a rational curve with a constant weight array, and the fix
removes all 12 port violations. The residual `-1` on the *varying* column is a
separate, pre-existing defect: one 3D curve whose weights OCCT holds as varying
and the port holds as constant. Pre-fix the port wrote that curve as one of the
12 constant-weight rationals, i.e. already wrong, with the wrong weights; the fix
moved the symptom from "rational with constant weights" to "non-rational". The
weight loss itself is upstream of this rule and is not yet traced.

### Census method: count `TYPE(` , never the bare name

A small/medium sweep that counted bare type names over-reported `LINE` badly:
`B_SPLINE_CURVE_WITH_KNOTS` contains the substring `LINE`, so `a3n00` looked like
`LINE 1884/1882` when the truth is `781/781`. Counting `TYPE` followed by an
optional whitespace run and `(` matches both simple instances (`#5=LINE(...)`) and
the sub-members of a complex instance body, and is not contaminated
(`B_SPLINE_CURVE_WITH_KNOTS(` does not contain `LINE(`).

### Orphan census: identical on both sides, and the `#N` scan must strip strings

An earlier note booked "the writer leaves one unreferenced `CARTESIAN_POINT`
(`#703440`) that nothing recycles". That was wrong on both counts; the item is
closed.

The first mistake was the reference scan: `#(\d+)` also matches inside a STEP name
string. `Cube.occ.rt-step.step` carries `REPRESENTATION_CONTEXT('Context #1', …)`,
so the `#1` occupying the `APPLICATION_PROTOCOL_DEFINITION` id looked referenced
when it is not. Strip `'[^']*'` before counting occurrences; an id whose
occurrence count is 1 is defined but never referenced.

With that method the Honda written files agree exactly:

| orphan type | OCCT | port |
|---|---|---|
| `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` | 186 | 186 |
| `SHAPE_DEFINITION_REPRESENTATION` | 158 | 158 |
| `PRODUCT_RELATED_PRODUCT_CATEGORY` | 158 | 158 |
| `APPLICATION_PROTOCOL_DEFINITION` | 1 | 1 |
| total | 503 | 503 |

So both writers leave the same 503 AP214 framework entities unreferenced — that is
normal for an AP214 file, since `SHAPE_DEFINITION_REPRESENTATION`,
`CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, `PRODUCT_RELATED_PRODUCT_CATEGORY` and the
protocol definition are roots that nothing points at. OCCT does not "recycle" them
either, so there is no missing dedup step to port. The remaining Honda entity-count
difference (+44 `CARTESIAN_POINT`) is the separate ungraded cell already booked
against one curve written with 69 poles instead of 25.

### `APPLICATION_PROTOCOL_DEFINITION`: the two labels were swapped

`STEPConstruct_ContextTool::AddAPD` (`STEPConstruct_ContextTool.cxx:127-132`, the
AP214 / schema 4 arm) sets year 2000, then `status = "international standard"`,
then `application_interpreted_model_schema_name = "automotive_design"`.
`application_protocol_definition` is an `application_context_element` subtype in
ISO 10303-41, so it writes `name`, `status`, then the schema name — every seed file
in `data/` spells it `('international standard','automotive_design',…)`.

The port emitted the reverse, `('automotive_design','international standard',…)`,
from two places:

1. `ContextTool::add_apd` (`construct/context_tool.rs`) pushed
   `[schema_name, status, year, ac]`. This is the arm the STEP writer actually
   reaches, via `actor_write/mod.rs:451`. Its `init_from_records` read the same
   reversed positions back, so the round trip was self-consistent and hid the bug.
2. `write_context/context.rs::emit_apd` hard-coded the reversed literal.

Both now emit and read `status` first. Verified on the `l0`/`l1`/`l2`/`iges`/`brep`/
`occ` rungs: the written `APPLICATION_PROTOCOL_DEFINITION` is character-for-character
`('international standard','automotive_design',2000,#N)` on every model, and the
graded totals are unchanged (35 / 28 / 42 / 14 / 84 / 56 records, 0 STRUCT and
0 REAL everywhere except the two parked `acs10` IGES structural cells). The attribute
is ungraded, so this is a spec-conformance fix, not a cell change.

### Small/medium sweep after the `CheckRational` fix (2026-12-03, release)

With the corrected method, four of the small and medium `rt-step` pairs in
`.target-gate/record` differ anywhere in the entity list, and every other pair is
equal type by type:

| model | differences (OCCT / port) |
|---|---|
| `a3n00` | `CARTESIAN_POINT` 13476/13483, `RATIONAL_B_SPLINE_CURVE` 198/197 |
| `bottom` | `CIRCLE` 176/175, `ELLIPSE` 4/5 |
| `T0M` | `CARTESIAN_POINT` 58093/58091, `DIRECTION` 14354/14355, `LINE` 6788/6789, `B_SPLINE_CURVE_WITH_KNOTS` 3650/3649 |
| `TDB` | `CARTESIAN_POINT` 79533/79554, `DIRECTION` 18886/18887, `LINE` 10065/10066, `B_SPLINE_CURVE_WITH_KNOTS` 4863/4862 |

All four are 0 STRUCT / 0 REAL, so these are ungraded bookkeeping residues. None
is attributable yet:

- `a3n00`'s `-1` rational is the upstream weight loss measured in the A/B above.
- `bottom`: the source holds `CIRCLE` 175 / `ELLIPSE` 5 (two of the ellipses have
  equal semi-axes `43.796818179081`, i.e. a circle written as an ellipse). OCCT
  writes `176/4`, promoting one of them; the port writes `175/5`, echoing the
  source. Neither end of the STEP path has such a rule: `StepToGeom::MakeEllipse`
  (`StepToGeom.cxx:1536-1566`) always returns a `Geom_Ellipse`, and
  `GeomToStep_MakeConic` (`GeomToStep_MakeConic.cxx:44-78`) dispatches on the
  dynamic type only. The promotion happens elsewhere in OCCT's reader and is not
  named. No port change made, because there is no branch to mirror.

  The cell is now narrowed to a single OCCT branch. The two equal-axis ellipses
  are the 3D and the 2D halves of ONE `SURFACE_CURVE` (#10962 on a self-closed
  `EDGE_CURVE` #10961 whose start and end vertex are both #10939):

  | file | equal-axis survivors | the promoted one |
  |---|---|---|
  | source `bottom.step` | 3D `#10963` + 2D `#10988` | - |
  | `bottom.occ.rt-step.step` | 3D `#11061` (`AXIS2_PLACEMENT_3D`) | 2D `#11086 = CIRCLE` (`AXIS2_PLACEMENT_2D`) |
  | `bottom.port.rt-step.step` | 3D `#11054` + 2D `#11076` | - |

  So the 3D ellipse is untouched on both sides and only the **pcurve** changes,
  on the surface that is a `PLANE` (`#10982`); the edge's other pcurve sits on a
  `CONICAL_SURFACE` (`#5773`) and keeps its ellipse in both files. Everything
  that could promote it inside the STEP path is excluded by source:

  - read, 3D: `StepToGeom::MakeEllipse` always builds a `Geom_Ellipse`.
  - read, 2D pcurve: `StepToTopoDS_TranslateEdge::MakePCurve`
    (`StepToTopoDS_TranslateEdge.cxx:557-586`) takes the entity through
    `StepToGeom::MakeCurve2d` -> `MakeEllipse2d` (`StepToGeom.cxx:1571-1596`),
    which also always builds a `Geom2d_Ellipse` and has no equal-radii arm.
  - read, unit conversion: `GeomConvert_Units::DegreeToRadian` on a plane pcurve
    circle/ellipse only applies `SetScale` and returns the same object
    (`GeomConvert_Units.cxx:212-223`).
  - write, pcurve fetch: `TopoDSToStep_MakeStepFace.cxx:345-416` copies
    `BRep_Tool::CurveOnSurface(E, ForwardFace)` and emits it, so the writer
    echoes whatever the shape holds and skips the edge when the pcurve is null.
  - write, conic dispatch: `GeomToStep_MakeCurve.cxx:151-172` sends a
    `Geom2d_Ellipse` to `GeomToStep_MakeEllipse`, type only.

  The only OCCT branch that turns an equal-radii ellipse into a circle is the
  projection canonicaliser `ProjLib_ProjectOnPlane.cxx:744-749`
  (`|Major - Minor| < Precision::Confusion()` -> `GeomAbs_Circle`), reached
  through `GeomProjLib::Curve2d` -> `ProjLib_ProjectedCurve`
  (`GeomProjLib.cxx:54-133`). OCCT therefore holds a *reprojected* pcurve on the
  plane face, and the correlation with "the pcurve that sits on a plane" is
  exact: the cone pcurve is not reprojected. Which OCCT pass reprojects a plane
  pcurve that the file already supplies is still unidentified - the obvious
  candidates do not do it (`ShapeFix_Edge::FixAddPCurve` returns false for a
  `Geom_Plane` outright, `ShapeFix_Edge.cxx:485-489`).

  The port already carries the canonicaliser
  (`occt-geom/src/projlib/project_on_plane/load.rs:215-218`), so the residue is
  not a missing branch: it is a pcurve the port keeps as filed where OCCT
  replaces it with a geometrically identical circle. Both files grade 0 STRUCT /
  0 REAL, so nothing is patched.
- `T0M` / `TDB` share one shape: the port writes one curve as `LINE` where OCCT
  writes `B_SPLINE_CURVE_WITH_KNOTS`, and the `LINE`'s vector brings the extra
  `DIRECTION`. The two shapes hold different curve types on that edge, so the
  divergence is on the read side.

  `TDB`'s row is a stale-binary artifact: the whole delta
  (`B_SPLINE_CURVE_WITH_KNOTS` 4863/4862, `LINE` 10065/10066, `DIRECTION`
  18886/18887) is `FACE[278]`'s `u=0` pcurve, and a fresh `--rt step` of
  `data/occ/TDB.stp` writes 4863 `B_SPLINE_CURVE_WITH_KNOTS` and 10065 `LINE`
  with that 2-pole `LINE` present, i.e. OCCT's counts exactly. The `4862/10066`
  measured here came from a stale `debug` binary that dropped the pcurve from its
  own output; with a built binary `TDB`'s entity census is identical on both
  sides (see the build note in the `FACE[278]`/`[313]` section).

The `T0M` case is now measured down to the entity class, and it is a **pcurve**
difference, not a 3D-curve one. STEP writes a 2D pcurve through the same
`LINE` / `B_SPLINE_CURVE_WITH_KNOTS` entity types as a 3D curve, so the raw type
count mixes the two. Splitting by the referenced point's coordinate count
separates them:

| `T0M` `rt-step` | OCCT | port |
|---|---|---|
| `LINE` with a 3D point | 1510 | 1510 |
| `LINE` with a 2D point | 5278 | **5279** |
| `B_SPLINE_CURVE_WITH_KNOTS`, 3D poles, every degree/pole bucket | - | identical |
| `B_SPLINE_CURVE_WITH_KNOTS`, 2D poles, `deg=3 n=25` | 801 | **799** |
| `..`, `deg=3 n=47` | 95 | **96** |

So the whole residue is two pcurves: one that OCCT writes as a `deg=3`/25-pole
spline and the port writes as a 2D `LINE`, and one that OCCT writes with 25 poles
and the port with 47. Pairing every edge by its two endpoint coordinates (4205
edges, identical key sets on both files) confirms it: 3D curve classes match on
**all 4205** edges and 19 edges differ, each only in the pcurve class of one of
its two bounds. The recurring shape of the divergence is

```
occ : <surf A>@SPL1/2    + <surf B>@SPL3/25
port: <surf A>@SPL3/25   + <surf B>@SPL3/25        (and the mirror image on others)
```

and one instance reads `CYLINDRICAL_SURFACE@LINE + TOROIDAL_SURFACE@SPL3/25` on
the OCCT side against `CYLINDRICAL_SURFACE@LINE + TOROIDAL_SURFACE@LINE` on the
port side.

`SPL1/2` is diagnostic: a degree-1 two-pole B-spline is exactly what
`ShapeConstruct_ProjectCurveOnSurface::getLine` returns on its non-unit-speed arm
(`ShapeConstruct_ProjectCurveOnSurface.cxx:1088-1101`; the exact-line arm is
`cxx:1079-1086`), and it is also what
`Geom2dConvert::CurveToBSplineCurve` returns for a `Geom2d_TrimmedCurve` over a
line, which `TopoDSToStep_MakeStepFace.cxx:381-385` applies to every trimmed or
Bezier pcurve. The port mirrors both
(`pcurve_full/projection_cache/line_pcurve.rs:318-341` and
`geom_to_step/convert_units.rs:35-39`), so the writer is excluded: whether a
`SPL1/2`, a `LINE` or a `SPL3/25` reaches the file is decided by what the *shape*
stores as the pcurve.

What the shape stores is decided here, because **the source holds no pcurves at
all** - `data/occ/T0M.stp` has `PCURVE 0`, `SURFACE_CURVE 0`, `SEAM_CURVE 0`
against 4067 `EDGE_CURVE`s. Every one of the 8728 pcurves in the written files was
*computed* during read by both sides, so the divergence is in the projection path,
not in pcurve transfer.

And the class totals are conserved, which pins it as a numerical tie rather than a
missing arm:

| `T0M` `rt-step` pcurve class | OCCT | port |
|---|---|---|
| `deg=1 / 2-pole` (2D) - the `getLine` non-unit-speed arm | 1019 | **1019** |
| `LINE` (2D) - the `getLine` exact-line arm | 5278 | 5279 |
| `B_SPLINE_CURVE_WITH_KNOTS` (2D) `deg=3 n=25` | 801 | 799 |
| `..`, `deg=3 n=47` | 95 | 96 |

The net delta is exactly zero: two pcurves move from `SPL3/25` into one `LINE`
and one `SPL3/47`. The 19 differing edges are therefore pairwise *swaps* between
the four representations of the same straight pcurve - one bound loses `SPL1/2`
where its partner gains `SPL3/25`, and a different edge does the reverse. Both
sides carry every arm; the verdicts flip on 19 of 8728 pcurves because the
`getLine` acceptance tests are knife-edge on the projected parameters (the same
class of tie already documented at `line_pcurve.rs:53-71`). All 19 edges are
0 STRUCT / 0 REAL and the 3D geometry is identical, so nothing is patched: the
four forms are geometrically equivalent descriptions of one straight pcurve.

The 21-pole synthesised-curve branch (`topo_to_step/make_step_edge.rs:237-282`,
the port of `TopoDSToStep_MakeStepEdge.cxx:274-308`) is excluded as the source of
the `LINE`: it emits a **degree-1, 21-pole** spline (`Nbpt = 21`,
`Mult(1) = Mult(Nbpt) = 2`, degree 1 - `MakeStepEdge.cxx:288-307`), and that
bucket is 0 in **both** files, so the branch fires on neither side.

That branch did carry a condition divergence, now aligned. OCCT tests the *3D
adaptor* type, `BRepAdaptor_Surface SA` vs `CA.GetType() == GeomAbs_Line`
(`MakeStepEdge.cxx:274-278`), while the port tested the *pcurve*,
`surf.gp_pln().is_some() && c2d.gp_lin2d().is_some()`. On this path `CA` was
built by `BRepAdaptor_Curve(E)`, whose `Initialize` loads `myConSurf` and leaves
`myCurve` untouched when the edge has no 3D curve
(`BRepAdaptor_Curve.cxx:Initialize(E)`), and `GetType()` returns the untouched
`myTypeCurve`, initialised to `GeomAbs_OtherCurve` (`GeomAdaptor_Curve.hxx:95`,
`:179`). OCCT's plane+line shortcut is therefore **unreachable** for an edge
without a 3D curve - the arm is only reached at all when `CA.Curve().Curve()` was
null (`cxx:197`) - so OCCT always takes the 21-point spline there, while the port
would have taken the line whenever the pcurve happened to be linear on a plane.
`make_step_edge.rs` now asks the same question OCCT asks (`c2d` is no longer the
witness; the gate is the edge's 3D curve being a `gp_Lin`), which makes the arm
equally unreachable in the port.

Measured as a no-op on every instance that reaches it: after the change `T0M` and
`TDB` are byte-for-byte the counts they were before (`T0M` `LINE` 2D 5279 / 3D
1510, `TDB` 7456 / 2610, both unchanged, and the `deg=1 n=21` bucket stays 0 on
both sides, i.e. the arm still never fires). `occ` rung `rt-step` 0 STRUCT /
0 REAL, `l0` 10 records and `brep` 12 records `read`+`rt-step` 0 STRUCT /
0 REAL after the change.

### `T0M` sliver faces: both engines produce them, to 1e-13 relative

A carried-over pending item claimed OCCT's `ShapeFix_ComposeShell` /
`SplitByGrid` produces two `5.86e-4` sliver `Torus` faces on `T0M` and that the
port "has neither them nor an equivalent piece". Re-measured on the
2026-12-03 `read` records, that premise is **false**: the port has both, at the
same face positions, and they agree to ~1e-13 relative.

Locating them by smallest per-face area in each record (neither file is
`--facemesh`; the areas come from the `FACE type=... area=...` lines):

| | OCCT | port |
|---|---|---|
| smallest | `F[301]` `BSpline` `9.6631865393887983e-05` | `F[302]` `BSpline` `9.66318653923193996e-05` |
| sliver 1 | `F[1694]` `Torus` `0.00058576351251329764` | `F[1762]` `Torus` `5.85763512513433815e-4` |
| sliver 2 | `F[1695]` `Torus` `0.00058576351251504765` | `F[1763]` `Torus` `5.85763512515095680e-4` |

`COUNTS V=2717 E=4424 W=1921 F=1778 SH=7 SO=1 CS=0 C=0` is identical on both
sides, so the face population is the same and no pair is missing on either
side. The deltas are `1.4e-16` and `4.8e-17` absolute (`2.3e-13` and `8e-14`
relative), i.e. the same sliver, not an equivalent piece.

A whole-model check removes the remaining doubt about a hidden extra or missing
face. Sorting all `1778` per-face areas on each side and pairing by rank, the
two multisets agree to `1e-5` relative on `1769` of `1778` faces; the `9`
outliers are all `BSpline` and are exactly the cells already booked in
`T0M.read.diff.txt`:

| rank-paired OCCT / port | rel |
|---|---|
| `0.3208412721588562` / `0.32119304363042117` | `1.07e-3` |
| `0.32084009257000023` / `0.3204927846048394` | `1.08e-3` |
| `0.32085008124980213` / `0.3211984252509329` | `1.07e-3` |
| `0.320846571026194` / `0.3208991623164547` | `1.64e-4` |
| `0.32089916231645527` / `0.32084571051811517` | `9.33e-4` |
| `1.767804506512608` / `1.7677348582692223` | `3.94e-5` |
| `3.0745853596787986` / `3.0747010188413872` | `3.76e-5` |
| `5.275958248695308` / `5.275734760213078` | `4.24e-5` |
| `57.16971606205799` / `57.172227835488385` | `4.39e-5` |

The rank pairing also *mispairs* the four `pole-row-u-tie` faces, because their
`3.5e-4` area flips swap them with their neighbours by rank (the raw-index cells
are `FACE[45]/[50]/[51]/[54]`, where the port is `+3.5e-4` on two and `-3.5e-4`
on the other two). That is why the sort shows pairs like
`0.32089916 / 0.32084571` - a cross-pairing, not a new face. Total area is
conserved to `2.3e-6` relative (`192889.378292371` vs `192889.38062147`), and the
`T0M` area family has `12` faces on both sides with the same multiset of
distinct values, so no sliver is missing and none is invented.

Consequences: `t0m-sliver-faces` is closed and must not be re-opened. Nothing
in `ShapeFix_ComposeShell` / `SplitByGrid` is missing for this model, and there
is no face-count residual to chase. The only `T0M` residue is the already
registered `pole-row-u-tie` / `uv-clamp-equality` KNIFE families, which is the
area tie-break documented above, not a missing grid split.

### Honda reader-side: the assembly tree is flattened on written files

`SHARING` is not graded, but its occurrence census exposes a structural read-side
difference that the counts hide. Reading the **same** text (2026-12-02):

| file | engine | `COUNTS.C` | `SHARING.C` |
|---|---|---|---|
| source `Honda GX390 horizontal shaft.stp` | OCCT | 1 | 7 |
| source | port | 1 | 7 |
| `*.occ.rt-step.step` | OCCT | 1 | 7 |
| `*.occ.rt-step.step` | port | 1 | 1 |
| `*.port.rt-step.step` | OCCT | 1 | 7 |
| `*.port.rt-step.step` | port | 1 | 1 |

Both files hold exactly one distinct compound pair (`COUNTS.C=1`), so `C=7` means
OCCT's tree references that compound seven times: the product-definition chain is
kept as nested compounds. The port returns a flat compound of the 180 solids. The
port does keep the nesting on the source, so the branch that loses it is reached
only by the written files' shape, i.e. by the `186` single-solid
`ADVANCED_BREP_SHAPE_REPRESENTATION` + `NAUO` population instead of the source's
`63` `NAUO`. `STEPControl_ActorRead::TransferEntity(PD)` is not the variable: the
port's `transfer_product_definition` branch (`read.step.assembly.level` →
`list_sdr.clear()` / `list_nauo.clear()`, `ActorRead.cxx:693-701`) and the final
`(Cund.NbChildren() - nbComponents) == 1 && nbComponents == 0` selection
(`cxx:837-850`) both match the C++. `SHARING.V/E/W/F/SH/SO` are identical to OCCT
on all three files, so the difference is confined to compound nesting.

The cause is the read *path*, not a lost branch. `zz_step_census` reports
`roots=1 transferred=1 NbShapes=1` for the written file on the OCCT side, so OCCT
drops nothing either: its `OneShape()` is that one root PD's
`TransferEntity(PD)` result, a `Cund` whose children are the sub-assembly
transfers, recursively. The port's `read_step_impl` walks the same root through
`TransferRoot::ProductDefinition` and emits one **document label per geometry
owning product** (`read_assembly::collect_product_nodes`, mirroring
`STEPCAFControl_Reader`'s per-component `AddShape`), so `document_shape` glues
those labels into one flat compound. The comparison is therefore
`document labels -> compound` against `STEPControl_Reader::OneShape`, and the
nesting cannot match unless the document layer is bypassed. Nothing geometric
depends on it: `V/E/W/F/SH/SO` and every graded cell agree.

Defect found and fixed while checking that branch: the port mapped the **names**
of `read.step.assembly.level` as `assembly -> 3, structure -> 2`
(`transfer_shape.rs:267-273`), while the OCCT enum registered in
`STEPControl_Controller.cxx:142-148` is `all=1, assembly=2, structure=3, shape=4`
— "assembly" is *structure with the shapes of the final parts* and "structure" is
*only the structure*, so the two levels were inverted. Now `assembly -> 2,
structure -> 3`; `l0` stays 0 STRUCT / 0 REAL.

Related, not fixed: OCCT stores an enum static's **index** alongside its canonical
name (`MoniTool_TypedValue::SetCStringValue`, `cxx:990-1001`), so `IVal` answers 2
after `SetCVal("assembly")`. The port's `Static::ival` only parses digits, so an
enum set *by name* reads back as 0 through `ival`; only the four `read.step.*`
enums whose names the reader matches itself are safe. Fixing that means giving
`StaticEntry` an index alongside `value`, in the shared `if_select` layer.

### Flex rung: the full 7-mode baseline (2026-12-02, release)

Both flex models through all seven modes. `end4` is KNIFE-only everywhere; `Honda`
carries the parked cells:

| mode | Honda graded | Honda real cells |
|---|---|---|
| `read` | 0 STRUCT, 3 REAL | `FACE[527]`/`[2010]`/`[2250]` area |
| `rt-step` | 1 STRUCT (`COUNTS.V`), 14 REAL | 5 reader-side + 9 writer-side (table above) |
| `x-step` | 1 STRUCT (`COUNTS.V`), 5 REAL | all reader-side |
| `rt-brep` | 0 STRUCT, 12 REAL | the `read` set, pcurves carried verbatim |
| `x-brep` | 0 STRUCT, 0 REAL | - |
| `rt-iges` | 0 STRUCT, 8 REAL | `FACE[527]`/`[2010]`/`[2250]` area + `FACE[622]`/`[1671]`/`[1691]`/`[2019]`/`[8458]` bbox |
| `x-iges` | 0 STRUCT, 1 REAL | `FACE[8458]` bbox |

The only structural cell in the whole flex rung is Honda's `COUNTS.V`
14890/14889, which is abandoned as parked (no ported branch produces it). The
harness exits 6 when graded mismatches are present, so a nonzero exit on this rung
is the expected state, not a failure.

Re-measured 2026-12-03 on a fresh `release` build of the current tree, `rt-brep` /
`x-brep` / `rt-iges` / `x-iges` only (the `read` / `rt-step` / `x-step` half was
re-verified the same day): **every cell reproduces**. Honda `rt-brep` gives exactly
the 12 documented cells (`FACE[527]`/`[2010]`/`[2250]` area plus
`FACE[622]`/`[1376]`/`[1481]`/`[1691]`/`[1851]`/`[2019]`/`[2271]`/`[2301]`/`[8488]`
bbox), `x-brep` 0/0, `rt-iges` the same 8 (`FACE[527]`/`[2010]`/`[2250]` area +
`FACE[622]`/`[1671]`/`[1691]`/`[2019]`/`[8458]` bbox), `x-iges` the single
`FACE[8458]` bbox; `end4` stays KNIFE-only in `rt-brep`/`rt-iges` and
THRESH-only in `x-brep`/`x-iges`. 0 STRUCT in all eight records.

### Honda written-file REAL cells: split into reader-side and writer-side

`rt-step` reports 14 REAL cells and `x-step` 5. The difference between the two
modes is what does the splitting: `x-step` has **both** engines read the **port's**
file, so every cell it reports is reader-side; a cell that `rt-step` reports and
`x-step` does not is one where the two engines agree bit-for-bit on the port's text
and only disagree because OCCT's own written file carries different pcurves — i.e.
writer-side.

| cell | `rt-step` | `x-step` | attribution |
|---|---|---|---|
| `FACE[1482]` area | REAL | REAL | reader-side, same text |
| `FACE[2312]` area | REAL | REAL | reader-side, same text |
| `FACE[9060]`/`[9064]`/`[9071]` bbox | REAL | REAL | reader-side, `BndLib` torus/BSpline window (already the registered `honda-bbox-*` knife family) |
| `FACE[1722]`/`[1724]`/`[1737]`/`[1739]`/`[1740]`/`[1821]` area | REAL | absent (exact match) | writer-side pcurve |
| `FACE[2010]`/`[2250]` area | REAL | absent (exact match) | writer-side pcurve |
| `FACE[2301]` bbox | REAL | absent (exact match) | writer-side pcurve |

So 5 cells are reader-side and 9 are writer-side. `VOLUME`/`CENTROID` used to sit
in this table on both sides; both are now TINY in every Honda mode after the
shared-solid cache in `BRepGProp::volumeProperties` (`BRepGProp.cxx:412-553`) was
ported — see the section below. The last two rows are the
informative ones: `FACE[2010]` and `FACE[2250]` are exactly the pole-row cells
already root-caused in `read` mode, and they **vanish** when OCCT reads the port's
file — the port's writer re-projects those pcurves into a form both readers accept,
so that residual is confined to OCCT's own writer output.

The ABREP mode was never cell-pinned; measured in the 2026-12-02 flex run it
reports **12** REAL cells, not 14 — `FACE[527]` area, `FACE[2010]` area,
`FACE[2250]` area, and the bbox cells `FACE[622]`, `FACE[1376]`, `FACE[1481]`,
`FACE[1691]`, `FACE[1851]`, `FACE[2019]`, `FACE[2271]`, `FACE[2301]`,
`FACE[8488]`. That set is exactly the `read`-mode set (`FACE[527]`/`[2010]`/`[2250]`
area plus the same nine bboxes), which is the expected outcome: ASCII BREP carries
the pcurves verbatim, so no writer-side cell appears and only the reader-side
families survive.

Measured on the reader-side pair (`--facedges`, port, on
`…port.x-step.step`, face located by its bbox `-132.085275,…,195.976569,…`, record
ordinal 2101 = the harness's `FACE[2312]` pair):

```text
E ei=0 kind=circle     verts=2  PC deg=3 np=25  (0.000294269,-3.141599901) -> (1.000019884,-3.141599910)
E ei=1 kind=other      verts=1  PC deg=3 np=25  (1.000019884,-3.141599910) -> (1.000019884, 3.141585397)
E ei=2 kind=circle     verts=2  PC deg=3 np=25  (1.000019884, 3.141585397) -> (0.000294269, 3.141585406)
E ei=3 kind=other      verts=1  PC deg=3 np=25  (0.000294269, 3.141585406) -> (0.000294269,-3.141599901)
```

Both `v = ±pi` edges are closed (one vertex, `verts=1`), so they are the face's two
degenerate ends, and the pcurve `u` there is the arbitrary quantity: it lands at
`1.000019884` — **1.9884e-5 past `u = 1`**. The measured area deficit is
`660.21109003826177` vs `660.19785187919581`, i.e. **2.0e-5 relative**, which is the
same order as the overshoot. Port < OCCT here because the patch rolls back past
`u = 1` rather than extending, so integrating the out-of-domain sliver *removes*
area; that is the same `bsp-area-loop` mechanism already proved on `FACE[2010]`,
where the overshoot happened to add area instead. Sign is not part of the mechanism;
the overshoot is.

`FACE[1482]` needs a different cut. Both engines report the **same** surface and the
**same** face domain, so it is not a domain problem:

| | port | OCCT (`--facepc`) |
|---|---|---|
| surface | `udeg=3 vdeg=3 nuKnots=2 nvKnots=7` poles `(4,9)` | `BSP degUV=(3,3) npoles=(4,9) nknots=(2,7)` |
| V knots | `-35.5339, -34.6507, …, -30.2345` | same 7 values |
| face UV bounds | `U=[0, 0.09150770826555] V=[-35.53390071609, -30.23446789147]` | identical |

Field to field, only one edge's stored endpoint UV differs. The comparison has to
be `--faceuv` `UVPTS` (new, `BRep_Tool::UVPoints`) against `--facepc` `uv=`, which is
the same thing — `BRep_Tool::UVPoints(E, F)` = the pcurve evaluated at the edge's
first/last parameter. It is **not** the pcurve box (`pcb`, `BndLib_Add2dCurve`), and
not `edgeuv=` (see below):

| edge | port `UVPTS` | OCCT `uv=` |
|---|---|---|
| 1 | `(-1.2150986252310e-4, -35.426976232500003)-(0.042169495314290, -35.533900716090002)` | same (`…314289998`) |
| 2 | `(0.042169486013790, -35.533900716090002)-(0.091638142733660, -34.557678450639997)` | `(0.042169486016046, …)-(0.091580893781732717, -34.55772631448523)` |
| 3 | `(0.09150770826543422, -34.557519189482)-(0.09150770826547756, -30.234467891472)` | same |
| 4 | `(0.091507708265550, -30.23446789147)-(-5.823610004737e-5, -30.531178319425)` | same |
| 5 | `(2.78831e-12, -35.426970538407)-(-2.30949e-12, -30.531424797926)` | same |

So edge 2's far endpoint is off by `5.7e-5` in `u` and `4.8e-5` in `v` while its
start matches to `2.3e-12`.

That endpoint is **not** the vertex projection. `BRep_Tool::UVPoints` evaluates the
pcurve at the edge range end, and the pcurve is the `approxPCurve` C2 fit of 22
projected samples (`ShapeConstruct_ProjectCurveOnSurface.cxx:1106-1143` →
`cxx:1360-1445` loop → `cxx:1896-1902` cache), so its endpoint is a fit result, not
an interpolated input. Both sides overshoot the patch boundary `u_max =
0.09150770826555`: port by `1.3e-4`, OCCT by `7.3e-5`. The edge tolerance there is
`3.12e-3` and the 3D curve itself lies `1.5e-3` off the surface, so both readers are
legitimately re-projecting a curve that is not on the surface, at 24x/43x inside the
tolerance.

The projection primitive itself agrees. With `--ptuv` fixed to the world surface
(see below) the port answers the vertex foot

```
port  sol[1] uv=(0.09150771199374254, -34.55774542713650277)  d=1.54749239370781388e-3
OCCT  sol[1] uv=(0.091507711993742538, -34.557745424962818)   d2=2.3947287518409537e-6
```

`u` bit-identical, `v` apart by `2.2e-9` (the face's `v_resolution` is `9.2e-9`), i.e.
the same `Extrema_ExtPS` foot in the same `ul + du` window (`du = 3.728e-9`); OCCT's
own `ValueOfUV` then polishes it to `(0.091507715584258784, -34.557687616871533)`,
`gap = 1.53e-3`. Neither side's fit endpoint equals that foot, which is expected for
an approximating fit.

Conclusion: the `1.17e-5` relative area delta is carried by a `5.7e-5` endpoint
difference inside `ShapeConstruct_ProjectCurveOnSurface`'s approximation of a curve
that sits `1.5e-3` off its patch — well inside a `3.12e-3` edge tolerance, and with
the projection primitive proved identical to `1e-9`. No divergent branch was found;
pinning it further needs the 22 sample 2D points on the OCCT side, which the linked
8.0.0 probe cannot dump (no sources shipped).

Three diagnostic facts this measurement settles:

- `--facepc` `edgeuv=` is **not** the pcurve box: it is `BRepTools::UVBounds(F, E, …)`
  → `AddUVBounds` (`BRepTools.cxx:172-366`), which clamps a pcurve box to the surface
  bounds when the bound falls strictly inside it (`cxx:273-280`, `cxx:353-361`) — for
  edge 1 that is why OCCT prints `u from 0.0` while its own `uv=` starts at
  `-1.215e-4`. The port implements the same clamp: its face-level `U` comes out
  `[0, 0.09150770826555]` even though the raw pcurve boxes reach `-1.215e-4` and
  `0.091638`. Comparing `edgeuv` against `pcb` produces a false "clamp differs" read.
- `--ptuv` was projecting world points on the **location-free** surface
  (`BRepTool::face_surface`, `brep_tool/accessors.rs:182-189`), so on a face inside a
  located solid it answered four solutions all pinned at the window edge with
  `d ≈ 19.5`. Fixed to `face_surface_world` (`world.rs:58-70`), which is what
  `BRepAdaptor_Surface` / the OCCT probe's world-frame callers see.
- `--ptuv`'s `du`/`dv` arguments must be the **real** ValueOfUV deltas,
  `du = min(myUDelt, UResolution(preci))` (`ShapeAnalysis_Surface.cxx:1340-1352`) —
  the port prints them as `du_real`. Passing the constructor value `0.01` instead
  widens the search window to `ul + 0.01` and produces an out-of-domain foot
  (`u = 0.09163814273634278`, `2.7e-12` away from the port's own pcurve endpoint),
  which reads as a plausible cause but is an artifact of the over-wide window.



The eight `end4` area cells (2 faces x `read`/`rt-step`/`rt-brep`/`rt-iges`) are
listed in `specs/record_parity/knife_edge.txt` under the `end4-pole-row-tie`
family with their exact G17 pairs, so a move on either side drops back into REAL.
Re-ran all four modes (`-Only end4 -Set flex -Profile release`): STRUCT 0
everywhere, the eight area cells print as KNIFE with values bit-identical to the
pre-registration records, and no new cell appeared.

| mode | REAL | KNIFE |
|---|---|---|
| `read` | 0 | `FACE[275]`/`[276]` area, `FACE[434]`/`[435]`/`[436]` bbox |
| `rt-step` | 0 | `FACE[275]`/`[276]` area, `FACE[243]`/`[245]`/`[246]`/`[399]`/`[531]`/`[532]`/`[533]` bbox |
| `rt-brep` | 0 | `FACE[275]`/`[276]` area, `FACE[434]`/`[435]`/`[436]` bbox |
| `rt-iges` | 0 | `FACE[275]`/`[276]` area |

`end4` is now 0 STRUCT / 0 REAL on all seven modes; re-ran `-Only end4 -Set flex
-Profile release -Modes rt-step,x-step`: `structural: 0  real: 0  knife-only: 2`.

The six `rt-step` bbox cells are the `end4-rtstep-line-tilt` family: one pole
row of a `BSpline` patch either included or dropped from its hull. Read mode
agrees on all six (both engines wide on `FACE[243]`/`[245]`/`[246]`, both narrow
on `FACE[531]`/`[532]`/`[533]`), and `x-step` (both readers on the port's file)
keeps only `FACE[399]`, i.e. each written file is read identically by both
engines. The split is created by the text of the written `Geom2d_Line` pcurve
of the face's `u = const` edge: OCCT writes `DIRECTION('',(0.,1.))`, the port
writes `DIRECTION('',(1.33226762955E-15,1.))`, which moves `umax` from the
interior knot `0.66666666666600005` to `knot + 12 ulp`, and `BSplCLib::Hunt`'s
strict `<` then keeps one more pole column (section below). `FACE[399]` is NOT
in that family: it also differs in `xmin`/`ymax`/`zmax`, but it is the same kind
of strict-`<` tie, taken this time inside `XSAlgo`'s pcurve pick (section below).

### Honda `VOLUME`/`CENTROID`: the shared-solid cache in `BRepGProp::volumeProperties`

Honda is the only rung model whose shape reuses one solid `TShape` at several
locations (`SHARING_CENSUS` on the source file: 180 solid occurrences, 151
distinct `TShape`s, 29 duplicate placements). `BRepGProp.cxx:412-553` has a
branch for exactly that: it integrates each unique `TShape` **once** with
`volumePropertiesFaces(aSolid, aSolidProps, P, …)`, caches the result with the
instance location and orientation, and for every duplicate applies
`aRelLoc = aSolid.Location().Multiplied(aCached.Location.Inverted())` through
`GPropTransformer::ApplyTransform` (`cxx:48-73`) before `Props.Add`.

The port integrated all 9,119 faces of all 180 occurrences and summed them, so
the whole-shape `VOLUME` carried the accumulation noise of the per-face terms:
`29045855.53` against OCCT's `29045942.84` (`Δ = 87.31`, relative `3.0e-6`), and
the centroid moved by `1e-3`-`1e-2`. The per-solid volumes themselves agreed to
`4.9e-8`, which is what pinned the cause to the aggregation and not to the
integration.

`crates/occt-topo/src/brep_gprop_full/properties.rs::volume_properties_at` now
reproduces the cached branch, with two details that are easy to get wrong:

* `TopLoc_Location::Multiplied(A, B)` is `A ∘ B` (`B` first). The relative
  transform is therefore `T_solid * T_cached⁻¹` built from the two **world**
  `gp_Trsf`s (`TopoDS_Shape::Move` composes `thePosition * myLocation`). Checked
  on all 29 duplicates by mapping a cached instance's first vertex:
  `T_rel(p_cached) == p_current` to `< 5e-14`, 0 violations.
* `GPropTransformer::ApplyTransform` rotates the centre-of-mass offset with
  `aGxyz.Multiply(aR)`, which is `R * g` (`gp_XYZ.hxx:580-594`), **not** the
  row-vector product `Rᵀ * g`. With `Rᵀ` the 29 rotated duplicates swing their
  cached offsets the wrong way and the centroid lands at
  `(-24.789488, 11.979793, -120.718109)` instead of
  `(-24.788292, 11.967905, -120.701287)`; the inertia term
  (`R·I·Rᵀ`, `cxx:69-70`) was already right.

Measured after the fix (release, OCCT 8.0.0 probe):

| cell | OCCT | port | relative |
|---|---|---|---|
| `VOLUME` | `2.9045942e7` | `2.9045944e7` | `5.5e-8` |
| `CENTROID` | `(-24.788295, 11.967898, -120.701293)` | `(-24.788292, 11.967905, -120.701287)` | `7.7e-8` |

Both are TINY in all five Honda modes that had them as REAL (`read`, `rt-step`,
`x-step`, `rt-brep`, `x-brep`); `x-brep` and `read` also lose their last
`VOLUME`/`CENTROID` REAL cell. An independent volume-weighted centroid sum over
the same 180 moved terms reproduces `GaussProperties::add` bit for bit, so
`GProp_GProps::Add` (`GProp_GProps.cxx:42-100`) is not the residual.

### `end4` `FACE[434..436]` bbox: `BSplCLib::Hunt` picks the pole range on a 1-ulp tie

The three faces are not mis-paired by the harness: at the same `xmin` (which
matches to 1e-9 on both sides) their x extents are

| face | occ `xmax - xmin` | port `xmax - xmin` |
|---|---|---|
| `FACE[434]` | 167.65 (`1237.72 -> 1405.37`) | 115.17 (`1237.72 -> 1352.89`) |
| `FACE[435]` | 115.17 (`3237.72 -> 3352.89`) | 167.65 (`3237.72 -> 3405.37`) |
| `FACE[436]` | 115.17 (`2237.72 -> 2352.89`) | 167.65 (`2237.72 -> 2405.37`) |

The three faces are three instances of one deg-3/deg-3 patch family: the areas
agree on both engines (`5746.7855395336319` / `...5548487241` / `...5579385996`,
relative 3e-10) and so does the face UV window, to 1e-12 —
`U = [0.009896992..., 0.5049504950504...]`, `V = [0, 1]` on both sides at all
three x positions (`record_dump --faceuv` vs `zz_face_bnd`, whose `uv=` line is
`BRepTools::UVBounds`). Only the box differs, so the difference is neither a trim
window nor the patch geometry.

The width is decided by `BSplCLib::Hunt`, which searches with a strict `<`
(`BSplCLib.cxx`, `if (theArray.Value(aMid) < theX)`; port
`occt-gp/src/bspl/locate.rs:7-31`). A `umax` that sits exactly on the interior
knot `0.504950495050421` therefore returns one knot index lower than a `umax` one
ulp above it, and `ComputePolesIndexes`
(`GeomBndLib_BSplineSurface.cxx:40-57`, port
`geom_bnd_lib/spline_helpers.rs:106-151`) turns that index into the pole range
the convex-hull branch adds. The two ranges differ at their upper end only,
which moves `xmax` alone: the measured spans are `115.17166872194` and
`167.65132859121`, i.e. `+52.4796598691` on `xmax` with `xmin`/`ymin`/`zmin`
identical on both sides of every pair.

Which side of the tie each instance lands on is the last-bit value of that
instance's projected trim parameter, and it differs per engine (measured, 6/6 on
the rule):

| face | OCCT `umax` | occ box | port `umax` | port box |
|---|---|---|---|---|
| `FACE[434]` (x=1237) | `0.50495049505042111` (+1 ulp) | wide | `0.50495049505042100` (on knot) | narrow |
| `FACE[435]` (x=3237) | `0.50495049505042100` (on knot) | narrow | `0.50495049505042267` (+2.7e-16) | wide |
| `FACE[436]` (x=2237) | `0.50495049505042100` (on knot) | narrow | `0.50495049505042222` (+2.2e-16) | wide |

Neither engine is wrong for its own input: each box is the one its own `umax`
selects, through the same branch. The residual is the ulp of the trim edge's
projected parameter — the `uv-clamp-equality` class already documented for Honda
/ `T0M` / `TDB`, not a hull-vs-grid fallback (the window lies inside the surface
bounds in all six cases, so both sides take the pole hull). Registered as the
`end4-bbox-knot-hunt` family (6 cells, `read` + `rt-brep`; `rt-brep` repeats the
read pair bit for bit because both writers store the same pcurve set). Re-run:
`end4` `read` and `rt-brep` are 0 STRUCT / 0 REAL / 5 KNIFE.

### `end4` `FACE[243]`/`[245]`/`[246]`/`[531]`/`[532]`/`[533]` bbox: the same tie, on the written pcurve's direction

The six `rt-step` bbox cells are the same `Hunt`-on-a-knot discontinuity, but the
tie is manufactured by the file each writer emits, and the measurement runs in
both directions — which is what proves it is a coincidence of two last bits
rather than a port defect:

| face | read (source) | OCCT written file | port written file | delta |
|---|---|---|---|---|
| `FACE[243]`/`[245]`/`[246]` | both `-531.9823233324` (wide) | `-523.321548922` (row dropped) | `-531.9823233324` (unchanged) | `8.6607744104` |
| `FACE[531]`/`[532]`/`[533]` | both `-532.985269460` (narrow) | `-532.985269460` (unchanged) | `-560.9734849486` (row added) | `27.9882154886` |

The `u = const` boundary edge's pcurve is a `Geom2d_Line`; its STEP text, traced
on `FACE[243]`:

- the surface is text-identical in both files, including the poles
  (`-531.9823232324` appears 18 times in each) and the knot vector
  `(4,2,2,4),(4,1,1,4),(0.,0.333333333333,0.666666666666,1.),...`, so the interior
  knot double `0.66666666666600005` is shared;
- port: `DIRECTION('',(1.33226762955E-15,1.))`, OCCT: `DIRECTION('',(0.,1.))`;
- read back, the face U window is `[0.33333333333299886, 0.66666666666600138]`
  on the port's file (`umax = knot + 12 ulp`) and
  `[0.33333333333300003, 0.66666666666600005]` on OCCT's (`umax` = the knot bit
  for bit); `BSplCLib::Hunt`'s strict `<` turns that into one pole column more
  or less, and the extra column carries `y = -531.9823232324`.

The tilt is `getLine`'s `aDirL = (aP2d(3) - aP2d(1)) / |aVec0|`
(`ShapeConstruct_ProjectCurveOnSurface.cxx:1080-1086`, port
`pcurve_full/surface_projector/curve_projection.rs:847-861`), i.e. the last bit
of the two corner projections. The source carries no `PCURVE`, so the in-memory
pcurve is synthesised: `record_dump --faceuv` on the source gives the same face
`U = [0.33333333333287196, 0.66666666666642804]` (`umax = knot + 3.8e-13`), i.e.
in memory both engines sit well clear of the knot and read mode agrees. Writing
quantises the `LINE`'s point to the 12-digit knot and leaves the residual in the
direction only, so the tie is created by the write/read pair. Neither engine
always lands on the knot: of the 121 vertical 2D `LINE` directions in each file
the port has 101 exact `(0.,1.)` and 20 tilted, OCCT 78 exact and 43 tilted.
Registered as the `end4-rtstep-line-tilt` family (6 cells). Re-run: `end4`
`rt-step` is 0 STRUCT / 0 REAL / 9 KNIFE (`FACE[399]` closed by the family below).

`FACE[399]` does not belong to this family: its box also moves `xmin` (`+0.33`),
`ymax` (`-463.01` vs `-435.03`) and `zmax` (`-1703.25` vs `-1702.20`), and it is
the single cell `x-step` reports, so the two readers disagree on the same
written file. Cause is the pcurve the reader keeps, not the box rule: the
`XSAlgo` check re-projects it on one side only (section below).

## `end4` `FACE[399]` bbox: the `XSAlgo` pcurve check keeps a different pcurve

`end4` `rt-step` / `x-step`, FACE[399] (one of three instances of a deg-3/deg-3
patch family, area `4475.5332702...`; the instances sit at `x = 1404.87`,
`2404.87`, `3404.87` in the source):

| | `xmin` | `ymax` | `zmax` |
|---|---|---|---|
| occ | `2404.541123161` | `-435.0265150513` | `-1702.203352180` |
| port | `2404.872818227` | `-463.0147305396` | `-1703.247244122` |

Read mode on the source agrees on all three instances (narrow, `ymax =
-463.014730540`), so the split is created by the write/read pair. On the port's
written file (`end4.port.x-step.step`) both readers are opened on the same text:

- `BRepTools::UVBounds` (port `--faceuv` vs `zz_uv_boxes`): U window
  `[-2.68e-15, 0.50000000000099998]` on the port, `[-2.681318264148e-15,
  0.50000000000117661]` on OCCT; V window `0.99964640564200002` vs
  `0.99964640564704377`. V has no interior knot (`VKNOTS = [0, 1]`, order 8), so
  only the U difference moves the box.
- The surface's interior knot is `UKNOTS[2] = 0.500000000001` and the 12-digit
  text parses to exactly `0.50000000000099998`. So the port's `umax` is the knot
  bit for bit and OCCT's is `knot + 1.77e-13`; `BSplCLib::Hunt`'s strict `<`
  then drops vs keeps the last U pole column. That column is what carries
  `xmin = 2404.541123161`, `ymax = -435.0265150513`, `zmax = -1702.203352180`.
- The port's box rule is not the culprit: instance 3 (`x = 3404.54`), whose
  window does land above the knot, prints the wide box on the port too
  (`3404.541123161 ... -435.0265150513 ... -1702.203352180`).

The window differs because the two readers keep a different pcurve for the
face's 47-pole `B_SPLINE_CURVE_WITH_KNOTS` boundary edge (E0). The file text is
12-digit (`... 0.496073882868 ...`, one occurrence), the port's `--faceuv` poles
are that text (`P1 = 0.50000000000099998, 0.99598832096800005`, `P2 =
0.49607388286800003, ...`), while `zz_uv_boxes` prints OCCT's poles as
`P1 = 0.50000000000117661, 0.99598832096941436`, `P2 = 0.49607388286836035, ...`
— i.e. every pole differs at the 12th digit, the signature of a projection, not
of a parse. OCCT's `E0` also ends up with `tol = 2.6797292945842891e-05` where
E1/E2/E3 keep `1e-7`.

Both engines compute the same same-parameter deviation for the file pcurve
(port `ZZ_SP`: `maxdev = 2.679729299e-5`), so they part company at
`XSAlgo_ShapeProcessor::CheckPCurve` (`XSAlgo_ShapeProcessor.cxx:344-500`,
port `shhealing/pcurve_ranges.rs:950-1140`), the arm that runs on every written
edge whose tolerance exceeds `min(1., 2 * preci) = 2e-7`:

1. temp edge from the 3D curve + the file pcurve, `SameRange(false)`,
   `FixSameParameter` -> `tol = 2.679729270e-5`;
2. `FixAddPCurve` re-projects and the accept test is `tol_pr < tol`
   (`cxx:457-465`).

Measured on the three instances (`DOGS_PCCHK_TRACE`):

| instance | `tol` | `tol_pr` | take |
|---|---|---|---|
| 1 | `2.679729270e-5` | `2.679729299e-5` | 0 |
| 2 | `2.679702158e-5` | `2.679702103e-5` | 1 |
| 3 | `2.679765124e-5` | `2.679765139e-5` | 0 |

`tol` and `tol_pr` differ by ~3e-13 absolute (1e-8 relative), so the verdict is
decided in the last digits of two independently computed projections. OCCT keeps
the re-projected pcurve on the instance the record reports (its `tol` becomes
`2.6797292945842891e-05`), the port keeps the file pcurve, and that single pole
of difference in `umax` is the whole 28.0 bbox delta.

Not a control-flow gap. Checked and cleared, in this order:

- `BRepLib_ValidateEdge::myIsExactMethod` is `false` and `SetExactMethod` is
  never called on this path, so `Process()` runs `processApprox`
  (`BRepLib_ValidateEdge.cxx:104-227`) — the 22-control-point loop the port
  ports, not `GeomLib_CheckCurveOnSurface`.
- `read.stdsameparameter.mode` is 0 at read time (printed by `zz_uv_boxes` after
  `ReadFile`), so `cxx:436-441` does not clear the temp edge's `SameParameter`
  flag; the port's `same_p = true` matches.
- `cxx:443` / `cxx:454` are the single-argument `FixSameParameter` overload, i.e.
  the empty-face deviation arm. Switching the port's two calls to
  `fix_same_parameter_no_face` is cxx-faithful and inert here (the temp edge has
  one Cos, so both arms walk the same rep): the three `tol`/`tol_pr` pairs and
  the `0/1/0` verdicts are bit-identical before and after.
- The `curve_on_surface::resolution` override OCCT uses for the extrema `TolU`
  (`Adaptor3d_CurveOnSurface.cxx:1364-1370`) is already implemented on the port's
  `meshing::edge_discret::CurveOnSurface` (`:310-314`), so the "UNPORTED" note in
  `wire_fix/same_parameter.rs:120-129` is stale.

So the 1e-8 relative gap is the arithmetic of two deviation integrals, and the
`tol_pr < tol` tie lands on a different sample on each engine. Registered as the
`end4-xs-pcurve-pick` family (2 cells: `rt-step` + `x-step`).

## `TDB` `rt-step` `FACE[278]`/`[313]` area: the `Init2d` window on a stored 2D line

`TDB` `rt-step` carried two `REAL` area cells that no other mode reports; `x-step`
is clean, so both readers agree on each file and the split is decided by the
file text, not by the reader. Both are registered as `KNIFE`
(`edgeproj-window-tilt`) below, and the same run has one open `REAL` bbox cell.

| cell | occ (own file) | port (own file) | rel |
|---|---|---|---|
| `FACE[278]` | `37.042790923868303` | `37.0675792208565937` | `6.7e-4` |
| `FACE[313]` | `54.807487482971013` | `54.793146847752126` | `2.6e-4` |

`read` / `rt-brep` / `x-step` agree on both (`read`: `37.067579220828279` and
`54.807487483006184` on both sides).

Both faces are deg-3/deg-3 strips whose `u ~ 0` boundary is a degenerate row. The
exact UV image of that boundary is a shallow bow (~`2e-3`), and both writers store
it as an infinite `Geom2d_Line`; the two lines differ only in the X residue:

| | `FACE[278]` edge 3 | `FACE[313]` edge 4 |
|---|---|---|
| port | `Pnt=(-1.672918216262E-13, 3.996802888651E-15)` `Dir=(9.492688592931E-14, 1.)` | `Pnt=(-5.051519210909E-14, -6.28318530718)` `Dir=(8.152590153898E-15, 1.)` |
| occ | `Pnt=(-7.126237303482E-14, 6.661338147751E-16)` `Dir=(5.687633133692E-14, 1.)` | `Pnt=(-4.239827581943E-14, -6.28318530718)` `Dir=(6.626577086256E-15, 1.)` |

`ShapeFix_EdgeProjAux::Init2d` (`ShapeFix_EdgeProjAux.cxx:285-350`) cuts such a
line by the surface range with `cfi = (uf - Pnt.X()) / Dir.X()`, so the `~1e-14`
X residue decides where the written window starts. When that start excludes one
end of the edge, `XSAlgo_ShapeProcessor::CheckPCurve` (`cxx:393-412`) measures a
multi-unit distance between `Curve3d()->Value(start)` and
`Surface()->Value(pcurve(start))`, removes the pcurve, and
`ShapeFix_Edge::FixAddPCurve` reprojects the 25-pole deg-3 interpolate; when it
does not, the line survives with its COS range.

Measured with `PCSET=1` on the port's own file and on the same file with only the
two line numbers replaced by the OCCT ones:

| file text | the cell's own drop (`PCDIST`) |
|---|---|
| port numbers | none - no `PCDIST` line carries the edge's UV pair, the edge stays registered `np=2` |
| OCCT numbers | `d1=1.308075e1 d2=2.137749e-11 uv1=(0,1.252935472) uv2=(0,1.571073360) rr=Some((1.2529354717462522,1.5710733596709994)) 3d=(0.834623415,1.571073360)`, and the edge re-registers `np=25` |

The swapped text reads back as `FACE[278] area = 37.0427909238627677` against
OCCT's `37.042790923868303` (`5e-12`), so the stored numbers alone reproduce the
cell; the `PCCHK-ADD` list is byte-identical, i.e. no re-projection accept moved.
The direction is opposite on the two faces (`FACE[313]` keeps its line in OCCT's
file and loses it in the port's), which is why the pair sits on opposite sides.

So this is the already registered `edgeproj-window-tilt` family
(`specs/record_parity/knife_edge.txt`), not a control-flow gap: the port's
`edge_pcurve_check` mirrors the cxx span test, the endpoint budget and the
`tol_pr < tol` accept, and both engines agree on every one of the four readings.

Build note, measured while keying these two: the harness never builds, it runs
`target\<profile>\examples\record_dump.exe`, and a stale `debug` binary
(2026-12-03 19:16) was in place when these cells were first measured tonight. That
binary wrote `FACE[278]`'s `u=0` edge without the 2-pole `LINE` (whole-file census
`B_SPLINE_CURVE_WITH_KNOTS` 4862 against 4863), so its own round trip reported
`37.0428` where the current build reports `37.0676`, and its `FACE[313]` read
`54.793146847752084`. After `cargo build --example record_dump` the two profiles
agree exactly on the same file (`debug` and `release` both read the current port
file as `54.793146847752126` and `37.0675792208565937`), and the current port file
now carries `B_SPLINE_CURVE_WITH_KNOTS` 4863 / `LINE` 10065, i.e. OCCT's counts, so
`TDB`'s entity residual of `4863/4862` in the census section is also a stale-binary
artifact. Build the profile before a run.

Re-run on the current tree (`78610339`, `-Profile release` and `debug` identical),
`TDB` `rt-step` keeps the three cells above as `KNIFE` and adds one `REAL` cell that
the earlier baseline did not have:

```text
FACE[214] bbox  occ=10.776808583 14.806384670 -289.325141176 16.822898315 16.848157109 -283.593497344
                port=10.776808583014001 14.556944769974001 -289.32514097910001 ...
```

Only `ymin` differs (`14.556944769974` against `14.80638467`, `0.2494`), the other
five bounds agree to `1e-9`, and the face is a `BSpline` one. That is the
`uv-clamp-equality` / window shape (`GeomBndLib_BSplineSurface::Box` hull vs 20x20
grid), so it is a window cell rather than a surface difference - but it is a real
deviation from the recorded baseline and is left open, not registered, because the
window pair has not been measured. Three more `TINY` face areas
(`FACE[185]`/`[205]`/`[316]`, `1e-8`..`1.3e-6` relative) also appear on this tree.

## Record-parity rung `occ` (2026-12-02, release, OCCT 8.0.0 probe)

`specs/record_parity/run_record_parity.ps1 -Set occ -Modes read,rt-step,x-step,rt-brep,x-brep,rt-iges,x-iges`
over `a3n00`, `acs10`, `ATU01038`, `bottom`, `motoc`, `T0M`, `TDB`, `top` = 56 records,
structural 2, real 0. Both `STRUCT` cells are `acs10` `rt-iges` / `x-iges` and are one face.
Re-run 2026-12-02 reproduces them at the same values (`VALID 0 / 1`, `COUNTS.E 3764 / 3763`,
`FACE[0] edges 5 / 4`, OCCT area `-0.0024668708271688065` on `rt-iges` and
`-0.0024668708271661441` on `x-iges`, port `141.36847634378663` on both).

### `acs10` IGES FACE[0]: OCCT-side non-idempotency, not a port gap

| mode | writer | `VALID` | `COUNTS.E` | FACE area |
|---|---|---|---|---|
| `read` (source STEP) | - | 1 / 1 | 3764 / 3764 | 141.36847634078828 / 141.36847634 |
| `rt-step` | each | 1 / 1 | equal | 141.36847634070978 |
| `rt-iges` | OCCT | 0 / 1 | 3764 / 3763 | -0.0024668708271688065 / 141.36847634378663 |
| `x-iges` | port | 0 / 1 | 3764 / 3763 | -0.0024668708271661441 / 141.36847634378663 |

`zz_acs10_ig` (built by `build_zz_acs10_ig.bat`) reads both IGES files, so the whole
face region is identical text (`128` entity `0021393P0046406-0046415`, boundary
`144/142/102/126/110` at `0021381P0046400-0046581`, 62-line index offset only): the
writers agree, so this is reader-side.

The face is a V-periodic BSpline patch (`deg=(3,3)`, 26 V poles) whose two
`u=const` sides are **degenerate**: in the source STEP they are zero-length 3D
curves (`c3d1 == c3d2`, tol 6.3017e-3 / 4.7847e-3) carrying a full-V 2D line
pcurve; the two other sides are the same 3D circle stored twice with different V
pcurves. Declared patch range in both IGES files: `U 1.613221029e-3..1`,
`V 10.260841209..20.52180405`, and the `102` loop sits exactly there.

`zz_acs10_ig` on the read-back:

| | surface | face UV | edges | `BRepGProp` mass |
|---|---|---|---|---|
| OCCT (FixShape off) | `knotsV 9.528036923..19.788999764`, `IsVPeriodic=1` | `v=(10.260962841,20.5219256807)` | 4 | +2.4668290875694094e-3 |
| OCCT (FixShape on, the record's setting) | same | same | 5 | -2.4668708271688065 |

OCCT's IGES transfer re-windows the periodic surface to the interior period
`[9.528036923, 19.788999764]` while it keeps the file's trim loop at
`[10.260841209, 20.52180405]` — a one-period-wide loop pushed 0.7329 past the
patch it is trimmed on. On a V-periodic patch the two boundary arcs then wrap onto
the same 3D circle, which is why the enclosed area collapses to the 2.5e-3 sliver
and why `BRepCheck` reports `VALID 0`. The port keeps the surface window the file
declares, so its trim stays on the patch and reproduces the source's
141.36847634; it therefore reads to `VALID 1`.

Reproducing OCCT here would mean reproducing the window mismatch, i.e. adding a
branch OCCT only reaches through this inconsistency — out of scope per the port
gates. The two cells stay recorded as `STRUCT` (the `KNIFE` band covers `REAL` /
`TINY` only). Any future `IGESToBRep_BasicSurface` / `ShapeFix` work that touches
periodic-surface windowing must re-run
`run_record_parity.ps1 -Only acs10 -Set occ -Modes rt-iges,x-iges`.

## Record-parity `occ` rung: `TDB` `rt-step` FACE[2074] bbox (2026-12-02)

The `KNIFE` line `TDB|rt-step|FACE[2074] bbox|…` is reproduced by a fresh run
(`-Only TDB -Set occ -Modes rt-step` → `knife-only: 1`, `real: 0`), so the entry is
stable. What it is worth checking is the *evidence note* attached to it, because
that note described the mechanism as "OCCT's reader rejects its own written
pcurve". Measured on the 2026-12-02 files, the reader is not the variable — the
**stored per-edge tolerance** is.

`data\occ\TDB.stp` decoded by the same probe (`occt_probe --facepc` on the plane
face that owns the growing box), against OCCT reading each written file:

| edge (3D range) | source `TDB.stp` | OCCT reads the port's `rt-step` file | OCCT reads its own `rt-step` file |
|---|---|---|---|
| edge 3 (`0 .. 0.0312027`) | `1.9563192068358185e-4` | `1.9563191826642328e-4` | `1e-7` |
| edge 4 (`0.2786553 .. 1.1217053`) | `1e-7` | `1e-7` | `1.8782100275099251e-3` |

So the OCCT round trip **moves** the `1.956e-4` tolerance off edge 3 onto edge 4
(and inflates it to `1.878e-3`), while the port's file gives OCCT back exactly the
source's two tolerances. The boxes follow: `BRepBndLib::Add` on a plane face boxes
the edges' 3D curves enlarged by `BRep_Tool::Tolerance(edge)` plus
`Enlarge(Tolerance(face))` (`BRepBndLib.cxx:127-131`), which is why the OCCT-read
box of OCCT's own file is `1.8782100275099251e-3` larger on all six sides.

The rebuild is identical on both files, so it cannot be the cause:

```
OCCT reads port file, edge 4: pcurve=Geom2d_BSplineCurve deg=3 npoles=4
  uv=(26.398000335711043,11.797753962500025)-(34.812386250139816,11.276875029900026)  tol=1e-7
OCCT reads own  file, edge 4: pcurve=Geom2d_BSplineCurve deg=3 npoles=4
  uv=(26.398000335711043,11.797753962500025)-(34.812386250139816,11.276875029900026)  tol=1.8782100275099251e-3
```

Same pcurve to every printed digit, different tolerance, therefore different box.
That closes the pending `write-pcurve-residue` item as **not to be reproduced**: the
port's writer is idempotent under OCCT's reader and reproduces the source's edge
tolerances, and matching OCCT's cell would mean making the port write a file that
degrades those tolerances the way OCCT's own writer does. Per the port gates that is
reproducing a writer defect, not porting a branch.

Probe note: an earlier 8-minute `record_dump` sweep on this cell
(`task 929157`, killed at the harness timeout, `exit 4294967295` = `-1` as `u32`)
filtered stderr for two tags, `PCSETRB` and `FIXADDPC`, that **do not exist** in the
tree — `PCSET` is the only one and it hangs off the seam overload
`set_edge_pcurves` (`crates/occt-topology/src/tgeometry/registry_pcurves.rs:160`).
The two files it produced carry one identical `PCSET` line each (`id=5`,
`r=(π, 3π)`, `nobs`), so storage was never the variable. Do not re-run that sweep.

## Record-parity `flex` rung: `end4` FACE[275]/[276] area (2026-12-01)

`specs/record_parity/run_record_parity.ps1 -Only end4 -Set flex -Modes
read,rt-step,x-step,rt-brep,x-brep,rt-iges,x-iges` = 7 records, 0 STRUCT. Two cells
(`FACE[275]` / `FACE[276]` area, an instanced pair) differ by
`242.69971774277101` (OCCT) vs `242.70727699566811` (port), i.e. `+7.559e-3`,
`3.1e-5` relative, and only in the four modes whose input file was **not** written
by the port:

| mode | input file | cells |
|---|---|---|
| `read` | `data/occ/flex/end4.stp` | 2 |
| `rt-step` | OCCT-written STEP | 2 |
| `rt-brep` | OCCT-written BREP | 2 |
| `rt-iges` | OCCT-written IGES | 2 |
| `x-step` / `x-brep` / `x-iges` | port-written | 0 |

`data/occ/flex/end4.stp` has `EDGE_CURVE` 49414 and `PCURVE` 0 / `SURFACE_CURVE`
0: the face carries **no** pcurve, so every reader synthesises one through
`ShapeConstruct_ProjectCurveOnSurface::approxPCurve`. The port writes pcurves, so
in the `x-*` modes both engines read the same 2D curve and agree to 1e-15.

Face 7302 (the record's `FACE[275]`) is a BSpline patch whose `u = 0` boundary is a
**degenerate pole row**: edge 1 has no 3D curve (`BRep_Tool::Curve` null), its
pcurve is the 2D line `u = 0`, and `ShapeAnalysis_Surface::ValueOfUV` at that row
answers an arbitrary `v` (`v = 0.0551` for the shared corner point). Every
interior evaluation agrees between the engines to 1e-15 (`--d2` at (0.5,0.5),
(0.9,0.5), (0.5,0.995), (0.1,0.02): same `p`, `ru`, `rv`, `ruu`, `rvv` to 1e-14;
same `|Su x Sv|`), so the surface is not the variable.

What differs is the synthesised pcurve of the **top** edge (edge 4, `v ~ 1`, `u`
0.78 -> 0, touching the pole at its `u = 0` end):

| | pcurve 2D box over the edge range | corner `v` |
|---|---|---|
| OCCT | `u=(-8.7e-16, 0.78374569875974864)`, `v=(0.99999932819661119, 1)` | `1.0` |
| port | `u=(0, 0.78374569875975475)`, `v=(0.99996050171097950, 1.00013029086420691)` | `0.99996106480861735` |

Edge 1's pcurve range differs by exactly the same amount
(`0.991014871374` vs `0.990975936179`, `= 1 - 0.99996106480861735`), i.e. both
edges inherit one shared corner UV that the two engines place 3.89e-5 apart in `v`.

Because a C2 interpolation is exact through its samples, an endpoint error
propagates: the port's corner `v` is 3.9e-5 low and its top pcurve then bows
1.3e-4 *outside* the patch (`v > 1`) in the middle. `BRepGProp_Gauss::Compute`
(non-adaptive, `BRepGProp.cxx` -> `BRepGProp_Sinert::Perform` -> `cxx:1126-1211`)
integrates the face as a Green contour over `BRepGProp_Face::D12d`, so that bow is
domain area: the port's per-arc masses are arc2 `0.0787177`, arc3 `242.6209607`,
arc4 `0.0075993` — the `+7.56e-3` delta is the arc-4 term.

Same family as the parked `pole-endpoint-rule` / `pole-window-rule` items for
Honda `FACE[2010]`/`[527]`/`[2250]` (the pcurve endpoint at a degenerate pole row
is decided by which `Extrema_ExtPS` foot `ShapeAnalysis_Surface::ValueOfUV` keeps
out of the tied ones); end4 `FACE[275]` is a second, cheaper instance of it. The
earlier "`getLine` corner cache" attribution is withdrawn - measured on both
sides, OCCT's own `ValueOfUV` returns the tied-row answer without any cache, see
"`--ptuv` flag artifact, and the window `ValueOfUV` really uses".

### Every `v` on the degenerate row is an exact preimage

Measured geometry of the row (`zz_face_area --d2`): `S(0,0) = S(0,0.5) = S(0,1)
= S(0,0.0089851286) = S(0,0.9999610648) = (-4921.9182348720997,-552,
-450.76349208180102)`. The whole `u = 0` row is **one point**, so every `v` in
`[0,1]` is an exact preimage of the corner and the projected `v` is a tie broken
by the oracle's internal state, not by geometry.

The same 3D point gets these answers, all inside OCCT 8.0.0
(`zz_getline_dbg` on `data/occ/flex/end4.stp`, face 7302):

| call | `v` |
|---|---|
| `ShapeAnalysis_Surface::ValueOfUV(P, 1e-2)` | `0.056088153365` |
| `ShapeAnalysis_Surface::ValueOfUV(P, 1e-3)` | `0.056114780486` |
| `ShapeAnalysis_Surface::ValueOfUV(P, 1e-5)` | `0.056115978915` |
| `ShapeAnalysis_Surface::ValueOfUV(P, 1e-7)` | `0.0` |
| `ShapeAnalysis_Surface::NextValueOfUV((0,1), P, 1e-2, 1e-2)` | `0.034282122507` |
| `Extrema_ExtPS` solutions over the window | `-2.47e-9`, `0.034282`, `0.055147` |
| the port's projection at the reader precision `5.080e-2` | `0.99996106480861735` |

What OCCT **stores** for that end is exactly the surface corner:

| edge | OCCT pcurve (probe `zz_face_pc_compare`) | port pcurve (`--faceuv`) |
|---|---|---|
| 1 (`u = 0` iso) | `Geom2d_Line` `(0,1) -> (0,0.0089851286261062608)` | `Geom2d_Line` `(0,0.99996106480861735) -> (0,0.00898512862992151)` |
| 4 (top) | `Geom2d_BSplineCurve deg=1 poles=2`, `(0.78374569875974864,0.99999932819661119) -> (-8.676945724609341e-16, 1)` | `deg=3 poles=25`, `P1 (0.78374569875975475,0.99999932819643689)`, `P25 (0,0.99996106480861735)`, `v` box max `1.00013029086420691` |

## The deciding call is `ValueOfUV(P0, 5.080e-2)`, not the corner hint

Re-running the probe at the face's own precision (`zz_getline_dbg ... 5.08e-2`)
reproduces the accept, and `getLine` is in fact reached:

```text
EDGE 3d=Geom_BSplineCurve range=(0.000000007,1.000000000)
   end0=(0.783745699,0.999999328) end3=(-0.000000000,1.000000000)
   gap=1.514e-04 maxdist=5.070596e-03 (k=5 t=0.227272733) verdict=accept
   corner0=(0.0000,0.0000) d2=0.000e+00 next=(-0.000000000000,0.034282122507) gap=9.113e-13
   corner2=(0.0000,1.0000) d2=0.000e+00 next=(-0.000000000000,0.034282122507) gap=9.113e-13
```

`d2 = 0.000e+00` on `corner2 = (0, 1)`: the corner cache **does** hit (the pole
`(1, NbPolesV)` is bit-identical to `P0`), so the projector's hint is the corner.
The chain from there (`ShapeAnalysis_Surface.cxx`):

1. `SurfaceProjectorWithCache::NextValueOfUV` (`cxx:106-115`) calls
   `ShapeAnalysis_Surface::NextValueOfUV((0,1), P0, 5.08e-2, 5.08e-2)`.
2. That calls `SurfaceNewton((0,1), ...)` (`ShapeAnalysis_Surface.cxx:1065-1160`),
   whose first iteration breaks on `nrm2 < 1e-10` (`:1091-1095`): at `u = 0` the
   row is degenerate, so `Su x Sv = 0`. Newton returns 0 **without moving off the
   hint**.
3. `NextValueOfUV` therefore falls to `return ValueOfUV(P3D, preci)` (`:1240`), and
   that call answers `(0, 1)` — the accepted `end3`.

So the `1.0` comes from `ValueOfUV`'s own Extrema window, which is a function of
`preci` (`du = min(|ul-uf|/20, UResolution(preci))`): the same 3D point answers
`1.0` at `5.08e-2`, `0.056088` at `1e-2`, `0.0` at `1e-7`. The port answers
`0.99996106` at the same `5.08e-2`. Every one of those is an exact preimage (the
whole row is one point), so this is a tie-break inside a single function, not a
missing branch.

Two consequences, both visible in the record:

1. The port keeps `v = 0.99996106`, which is **not** the singular UV, so its top
   edge cannot be the 2-pole chord: `getLine`'s normal-line check stays alive and
   bails (`IGES_TRACE=1` -> `TRACE getLineBail reason=normal i=1 dist=3.4e-1
   uv=(0.748...,0.968...) tol=5.080e-2 nb=23 cn1=1` on the twinned instance).
   `approxPCurve` returns null, `Perform`'s tail takes the interpolant
   (`cxx:769-771`), and its C2 bow reaches `v = 1.00013`. Because `getLine` never
   accepts, the `theP2OnIso` pin and `projectDegeneratedPoints` never get a chance
   to act either (`cxx:1147-1155` returns before them).
2. With the corner at `1.0` the chord is the patch's `v = 1` boundary; the only
   singular UV on it is the `u = 0` end, where `|Su x Sv| = 0` takes OCCT's
   `isNormalCheck = false` arm (`cxx:1040-1046`) and the flat-distance test
   (`cxx:1060-1076`) accepts at `maxdist = 5.07e-3 < 5.08e-2`, so OCCT stores the
   2-pole chord and its area is the exact patch area.

Closing this cell therefore means reproducing one tie-break in
`ShapeAnalysis_Surface::ValueOfUV` for a degenerate row at `preci = 5.080e-2`
(the parked `pole-endpoint-rule` / `pole-window-rule`), not adding a snap. The
cells stay unregistered until that tie-break matches.

### The tie-break is an `Extrema_GenExtPS` rewrite, not a port gap

The port's `Extrema_ExtPS` layer is a line-for-line port of the 8.0.1 tree:
`Extrema_ExtPS::Initialize` takes `nbU = nbV = 44` for a B-spline and replaces a
degenerate side with `300` (`Extrema_ExtPS.cxx:239-261`), which is exactly what
`crates/occt-geom/src/extrema_surf/point_surface_extrema.rs:370-396` does, and
`Extrema_GenExtPS::Perform` is the 8.0.1 element-type classifier
(`Extrema_GenExtPS.cxx:975-1079`: `Extrema_Face` / `Extrema_UIsoEdge` /
`Extrema_VIsoEdge` / `Extrema_Node` local-minimum rules) plus `FindSolution`
(`:935-951`, `math_FunctionSetRoot` on `Extrema_FuncExtPS`), mirrored by
`gen_ext_ps/engine.rs:691-770`.

On a degenerate row every grid node of that row is the same 3D point, so *all* of
them are exact minima. Measured per side:

| probe | feet kept for `P0` |
|---|---|
| OCCT 8.0.0 (`zz_getline_dbg end4.stp 242.69 242.71 5.08e-2`) | `nb=1` in every window it prints: `(0, 0.034282165416777)` for `[0,1]x[0,1]`, `(0, 0.033811389757405)` for the `v`-padded window, `(0, 0.056088153365419)` / `(0, 0.055146874382966)` for the `u`-padded ones, all `d2 = 0` or `~1e-25` |
| port `--ptuv`, window `[0,1]x[0,1]` (`du = dv = 0`) | 1: `(0, 0.03428216363210632)`, `d = 0` - matches the 8.0.0 row above |
| port real call (`ZZ_VOU` on the corner) | `du=5.330542526e-4 dv=0`, `ext=(-1.49e-15, 0.3127985802939632)`, `d=0` |

**CORRECTION (2026-12-03): the `--ptuv` row that used to be here ("3 feet:
`(0, 0.03428216363210632)`, `(0, 1.0)`, `(0, 0.55819928327097723)`") was a probe
artefact and so was the "tie-break rule is still unpinned" conclusion drawn from
it.** `--ptuv` used `ExtPs::with_window`, which keeps `Extrema_ExtPS`'s own
default `Extrema_ExtFlag_MINMAX` (`Extrema_ExtPS.hxx:60`), while
`ValueOfUV` sets `Extrema_ExtFlag_MIN` (`ShapeAnalysis_Surface.cxx:1350`); the
maximum pass reports a foot per node on a collapsed row. It also used
`preci = 5.08e-2` instead of the face's own `1.0e-2`, which changes
`UResolution`/`VResolution` and therefore the window. With both fixed, `--ptuv`
reproduces the real call exactly (`nbext = 2`,
`sol1 = (0, 0.31279858029396324)`, `sol2 = (0, 0.65112843551797051)`, both `d = 0`),
and OCCT 8.0.1 at the same window also reports `nbext = 2` - `(0, 0.162867336152)`
at `sqdist = 8.43e-25` and `(0, 1.0)` at `sqdist = 0`, so it keeps the second. The
tie-break rule is therefore **pinned**: a strict `dist2Min > dist2` scan, which
keeps the earlier foot on an exact tie (port) and the later one when it is
strictly closer (OCCT). See "`--ptuv` flag artifact, and the window `ValueOfUV`
really uses".

What is established is the outcome. On both
twins the 8.0.0 probe accepts the top edge — `end3=(-0.000000000,1.000000000)`,
`maxdist=5.070596e-03`, `verdict=accept` against the face's
`FixShape.Tolerance3d = 5.08e-2` — because `v = 1.0` is the singular end of the
row, where `getLine` disables its normal check
(`ShapeConstruct_ProjectCurveOnSurface.cxx:1040-1046`). The port lands elsewhere,
`getLine` returns null, `Perform`'s tail stores the deg-3 / 25-pole interpolate
(`cxx:769-771`), whose C2 bow reaches `v = 1.0001303` and adds `7.559e-3` of
`BRepGProp_Sinert` contour area. So the cell is an `Extrema_GenExtPS` version
difference, not a missing branch: the port follows the 8.0.1 `.cxx` it is checked
against, and bending it to 8.0.0's superseded implementation would break gate 2.
The same mechanism is what the Honda `FACE[527]`/`[2010]`/`[2250]` area cells and
the `T0M`/`TDB` pole-row `KNIFE` entries run on.

**CORRECTION (2026-12-03): the "version difference" attribution above is false.**
An OCCT 8.0.1 build was produced from `D:\source\OCCT-src` (git tag `V8_0_1`) and
the same probe was compiled against it; see the section below. The two oracle
versions emit **byte-identical** records, so the pole-row family is a genuine port
deviation and not version skew. The mechanism described above (shared corner UV,
`getLine` bail, C2-interpolated pcurve bow) is still the correct causal chain; only
the "not our bug" conclusion is withdrawn.

### Measured (`extrema-row-grid`): the pole-row enumeration is identical; the winner is a last-bit tie

The open question after the corrections above was whether the port's
`Extrema_GenExtPS` grid *enumerates* a different set of feet on a degenerate pole
row (`pole-extrema-grid` / `extrema-row-grid`). It does not. The enumeration was
compared foot by foot on the `T0M` pole-row family (`occ` face 53, area
`0.320844116239`, the same face the diff report calls `FACE[51]`), at the window
`ShapeAnalysis_Surface::ValueOfUV` really uses, i.e.
`du = min(myUDelt, UResolution(preci))` - **not** the `min(0.05, UResolution)`
window `zz_extps` prints by default.

Reproduce (both sides, same 3D corner, `preci = 0.01`):

```text
zz_extps801.exe data/occ/T0M.stp 0.32084 0.32085 1.01474384e-11 -199.55844 29.1110454 0.01 \
   9.56903134461909591e-15 0.00409583208457614534
record_dump.exe data/occ/T0M.stp \
   --faceuv -0.1500001 -199.5584404 28.5132646 0.1500001 -198.1717536 29.2258301 \
   --ptuv 1.01474384e-11 -199.55844 29.1110454 0.01 9.56903134461909591e-15 0.00409583208457614534
```

| foot | OCCT 8.0.1 | port |
|---|---|---|
| 1 | `u = 0.0001136363636372227`, `v = -1.5707960778963073`, `sqdist = 4.035353244e-15` | `u = 0.00011363636363722`, `v = -1.57079607789629883`, `d = 6.35244310365804499e-8` |
| 2 | `u = 0.99988636363636296`, `v = -1.5707960778963181`, `sqdist = 4.035352790e-15` | `u = 0.99988636363636296`, `v = -1.57079607789629949`, `d = 6.35244309778155804e-8` |
| winner | 2 (foot 2 is strictly closer) | 2 (foot 2 is strictly closer) |

`nbext = 2` on both sides, the two `u` values are the grid ends
`1/8800` and `1 - 1/8800` of the `44`-sample grid that
`Extrema_GenExtPS::BuildGrid` lays over `[uf-du, ul+du]`, and the strict
`dist2Min > dist2` scan (`ShapeAnalysis_Surface.cxx:1359-1371`) picks the same one.
So on `T0M` the extrema layer is already aligned and the `3.5e-4` area deltas of
`FACE[45]`/`[50]`/`[51]`/`[54]` are **not** an extrema-grid defect - they are the
`getLine` accept/reject `pole-row-u-tie` already registered.

That same measurement also exposes why the family cannot be closed by a branch fix.
On `occ` face 77 (`FACE[54]`, area `0.320850081250`) the two feet sit at
`u = 1.1e-4` and `u = 0.99989`, i.e. the two ends of one degenerate row, and their
3D positions differ by only `5.6e-8` - inside the face's `1e-7` tolerance. Measured
squared distances:

| side | foot 1 | foot 2 | winner |
|---|---|---|---|
| port | `d = 8.83881222918564678e-8` | `d = 8.83881266148170690e-8` | 1 |
| OCCT 8.0.1 `ValueOfUV` | - | - | `u = 0.99988636363633576`, i.e. 2 |

The two feet are equidistant to ~`1e-15` in squared distance, so the verdict flips
on last-bit differences in the surface evaluation and in the trimmed U range (port
`U = [3.287e-13, 0.99999999999997213]`, OCCT `[0, 1]`; the port's pole rows also
coincide bit-exactly where OCCT's differ by `1.3e-14`, which is what makes
`myUDelt` read `0` instead of `9.57e-15`). Reproducing OCCT's pick therefore needs
bit-identical pole data, not another `Extrema` branch - and the graded consequence
of the flip is a `u` jump from `1.1e-4` to `1.0`, which is the whole `3.5e-4` area
delta. This is a tie among near-exact minimizers resolved by floating-point noise,
so it stays parked with `pole-row-u-tie`; do not add a tie-break predicate.

### Measured (`pole-row-u-tie`): `getLine`'s verdict is decisive given its input; the input is the tie

With the `Extrema` enumeration pinned, the next candidate for the `T0M` pole-row
`KNIFE` entries was the `getLine` accept/reject split (`ShapeConstruct_ProjectCurveOnSurface.cxx:1036-1078`),
because OCCT stores a deg-3/25-pole interpolate where the port stores a 2-pole
chord. A `TRACE getLineMargin` line (gated by `IGES_TRACE`, inert otherwise) now
prints the distance of the worst sample to each threshold on the *accepting* side,
which the existing `TRACE getLineBail` could not show. On `T0M` (same faces as
above):

| face boundary edge | arm | worst sample vs threshold |
|---|---|---|
| `v = 0` row (`u` from `0` to `1`) | normal | `2.289e-5` vs `1.000e-2` (`tol`) |
| `u = 1` row (`v` from `0` to `-pi/2`) | flat, after the normal check was disabled on the collapsed row | `4.566e-6` vs `1.000e-4` (`tol2`) |
| `v = 0` row, other side | normal | `3.501e-14` vs `1.000e-2` |

All three accepts sit 14x to 22x inside the threshold, so the verdict is not a
knife-edge inside `getLine`; the two tests are also a line-for-line transcription of
`cxx:1036-1078` (same `aNb`-loop bounds, same `|Su x Sv|^2 < SquareConfusion`
disable, same `aTol2 = max(aTol2, 2*aTol2*aFirstPointDist)` growth, same squared
`aFirstPointDist`). So `getLine` is excluded as the cause of the family.

What is left is where the two `ValueOfUV` answers come from at all. They are not a
window difference and not a Newton-polish divergence in magnitude; they are a
last-bit ordering of two exact preimages on one collapsed row:

- The `ValueOfUV` window is **`du = 0`, `dv = VResolution(preci)`** on this face, not
  the `min(0.05, UResolution)` window a naive probe prints. `myUDelt` collapses to
  `0` because `u = 0` and `u = 1` are the same seam (`ZZ_VOU` prints
  `du=0.000000000e0 dv=4.220946622e-3 res=(1.398561143e-2,4.220946622e-3)`), and
  `dv` is `GeomAdaptor_Surface::VResolution(0.01) = 4.2209466216659719e-3`
  bit-for-bit on both sides. Both therefore lay the same `44` grid nodes at
  `1/8800` and `1 - 1/8800` and enumerate the **same two feet with bit-identical
  `u`**, so the window and the grid are not the difference (an earlier note here
  claimed `myUDelt = 9.569e-15`; that was a stale hand-copied `dv` from another
  face and is retracted).
- The two answers then differ only in `v`, and only in the last bits. Measured on
  the read-time projection point `P = (1.016183e-11, -199.55844027296703302,
  29.11104536008985733)` at the same `preci = 0.01` and the same
  `du = 0 / dv = 4.2209466216659719e-3`:

| foot | OCCT 8.0.1 `u` | OCCT `v` | OCCT `sqdist` | port `u` | port `v` | port `d2` |
|---|---|---|---|---|---|---|
| 1 | `0.00011363636365769405` | `-1.5707963267949294` | `5.717440866e-27` | `0.00011363636365769` | `-1.57079632679493519` | `5.750519811e-27` |
| 2 | `0.99988636363634253` | `-1.5707963267949474` | `6.427259518e-27` | `0.99988636363634253` | `-1.57079632679493852` | `5.438759248e-27` |
| winner | | | 1 | | | 2 |

  The feet sit `1.3e-14` to `1.4e-14` from the collapsed row `v = -pi/2` on both
  sides - i.e. **1 to 4 ulps of the coordinate magnitude** (`ulp(-199.558440272967)
  = 2.8e-14`), not `2.6e-7`. The residuals are therefore ordered by evaluation
  noise: the port's two `q` values differ from OCCT's by `2.8e-14` in `y` and
  `6.8e-14` in `z`, which is one to two ulps. Both `dist2Min > dist2` scans are
  implemented identically (`ShapeAnalysis_Surface.cxx:1359-1371`), so the flip is
  the same `pole-row-u-tie` as `T0M` `FACE[180]`: an exact tie between two
  preimages, broken by rounding.

  This is directly demonstrable inside the port alone. Two read-time projection
  points `2.7e-13` apart on this same face, same `preci`, same window:

  | point `x` | port foot 1 `d2` | port foot 2 `d2` | port `ValueOfUV` |
  |---|---|---|---|
  | `1.016183e-11` | `5.750519811e-27` | `5.438759248e-27` | `u = 0.99988636363634253` |
  | `1.013445e-11` | `5.420953328e-27` | `5.703502587e-27` | `u = 0.00011363636365769` |

  A `2.7e-13` nudge flips the answer between the two ends of the seam. An earlier
  note in this document attributed the split to "OCCT's `math_FunctionSetRoot`
  stalls `2.64e-7` short of the row while the port converges onto it" (OCCT
  `v = -1.5707965904276309`, residual `6.590e-08`); that number is not reproducible
  with the exact point and window - neither side has a solution at `-1.5707965904`
  in any window measured here - and is retracted with the rest of the
  truncated-input measurements above.

  The `v` that `getLine` receives therefore differs by `1e-14`, not `2.6e-7`. What
  flips the stored pcurve class is the `u` jump from `1.1e-4` to `1.0` (the two ends
  of one closed seam), which is a `pole-row-u-tie` consequence, not a `getLine`
  tolerance effect.

That is the same conclusion the extrema measurement reached by another route: the
family is decided by floating-point behaviour on a degenerate row, not by a branch
the port is missing. Registered as `pole-row-u-tie`, not patched.

### Implemented: `BSplSLib_Cache` is now the one surface evaluator (`GeomAdaptorSurface`)

2026-12-03. The missing structure found earlier - OCCT evaluates every B-spline
sample through `BSplSLib_Cache` (`GeomAdaptor_Surface.cxx:1026-1461`) while the port
had a single raw-`BSplSLib` evaluator - is now ported and wired:

- `crates/occt-gp/src/bspl/surface_cache.rs`: `D1`/`D2` plus
  `toLocalParamsD0` (division, `cxx:45-61`) and `toLocalParams` (inverse multiply,
  `cxx:65-88`), `EvaluatePolynomials` (`cxx:91-224`), `D1Local`/`D2Local`
  (`cxx:349-583`).
- `crates/occt-geom/src/geom_adaptor_surface.rs`: `EvalD0` (`cxx:1026-1084`) with no
  side arm, `EvalD1`/`EvalD2` (`cxx:1122-1264`, `:1266-1461`) with the
  `(USide != 0 || VSide != 0) && IfUVBound(...)` `LocalD1`/`LocalD2` arm first and
  the cache otherwise, `TolU = TolV = 0` (`Load(S)`, `hxx:150-162`).
- `Extrema_GenExtPS` (`engine.rs`, grid + `compute_edge_parameters` + sphere) and
  `Extrema_FuncPSNorm` (`func_ps_norm.rs`) share one `GeomAdaptorSurface`, as both
  are handed the same `Adaptor3d_Surface&` (`Extrema_ExtPS.cxx`).

Measured on `T0M` read against the 8.0.1 oracle:

| cell | before | after | OCCT |
|---|---|---|---|
| `FACE[255]` area | `57.172227835` | `57.169716062` | `57.169716062` |
| `pole-row` strip | `0.321193044` | `0.32084127..` | `0.32084127..` |
| `pole-row` strip | `0.320492785` | `0.32084387..` | `0.32084387..` |
| `pole-row` strip | `0.320494314` | `0.32084411..` | `0.32084411..` |
| `pole-row` strip | `0.321198425` | `0.32085008..` | `0.32085008..` |
| `FACE[238]` area | `5.275734760` | `5.275958249` | `5.275958249` |
| `FACE[180]` area | `3.074701019` | `3.074585360` | `3.074585360` |

All seven land within `1e-14` relative, i.e. the seven registered `pole-row-u-tie`
`T0M|read` area entries now match and have been dropped from `knife_edge.txt`
(lines `FACE[45]/[50]/[51]/[54]/[238]/[255]/[180] area`).
`FACE[1760] bbox` (the `torus-section-floor` entry) stays: that one is a `BndLib`
45-degree cross-section, not an evaluation tie.

**Correction, measured 2026-12-03.** The two `uv-clamp-equality` bbox entries
`FACE[64]`/`FACE[224]` were dropped in the same edit and that was **wrong**: they
were never closed. Their pairs still reproduce bit for bit
(`-7.5000984539999997 … 95.575058013000003` vs
`-7.4999947894707093 … 95.575109937511286`, and the `[224]` pair), so they are
back in `knife_edge.txt` with their original text. Re-measured with three binaries
(HEAD, HEAD + the evaluator work, HEAD + the evaluator work with the
`SurfaceNewton` adaptor wiring reverted) the `T0M.port.read.txt` record is
**byte-identical** in all three, so none of this session's uncommitted work moves
`T0M` / `TDB` at all.

That measurement also exposes a second, pre-existing error: the four twin strips
`FACE[44]/[46]/[47]/[53]` are **`REAL` and unregistered at HEAD**. The seven
dropped entries above are genuine matches, but the tie did not disappear - the four
mismatching members of the family are now the *other* twins
(`occ 0.32084009… / 0.32084…` against `port 0.32119232… / 0.32049055…`), so
`occ` `read` is **4 `REAL` cells, not 0**. The rung table row "`T0M` (39 cells)
KNIFE-only" and the band table's "`REAL` 4 = all Honda `flex`" are stale on this
point and are corrected in place below. Not registered here: the pairs are new
numbers on new face indices, and the honest state is "four unregistered `REAL`
cells at HEAD", which is what a re-run must be graded against.

**Process hazard (the actual lesson).** Pruning an entry from `knife_edge.txt` is a
*grading* change, not a bookkeeping one: if the recorded pair still reproduces, the
cell does not disappear - it silently becomes `REAL`, and the rung summary line
then reads "0 REAL" from the pruned file while the record it was written from
still fails. That is exactly how the four cells above went missing. So:

* never prune an entry on the strength of a single mode; re-run that rung in that
  mode first, and
* when a prune is real, the cell must leave `.target-gate/record/<stem>.read.diff.txt`
  entirely, not change band.

Verified 2026-12-03 that no *other* rung carries the same damage: `l0` (5), `l1`
(4), `l2` (6), `iges` (2) and `brep` (12) `read` were all re-run on this tree and
each reports `0 STRUCT / 0 REAL / 0 knife-only`, so over-pruning is confined to the
`occ` `read` row corrected here.

**Process hazard (the actual lesson).** Pruning an entry from `knife_edge.txt` is a
*grading* change, not a bookkeeping one: if the recorded pair still reproduces, the
cell does not disappear - it silently becomes `REAL`, and the rung summary line
then reads "0 REAL" from the pruned file while the record it was written from
still fails. That is exactly how the four cells above went missing. So:

* never prune an entry on the strength of a single mode; re-run that rung in that
  mode first, and
* when a prune is real, the cell must leave `.target-gate/record/<stem>.read.diff.txt`
  entirely, not change band.

Verified 2026-12-03 that no *other* rung carries the same damage: `l0` (5), `l1`
(4), `l2` (6), `iges` (2) and `brep` (12) `read` were all re-run on this tree and
each reports `0 STRUCT / 0 REAL / 0 knife-only`, so over-pruning is confined to the
`occ` `read` row corrected here.

The same-face entries for `rt-step` / `rt-brep` / `rt-iges` are NOT touched yet:
each mode has to be re-measured before its pair is known to be obsolete.

### Implemented: `ShapeAnalysis_Surface::SurfaceNewton` evaluates through the adaptor

`ShapeAnalysis_Surface.cxx:1088` reads `SurfAdapt.D2(U, V, ...)` and `:1098`
`SurfAdapt.Value(U, V)`, i.e. the same `GeomAdaptor_Surface` the rest of the class
uses. `pcurve_full/surface_projector/newton_uv.rs::surface_newton` was calling the
raw `Surface::d2` / `Surface::value`, which is the last evaluator in the
`ValueOfUV` path that bypassed the cache. It now builds one `GeomAdaptorSurface`
per call and uses it for `rsfirst`, every `D2`, and every `rs`.

Measured effect on the `occ` rung (`read`):

| cell | before | after |
|---|---|---|
| `T0M` `FACE[64] bbox` | `KNIFE` (uv-clamp-equality) | unchanged - still `KNIFE` (see the correction above) |
| `T0M` `FACE[224] bbox` | `KNIFE` (uv-clamp-equality, opposite direction) | unchanged - still `KNIFE` |
| `TDB` `FACE[167] bbox` | `KNIFE` | unchanged - still `KNIFE` |

So it changes **no** graded cell: the `occ` `read` record is byte-identical with
and without the wiring, and `l0/l1/l2/iges/brep` `read` stay `0 STRUCT / 0 REAL`.

The flip is not gone, it moved: four members of the same strip family (bbox
`x in [13,14]` mirrored, `z in [25.85,26.72]` etc.) went from `0.320840093`
(matching) to `0.321192323` (`+1.09e-3`), i.e. they now take the *other* foot of the
same tie. `--ptuv` on the `FACE[467]` corner shows the remaining gap is still
last-bit: after the wiring the port enumerates `nbext=1` (OCCT also `1`) with
`sq = 2.05103835357463069e-28` against OCCT's `2.019483917e-28`, a `1.1e-16`
difference in the projected point - below one ulp of the `~15`/`~120` coordinates.

**The evaluation is no longer the difference.** `zz_extps` (args 10/11) prints
OCCT's `aAdapt.D2` at a UV, and `PORT_SURFD2` now prints the port's adaptor `D2`
next to its raw `D2`. At `(0.5, -0.0024089158384594371)` on `FACE[467]` - a point
on the collapsed `v = vmin` row, so both sides take the `LocalD2` arm - every
component matches at 17 digits:

| term | OCCT | port adaptor |
|---|---|---|
| `d1u` | `(2.5774487379161745e-15, -9.7088742829080481e-16, -1.6275017541003412e-15)` | identical |
| `d1v` | `(-0.18683196771784208, -3.2675374966500303, 10.1695347797805)` | identical |
| `d2uu` | `(3.7478277711401084e-16, 3.1614324204096663e-16, -4.2533799151044735e-17)` | identical |
| `d2vv` | `(-224.67440628555536, -193.93081480220744, 9.7787990494752339)` | identical |
| `d2uv` | `(-6.029255120711345, 2.2730433915164854, 3.8108277174599534)` | identical |

(the raw path is still off: `ruu = 3.74897847395837949e-16`). `PosTol`
(`GeomAdaptor_Surface.cxx:72`, `PConfusion * 0.5`), `Span` and the `TolU = TolV = 0`
side test all match, so the remaining flip is in the `Extrema_GenExtPS`
enumeration order or in `ValueOfUV`'s `dist2Min > dist2` scan, not in the
evaluation.

The small ladder is unchanged: `l0` 35 / `l1` 28 / `l2` 42 / `iges` 14 / `brep` 84
records over all seven modes, `0 STRUCT`, `0 REAL`.

Current gate state (stopping point, `occ` rung `read`):

- `STRUCT` 0 everywhere.
- `T0M` `REAL`: `FACE[44]/[46]/[47]/[53] area` - the four flipped members of the
  strip family above.
- `TDB` `REAL`: `FACE[214] bbox` - the cell that opened when `SurfaceNewton` was
  routed through the adaptor.

Both are the same last-bit tie, decided after the `Extrema` enumeration rather than
in the surface evaluation.

### Pinned: the remaining five cells are the `NextValueOfUV` grid-node fallback

Measured on `T0M` `FACE[44]` (bbox `13,-221.258837,20.618657 / 14,-220.848361,21.780338`).
OCCT `--facepc` and the port's `--faceuv` on the same face:

| boundary edge | OCCT | port |
|---|---|---|
| `u = 0` | `deg=1 npoles=2`, `(0.00011363636,-1.5707963268) -> (-1.23e-13,2.06e-14)` | same |
| `v = vmin` | `Geom2d_Line`, `-> (0.99983827176775686,-1.5707963267949001)` | `npoles=2`, `-> (0.999886363636,-1.570796326795)` |
| `u = 1` | `deg=3 npoles=25`, `(1,-3.97e-16) -> (0.99983827176775686,-1.5707963267949001)` | `npoles=2` chord, `(0.999999999999,0) -> (0.999886363636,-1.570796326795)` |
| `v = 0` | `deg=1 npoles=2` | same |

So only the `vmin` end of the `u = 1` and `v = vmin` edges differ, and the port's
value is `1 - 1/8800` while OCCT's is a refined `0.99983827176775686`.

`--ptuv` at that collapsed corner
(`13.000000000009299,-220.84836103466401,21.7803377570891`, window `du = 6.46e-14`,
`dv = 3.70e-8`) returns a **single** `Extrema` solution:

    sol[1] uv=(0.47675028790626894,-1.57079632679490566) d=2.89e-14 sq=8.36e-28

- and the stored pcurve endpoint is `0.999886363636`, not `0.47675`. So the endpoint
is produced *after* `Extrema`, by the `NextValueOfUV` / iso fallback carrying the
previous edge's `u` along the collapsed row - the same arm identified for Honda
`FACE[527]`. `1/8800` is `Extrema_GenExtPS::Perform`'s first grid parameter
(`U0 = PasU / myusample / 100`, `Extrema_GenExtPS.cxx:540`, `= 1/8800` at
`myusample = 88`), and the `u = 0` edge lands on `1/8800` while the `u = 1` edge
lands on `1 - 1/8800`: both ends of the same grid, on a row whose 5 poles span
`9.95e-14`.

`getLine` is inside its thresholds on the port's samples
(`getLineMargin normal=7.227419637e-4 flat=4.565705885e-6 tol=1e-2 tol2=1e-4
nb=23 cn1=1 arm=flat-after-normal`, i.e. 22x inside `tol2`), so the accept is not a
knife-edge in `getLine` either - it is fed the wrong `u` at the far corner.

Conclusion: the five cells are the registered `pole-row-u-tie` family seen through
the `NextValueOfUV` seed, not a missing branch and not an evaluation difference.
Not patched; do not add a tie-break predicate.

#### Correction (2026-12-03): not the `NextValueOfUV` seed - it is `ValueOfUV` at the working `preci`

The `--ptuv` window above was wrong: it passed `dv = 3.70e-8`, which is
`VResolution(1e-7)`, while `getLine` runs at `tol = 1e-2` and `ValueOfUV` then uses
`dv = min(sa_v_delt, VResolution(1e-2)) = 3.696399627e-3`. Re-measured at the real
window, and against OCCT's own `ShapeAnalysis_Surface`:

| measurement | OCCT | port |
|---|---|---|
| `--ptuv` at `preci=1e-2`, `dv=3.70e-3` | - | `nbext=2` |
| foot 1 | (`voUV` selects the other one) | `u=1.1363636358875e-4`, stored `sq=8.507076e-27` |
| foot 2 | | `u=9.9988636363641e-1`, stored `sq=9.718766e-28` |
| `ValueOfUV(P, 1e-2)` | `u=1.136363636e-4`, `gap=7.427e-14` | `u=9.9988636363641e-1`, `gap=1.921e-14` |
| `ValueOfUV(P, 1e-3)` | | `u=9.9988636363643e-1`, `gap=1.066e-14` |
| `ValueOfUV(P, 1e-5)` | `u=4.7675026e-1` | `u=4.7675026101055e-1` |
| `ValueOfUV(P, 1e-7)` | `u=4.7675028790626894e-1`, `gap=2.8916994303251375e-14` | identical to 17 digits |

Four things follow, and they retire the seed theory for `T0M`:

- At `preci <= 1e-5` the two sides are **bit-identical** (`4.7675028790626894e-1`,
  `gap = 2.8916994303251375e-14`), so there is no evaluation difference and no
  missing branch. `SurfaceNewton` also bails identically (`nrm2 < 1e-10`).
- The divergence appears only once `disSurf <= preci` stops the Newton/`possLockal`
  block (`ShapeAnalysis_Surface.cxx:1385`) and `UVFromIso` decides. Both sides then
  select a **grid node**, not the true foot: OCCT the first node `1/8800`, the port
  the last `1 - 1/8800`. `1/8800` is `Extrema_GenExtPS`'s first grid parameter
  (`U0 = PasU / myusample / 100`, `Extrema_GenExtPS.cxx:540`).
- The 300-sample `IsoIsDeg` branch (`Extrema_ExtPS.cxx:242-258`) is **not** the
  separator: at `v = vf - 3.7e-3` the u-derivative is `1.10900763431999146e-3`
  (OCCT) / `1.10900763431381194e-3` (port), both far above `TolMax = 1e-9`, so both
  stay on the 44x44 grid (`iso_deg=(false,false)`). The boundary value at `vf`
  itself is `1.88009607882122566e-13` on OCCT.
- `NextValueOfUV` is not needed to reproduce either answer: OCCT's probe returns the
  same `1.136363636e-4` from the corner seed `(0,vmin)` **and** from `(1,vmin)`
  (`ZZ corner0`/`corner1 next`), and the port's `ValueOfUV` alone already returns
  `1 - 1/8800`. So for `T0M` the stored endpoint is a plain `ValueOfUV` answer at
  `preci=1e-2`; the earlier "carried by the preceding edge's cache seed" reading
  applies only to Honda `FACE[527]`, not here.

`getLine`'s verdict follows mechanically and is confirmed on both sides by
`zz_getline_dbg` (rebuilt with an `ISO` line) at `preci=1e-2`:

| edge | OCCT | port |
|---|---|---|
| `u = 0` (`Ellipse 4.712..6.283`) | `end3=(-1.2e-13,0)`, `maxdist=7.227812e-04` -> accept | `7.227419637e-4` -> accept |
| `u = 1` (`Ellipse 0..1.5708`) | `end3=(1.136363636e-4,-1.570796)`, `maxdist=1.067466e-01` -> **REJECT** | `p2=(9.99886363636e-1,-1.570796)`, `4.565705885e-6` -> accept |

So the port's chord stays on `u ~ 1` and is accepted, while OCCT's chord spans the
whole patch and is rejected into `Perform`'s interpolant tail (`cxx:769-771`).
Still not patched, and still no tie-break predicate.

#### Final measurement (2026-12-03): the two sides enumerate the same feet; the selection is below the double-precision floor

Raised the probe's foot print to `%.17g` and compared the `ValueOfUV` answer itself
(`uvuv(preci=1e-2)` on the `u = 1` edge, whose last sample is the collapsed corner):

| | OCCT | port |
|---|---|---|
| `u` | `0.0001136363635887533` | `0.000113636363588753` (foot 1) |
| `v` | `-1.5707963267948291` | `-1.57079632679492942` (foot 1) |
| `gap` | `7.42678628297954674e-14` | foot 1 `9.2234e-14`, foot 2 `3.1175e-14` |

The `u` matches **to all 17 digits**, so the grid node, the local-search path in `u`
and the enumeration agree. Only `v` differs, by `1.0e-13`, in the flat direction of a
row that is degenerate in `v`; `Extrema_GenExtPS::FindSolution` bounds the local root
finder by the *widened* window (`cxx:941-949`, `UVinf = myumin`, `UVsup = myusup`), not
by `FirstVParameter..LastVParameter`, so both sides are allowed outside `[vf, vl]` and
neither is clamping differently.

Both then apply the identical rule (`ShapeAnalysis_Surface.cxx:1359-1371`, strict
`dist2Min > dist2`) to **their own** stored `SquareDistance`:

| foot | OCCT `sq` -> `d` | port `sq` -> `d` |
|---|---|---|
| `u = 1/8800` | `5.51571544930531454e-27` -> `7.4268e-14` | `8.50707600190339131e-27` -> `9.2234e-14` |
| `u = 1-1/8800` | `9.30224779436617121e-27` -> `9.6448e-14` | `9.71876635232286544e-28` -> `3.1175e-14` |

OCCT's `5.52e-27 < 9.30e-27` keeps foot 1; the port's `8.51e-27 > 9.72e-28` keeps
foot 2. Both are correct scans over their own input.

The input is not resolvable. At `P.y = 220.848361034664` one ulp is `2.842171e-14`, and
the two distances being ordered are `7.4e-14` and `9.6e-14` - **2.6 and 3.4 ulp**, with
their difference (`~2e-14`) *smaller than a single coordinate ulp*. Because `P` lies on
the collapsed row, `|P - S(u,v)|` is pure round-off of the coordinates, so no
double-precision scan can rank the two feet reproducibly; the winner is decided by the
last bit of the Newton path in `v`.

Verdict: this is not a missing branch and not an evaluation difference - `u` is
bit-identical and `v` is a 1e-13 round-off in an ill-conditioned direction. Matching it
would require reproducing OCCT's exact floating-point Newton trajectory bit for bit in
`v`, which is neither a branch nor a rule. Recorded as the `pole-row-u-tie` family and
**closed as not-to-be-patched**: no tie-break predicate, no epsilon, no clamp.

### Measured (`T0M` `FACE[180]`): the tie is in the residual of two exact preimages

`FACE[180]` (OCCT face 490, area `3.0745853597`, `degU=3 degV=3`, `nbU=4 nbV=6`,
`uKnots 0(x4) 1(x4)` - a patch closed in `u`: `u = 0` and `u = 1` are the same seam
but the surface reports `IsUPeriodic() == false`, so no period fold applies) stores
a 2-pole chord in OCCT and a deg-3/25-pole interpolate in the port. The difference
is one `ValueOfUV` answer at the shared corner `P = (11.729983198, -121.708291,
-189.840531)`: OCCT answers `u = 1.1363636363649e-4`, the port answers
`u = 9.9988636363637e-1`, i.e. the *other end of the closed seam* - the same 3D
point, so the 2D chord becomes the full patch diagonal, `getLine`'s normal test then
fails (`TRACE getLineBail reason=normal i=1 dist=8.673e-2`), and `Perform`'s tail
stores the interpolant (`cxx:769-771`).

Both sides enumerate exactly the same two feet, at the same `u` to the last digit, and
both apply OCCT's rule (`ShapeAnalysis_Surface.cxx:1359-1371`, strict `dist2Min >
dist2`, so the first of an exact tie wins). The surface evaluation is bit-identical
too: for the same `(u, v)` OCCT and the port both return `11.72998319795100564` (and
`11.729983197951` at the foot that lands on `P`). The winner still flips, because the
Newton stops at a `v` a few ulps apart and the residual is a *linear extrapolation in
`v`* just below the degenerate row:

| foot | OCCT 8.0.1 `v` | OCCT `sqdist` | port `v` | port `d2` |
|---|---|---|---|---|
| 1: `u = 1.1364e-4` | `-0.10044856909972703` | `0.0` (exact) | `-0.100448569099727228` | `2.839899259e-29` |
| 2: `u = 1 - 1.1364e-4` | `-0.10044856909972702` | `3.155443621e-30` | `-0.100448569099727089` | `0.0` (exact) |
| winner | | 1 -> `u = 1.1364e-4` | | 2 -> `u = 0.999886` |

The residual is `|S(u,v) - P|` where `S(u,v)` for `v` at/below `vmin` is a clamped-span
extrapolation, so `O(|Sv| * (v - vmin))`: a `2e-16` difference in the converged `v`
swings it between `0` and `3e-30`. Every one of these numbers is a legal exact
preimage of the same point, so `dist2Min > dist2` is deciding a tie between two
rounding residues, not between two projection branches.

Reproduce (all arguments at full precision; a rounded input produces spurious
residuals - see the retraction below):
`zz_extps801.exe data/occ/T0M.stp 3.0745 3.0746 11.72998319795100031 -121.70829072396800541 -189.84053145978899124 0.01 0 1.3501425623485138e-4`
versus `record_dump.exe data/occ/T0M.stp --faceuv <box> --ptuv 11.72998319795100031 -121.70829072396800541 -189.84053145978899124 0.01 0 1.3501425623485138e-4`.

An `FSRDBG` run of the port's `math_FunctionSetRoot` on this foot shows the same
degeneracy from the inside: `df = [[5.3e-27, -2.08e-12], [-2.08e-12, 9.98e+02]]`, so
row 1 of the Jacobian is singular to 15 digits, `math_Gauss(DF, 1e-9)` rejects it
(`big <= TINY`) and `SearchDirection` falls to `math_SVD(..., 1e-6)` on both sides.
The stopping iterate then sits on the flat valley `v = vmin` where every `u` is an
exact root.

Two superseded measurements are retracted. An earlier probe run passed the point as
`11.729983198 / -121.708291 / -189.840531` (9 decimals) and handed `dv` as
`1.350142562e-4` (10 significant digits); both are truncations of
`11.72998319795100031 / -121.70829072396800541 / -189.84053145978899124` and
`1.3501425623485138e-4`. That run reported `sqdist = 2.34e-20 / 4.56e-20` and made
OCCT's `ValueOfUV` look inconsistent with its own `Extrema_ExtPS`. With the exact
inputs OCCT is fully self-consistent: `Extrema_ExtPS` picks foot 1 and `ValueOfUV`
returns foot 1's `u = 1.1363636363649207e-4` bit-for-bit. The 9-digit point, not a
version or algorithm difference, produced the `1.5e-10` residue. `GeomAdaptor_Surface::UResolution`/`VResolution`
were checked for the same class of error: `Geom_BSplineSurface::Resolution` computes
`Tolerance3D * myMaxDerivInv` (`Geom_BSplineSurface_1.cxx:2197-2221`) while the port
divides (`bspline_surface/surface.rs:319-338`), but for this face
`tol / maxderiv == tol * (1 / maxderiv)` exactly, so the formula difference is not
exercised here and was not changed.

Consequence for the family: closing these cells requires reproducing
`math_FunctionSetRoot`'s iteration-for-iteration stop on a *singular* Jacobian
(`SearchDirection` takes `math_Gauss(DF, 1e-9)` then `math_SVD(..., 1e-6)`, both of
which the port mirrors, so the divergence is one step further down, in the
rank-deficient iterate path), not a missing projection branch. It stays parked as
`pole-row-u-tie`; no predicate is added.

### Measured: `T0M` `FACE[238]` / `FACE[255]` are the same collapsed-row tie

Both cells were booked as if `getLine`'s accept/reject threshold sat on opposite
sides on the two engines. Re-measured with full-precision points and the real
`preci = 0.01` window, that framing is wrong: on both faces the edge lies on a
row that collapses to a single 3D point, so **every** `u` on that row is an exact
preimage and the projection answers are mutually interchangeable. `getLine` is
not deciding anything marginal; it is receiving a different-but-equally-exact
endpoint.

`FACE[238]` (OCCT `FACE 1356`, area `5.2759582487` vs port `5.2757347602`). The
edge at `range = (-0.001126561177, 0.297177727408)` runs along `u = 0`; at
`v = vmin` the whole `u` range collapses, and the port's `Extrema` enumerates
**three exact feet**:

```text
ZZ_EXTPS n=1/3 uv=(1.13636363636361590e-4,-1.12656117707619647e-3) d2=0.0
ZZ_EXTPS n=2/3 uv=(2.32618921775892329e-1,-1.12656117707434335e-3) d2=0.0
ZZ_EXTPS n=3/3 uv=(7.48863636362176316e-2,-1.12656117707572397e-3) d2=0.0
```

all with the identical `q = (27.49545417022969929, -146.69538823408799999,
-107.55497696452299294)`. The port takes the first (`u = 1/8800`); OCCT's
`ValueOfUV` answers `u = 0.0748863636362` - a third grid node, `sol 3` of its own
list, with `sqdist` `1.022363733e-27` tying `sol 2` exactly and `sol 1` larger by
`3.8e-30`. Neither answer is `u = 0`, and neither engine is "inside" or "outside"
a threshold.

The port's resulting chord `(1/8800, vmin) -> (0, vmax)` is accepted on the
**flat arm** with `TRACE getLineMargin normal=-inf flat=1.277900955e-8
tol=1.000e-2 tol2=1.000e-4 nb=23 cn1=1 arm=flat-after-normal`, i.e. a `7800x`
margin inside `tol2`, so the accept is not a knife edge.

`FACE[255]` (OCCT `FACE 467`, area `57.1697160621` vs port `57.1722278355`). Here
the tie resolves the other way and the consequence is visible in pcurve quality.
The `u = 0` edge at `range = (-1.43437300056659001, 0.00240891583845901)`:

| | OCCT | port |
|---|---|---|
| class | `Geom2d_BSplineCurve` `deg=1` `poles=2` | `Geom2d_BSplineCurve` `deg=3` `poles=47` |
| endpoints | `(-6.2305848803347605e-16, 1.4343730005665938)` -> `(0.00011363636363567296, -0.0024089158384594371)` | `(0, 1.43437300056659001)` -> `(0, -0.00240891583845901)` |
| `PCURVE_DEV` max | `1.1363636363567296e-4` | `1.22178573439899962e-1` |
| adjacent Line edge | `u = (0.000113636364 .. 1.0)` | `u = (0 .. 1.0)` |

**Corrected 2026-12-03: the port does not clamp the whole edge at `u = 0`.** The
`IGES_TRACE` probe line on this edge reads

```text
TRACE getLine kind=Other n=45 cache_n=2 hit=false from_cache=true
      curve=(18.1294537186065,-126.758446451391,-145.572176142577)
           -(14.9993793431169,-120.563233803165,-157.85691167514)
      probes=(0.0000,1.4344)(0.0000,0.0000)(0.0000,0.0000)(0.2559,-0.0024)
```

and `cxx:911-916` probes `thePoints2d(1)`, `(2)`, `(3)`, `(theNbPnt)`. Only indices
`1` and `theNbPnt` are written before `approxPCurve` runs; `cxx:755-759` leaves the
interior entries at `(0,0)`, so the two middle tuples are the **init sentinel, not
projection answers**. The measurements are then: the `vmax` corner projects to
`u = 0`, and the `vmin` corner projects to `u = 0.2559`.

The `vmin` corner sits on the collapsed row, so `u = 0.2559` is an exact but
wrongly chosen preimage; with it the 2D chord stops being the near-`u = 0` line and
`getLine` bails on the flat arm
(`TRACE getLineBail reason=flatdist i=1 first=7.270142e-27 dist1=3.444828e-2
tol2=1.000e-4`). `isAnIsoparametric` then answers `true`

```text
TRACE getLineIso n=45 iso=1 typeU=1 par2d3d=0 p1iso=1 p2iso=1
      v1=(0.000000000,1.434373001) v2=(0.000000000,-0.002408916)
      t1=-0.002408916 t2=1.434373001 pout0=0.000000000 pout1=1.401718866
      poutlast=0.000000000 nout=45
```

so `cxx:1364-1376` sets `p2d = (isoValue, tPar)` with `isoValue = 0` for **every**
sample, taking only `v` from `pout` (`pout` itself is `cxx:1164-1168` zero-init, so
the `0` entries are unfilled walks). That is the step that lifts the chord's
`1.136e-4` error to `0.122`: one wrong foot at the collapsed corner, amplified
three orders by the iso pin plus the 45-point fit.

The surface itself, the patch poles, the other three pcurves and every COUNT cell
agree, and the boundary-contour term `BRepGProp_Sinert` integrates between `u = 0`
and `u = 0.000113636364` is worth the recorded `5.2e-4` area.

Consequence: both cells stay in `pole-row-u-tie` and the previous wording
("`getLine`'s maxdist test lands under `0.01` for the port and over it for OCCT")
is retracted - `getLine` accepted with a `7800x` margin, and on `FACE[238]` OCCT
did not answer `u = 0` at all. The `0.122`-sized `FACE[255]` consequence is one
wrong foot at the collapsed corner and the same single defect seen on Honda
`FACE[527]` (`u = 0.5814` vs OCCT `1.1364e-4`), end4 `FACE[275]`/`[276]`
(`0.3128`) and the T0M/TDB pole families: the parked `extrema-row-grid` item, not
a per-face threshold.

### An OCCT 8.0.1 oracle exists: 8.0.0 and 8.0.1 records are byte-identical

Every parity cell in this document was measured with `specs/occt_probe`, which linked
the installed OCCT 8.0.0 distribution (`D:\source\occt-8.0.0`). The port is written
against the 8.0.1 sources, so "is this cell a port gap or an oracle version
difference?" was an open question for several parked families. It is now settled,
because a version-correct oracle was built:

| piece | value |
|---|---|
| sources | `D:\source\OCCT-src`, `git describe` = `V8_0_1`, `b8f597c677811d1f9f4d8a97f5ae2825c0353a42` |
| build | `D:\source\occt-8.0.1-build`, Ninja + MSVC 19.44, Release, `BUILD_MODULE_{Visualization,Draw,ApplicationFramework}=OFF`, TBB from the 8.0.0 3rdparty bundle |
| toolkits | the probe's link set: TKernel TKMath TKG2d TKG3d TKGeomBase TKBRep TKTopAlgo TKPrim TKBO TKBool TKGeomAlgo TKShHealing TKXSBase TKDESTEP TKDEIGES TKMesh TKOffset |
| probe | `specs/occt_probe/occt_probe801.exe`, built by `build801.bat`, run by `run801.bat` |
| sanity | TKernel.dll 1562112 bytes (8.0.1) vs 1712640 (8.0.0): different binaries |

One build detail worth keeping: an OCCT source build does not copy
`src/Deprecated/NCollectionAliases` into `inc`, so `build801.bat` also passes
`-I D:\source\OCCT-src\src\Deprecated\NCollectionAliases` (the release distribution
ships those legacy alias headers inside `inc`; they are pure typedefs).

Result on Honda `read` (both sides read the same `data/occ/flex/Honda GX390
horizontal shaft.stp`, deflection 0.1, angle 0.5):

```text
sha256  8.0.0 occ.read.txt  = 92F1EB952B1820E16D9A6F47F63C511D5795A372FBC91699A56BC4F15458F5EC
sha256  8.0.1 occ.read.txt  = 92F1EB952B1820E16D9A6F47F63C511D5795A372FBC91699A56BC4F15458F5EC
```

Byte-identical, 9119 faces on both. In particular the three disputed cells agree to
the last digit between the two oracles:

| cell | 8.0.0 | 8.0.1 | port |
|---|---|---|---|
| `FACE[527]` area | 0.36924528426696229 | 0.36924528426696229 | 0.36908591210654734 |
| `FACE[2010]` area | 37.349744297676295 | 37.349744297676295 | 37.354622304454928 |
| `FACE[2250]` area | 5.7574322968056864 | 5.7574322968056864 | 5.7561973928486401 |

Consequences:

1. The Honda `FACE[527]`/`[2010]`/`[2250]` area cells, the `end4` `FACE[275]`/`[276]`
   area cells and the `T0M`/`TDB` pole-row families are **not** oracle artifacts.
   They are real port deviations and stay graded.
2. The "the port follows the 8.0.1 `.cxx`, the oracle is superseded" argument must
   not be used again to park a cell. It was only ever an assumption; it is now
   measured and false.
3. Any future "is it the oracle version?" question is cheap to answer: pass
   `-ProbeLauncher specs\occt_probe\run801.bat` to `run_record_parity.ps1` and the
   same inputs are graded against the 8.0.1 oracle. The parameter only swaps the
   launcher; the records, bands and knife lists are unchanged.

The same check was run across the graded ladder in `read` mode, i.e. the mode that
carries almost every pole-row cell:

| set | 8.0.1 verdicts | versus 8.0.0 |
|---|---|---|
| `occ` (8 models) | 0 STRUCT, 0 REAL, `T0M`/`TDB` KNIFE, 3 THRESH, 1 TINY | identical |
| `flex` (Honda + end4) | Honda 3 REAL + 9 KNIFE; end4 KNIFE-only | identical |

Record text is byte-identical for Honda, end4, `T0M` and their diff reports; the one
exception found anywhere is `TDB` **mesh** output, which is a THRESH-band field and
therefore never decides a verdict:

| `TDB` read | 8.0.0 oracle | 8.0.1 oracle | port |
|---|---|---|---|
| `MESH.nv` | 72724 | 72712 | 72896 |
| `MESH.nf` | 84160 | 84121 | 84426 |
| `MESH.area` | 234991.73178021965 | 234885.34557954915 | 235206.98809056956 |

So the correct statement is narrow: **the two oracle versions agree on every graded
geometry cell measured here** (face areas, bboxes, counts, volume, centroid, BRep
validity) and differ only in the mesher's triangle counts on `TDB`. The pole-row
families are graded geometry, so they are inside the part where the versions agree,
and version skew cannot explain them.

Where the port actually diverges is now narrowed but not yet found, and the earlier
notes were partly misleading in that direction:

- `pcurve_full/surface_projector/newton_uv.rs::value_of_uv` **is** a faithful port
  of `ShapeAnalysis_Surface::ValueOfUV`: it forces `IsUClosed`/`IsVClosed` to set
  `myUDelt`/`myVDelt` (`cxx:672`), takes the `du = min(myUDelt, UResolution(preci))`
  window (`cxx:1345-1346`), skips the expansion for offset surfaces, runs the
  Extrema, and then applies the `disSurf > preci` Newton tail (`cxx:1376-1378`,
  `:1390-1401`) and `min(disSurf, DistMinOnIso)`.
- `shhealing/shape_analysis_surface/mod.rs::value_of_uv` is a thin wrapper over
  `geom_api::project_point_on_surface` (whole surface range, no window, no tail),
  but it is only used by `step/read_topology/translate_poly_loop.rs`; it is **not**
  on the pcurve-synthesis path. Do not "fix" it to chase these cells.
- The `Extrema_ExtFlag` split does exist in the port, spelled `ExtremaExtFlag`
  (`gen_ext_ps/engine.rs:700`, `:771`) with the MIN-only and MAX-only gates
  (`Extrema_GenExtPS.cxx:978`, `:1081`), so the missing flag is not the cause
  either.

**RESOLVED 2026-12-03** - the "what is left to pin" paragraph that used to close
this section is answered by "`--ptuv` flag artifact, and the window `ValueOfUV`
really uses" below. The `nb=1` in the probe was an artefact of an assumed
`du = 7.6e-08` plus `preci = 5.08e-2`; at `ValueOfUV`'s real window the OCCT
8.0.1 probe reports `nbext = 3` on Honda `FACE[527]` and `nbext = 2` on `end4`
`FACE[275]`, matching the port in count and in the `u` of every foot. The strict
`dist2Min > dist2` scan is confirmed, and the only residue is which foot has the
smallest residual - decided by a `4e-15` step on a flat locus and therefore
irreducible. Do not run the "dump both grids node by node" step; the port's grid is
`nbU = nbV = 44` and OCCT enumerates the same feet, so the enumerations already
agree.

### Grid, element types and `is_min` are all faithful: the residue is the root solver

Ran the "next concrete step" above as a source audit against
`D:\source\OCCT-src` (`V8_0_1`) instead of another probe round, because every
component it names turned out to be a line-for-line port. Checked pair by pair:

| `cxx` site | port | verdict |
|---|---|---|
| `Extrema_ExtPS::IsoIsDeg` (`Extrema_ExtPS.cxx:32-93`) | `point_surface_extrema.rs:109-152` | same 11-sample walk, same `(U2-U1)/10`, same `PConfusion` abort, same `[TolMin, TolMax]` band, same `GeomAbs_IsoU`/`IsoV` axis mapping |
| `Initialize` `nbU/nbV` (`cxx:237-261`) | `point_surface_extrema.rs:370-396` | 44 / 32, `300` on either degenerate side, same `GeomAbs_Plane` skip |
| `Perform` dispatch (`cxx:269-367`) | `point_surface_extrema.rs:414-...` | same per-type split, same `TreatSolution` loop, same `myExtPExtS`/`myExtPRevS` lazy rebuild |
| `GetGridPoints` / `fillParams` (`cxx:324-454`) | `gen_ext_ps/engine.rs:234-294` | same knot-derived params, same `nbPar < theSample` bail, same `myusample = myUParams->Length()` overwrite |
| `BuildGrid` uniform fallback (`cxx:538-562`) | `engine.rs:588-612` | same `Pas/(n)/100` offset, same `(Pas-U0)/(n-1)` step |
| `ComputeEdgeParameters` (`cxx:460-526`) | `engine.rs:299-345` | same confused-point early return, same `aDiffDist >= aSqrDist01 - aDiffTol` test, same interior ratio |
| face/edge fill (`cxx:563-753`) | `engine.rs:395-546` | same `Extrema_Node` grid, same `Extrema_Face` interior, same `-1.` / `RealLast()` boundary sentinels |
| `Perform` `is_min` classifier (`cxx:978-1079`) | `engine.rs:700-769` | same `Face` short-circuit, same `UIsoEdge`/`VIsoEdge`/`Node` boundary conditions, same down/right/lower-left neighbour compares |
| `FindSolution` (`cxx:933-951`) | `engine.rs:636-661` | same `Tol = (mytolu, mytolv)`, same bounded `math_FunctionSetRoot::Perform` |
| `Extrema_FuncPSNorm` (`Value`/`Values`/`GetStateNumber`) | `gen_ext_ps/func_ps_norm.rs:126-212` | same `F1 = (S-P).Su`, `F2 = (S-P).Sv`, same `PConfusion^2` dedup on `(u,v)` |
| `SearchDirection` (`math_FunctionSetRoot.cxx:439-531`) | `function_set_root/direction.rs:107-177` | same Gauss 1e-9 -> SVD fallback, same `ratio = max|d_i InvLengthMax_i|` cap, same `Dy >= -Eps` -> gradient switch |
| `Bounds` (`cxx:623-705`) | `direction.rs:254-315` | same `monratio` min, same `monratio == 0` -> `IsNewSol = false`, same post-clamp `Delta` refresh |

So `nbU/nbV`, the grid nodes, the element types, the neighbour indices and the
`is_min` accept list are all identical by construction. That kills the "port
enumerates nodes OCCT does not" hypothesis: given the same window the port feeds
the solver the *same* start UVs in the same order. What differs must be, for one of
those starts, the UV the solver lands on - i.e. inside `math_FunctionSetRoot::Perform`
(`math_FunctionSetRoot.cxx:796-1417`, a ~600-line state machine with the
`minimize_direction_2pt`/`3pt` Brent tails) or plain floating-point divergence on
`Su x Sv ~ 0`.

Two readings were recorded here and **both are superseded** - see
"`--ptuv` flag artifact, and the window `ValueOfUV` really uses" below. The
`0.476747922832` figure came from `zz_extps` with an assumed `du = 7.6e-08` and
`preci = 5.08e-2`, neither of which is what `ValueOfUV` uses. At the real window
(`preci = 1.0e-2`, `du = 0`, `dv = 1.326017966e-4`, flag `Min`) both sides
enumerate **three** feet at the same three `u` values
(`1.1363636363721372e-4`, `0.58137684989429173`, `0.99988636363636363`); OCCT
keeps the first because its residual is the smallest, the port keeps the second
because its own residual ordering differs, and foot 3's residual is bit-identical
on both sides. So there is no unexplained `math_FunctionSetRoot` divergence and no
enumeration difference at this corner: the residual of a collapsed row is
evaluation noise at the `1e-13` level and that noise picks the winner. The earlier
`honda527-cache-seed` / `honda527-two-arms` reading (that OCCT's `1/8800` comes
from a `NextValueOfUV` seed the port never plants) is withdrawn - `1/8800` is
OCCT's own `Extrema` foot 1, and it equals the first `u` grid sample exactly.

Closed out: the graded exposure of the whole pole-row family is bounded - every
small and medium rung is `0 STRUCT / 0 REAL` (see the rung table), so it only ever
decides `flex` and `occ` KNIFE cells. The grid, the element types, the `is_min`
accept list, the solver and the surface evaluation are now pinned equal on a
degenerate row, so the next attempt must not re-audit any of them. What remains is
irreducible: a flat objective whose winner is decided by sub-`1e-13` rounding.

### Measured: the winner is decided by the *stored* `GetStateNumber` residual

Re-measured 2026-12-03 on `T0M` `FACE[255]` (OCCT `FACE 467`) with both engines
fed the **same 17-digit input point** - the 3D curve's end
`(14.9993793431169, -120.563233803165, -157.85691167514)`, the last of 45 samples -
and the same window (`preci = 1e-2`, `du = 0`, `dv = VResolution(1e-2) =
3.95106425907548807e-4`, flag `Min`).

Both engines enumerate the same three feet in the same order, `u` identical to the
last bit:

| | foot 1 | foot 2 | foot 3 |
|---|---|---|---|
| `u` (both engines) | `1.1363636363567296e-4` | `0.25586945031712471` | `0.074886363635154593` |
| OCCT stored `SquareDistance` | `2.019483917e-28` | `2.019483917e-28` | `2.019483917e-28` |
| port stored `SquareDistance` | `2.83989925879564250e-29` | `0.0` | `0.0` |

`ShapeAnalysis_Surface.cxx:1359-1371` initialises `dist2Min` from foot 1 and only
replaces it on a **strict** `dist2Min > dist2`. So OCCT's triple tie keeps foot 1
and the port's ordering replaces it with foot 2 - which is exactly the observed
`1/8800` vs `0.2559`, with no enumeration, grid or `is_min` difference anywhere.

That also corrects the wording of the section above: OCCT does not keep the first
foot "because its residual is the smallest", it keeps it because all three
residuals are **equal**. The stored value is
`|myPs - P|^2` from `Extrema_FuncPSNorm::GetStateNumber`
(`Extrema_FuncPSNorm.cxx:139-165`), where `myPs` is the surface value at the last
UV the solver *visited*, not at the converged UV. OCCT's `2.019483917e-28` is
`(2^-46)^2` exactly: `2^-46 = 1.4210854715202004e-14` is one ulp of `-120.5632`,
and the collapsed row evaluates `y = -120.56323380316499` against the input's
`-120.563233803165`, i.e. the same `1 ulp` for every `u` on the row - so the three
feet *must* tie there. The port's feet land on three different last-visited UVs
whose surface values reproduce `P` exactly (`d = 0.0`), which breaks the tie that
OCCT sees.

So the remaining question is no longer the enumeration, the `is_min` list or the
selection rule, and not "sub-`1e-13` noise" either: it is why the port's
`math_FunctionSetRoot` terminates with a *different last-visited UV* per start.
The surface evaluation on the row itself agrees (both produce
`y = -120.56323380316499`); only the point saved by the final `Value`/`Values` call
differs. That is the single remaining branch to port-match.

Also measured, inert here: the port reports `nb_u = 44, nb_v = 44,
iso_deg = (false, false)` while OCCT's `Extrema_ExtPS::Initialize` takes the
`IsoIsDeg` `300` arm on the v side (`Extrema_ExtPS.cxx:237-259`). The 44-vs-300
sample difference does not change the foot list on this face, so it is recorded as
an unverified deviation, not as a cause.

### Root cause found: the port has no `BSplSLib_Cache` in the evaluator Extrema uses
The same-UV comparison above leaves one candidate, and the measurement settles it:
OCCT's `Extrema_ExtPS` does **not** evaluate a B-spline through `BSplSLib::D0/D1/D2`
directly. It goes through `GeomAdaptor_Surface::EvalD0/EvalD1/EvalD2`
(`GeomAdaptor_Surface.cxx:1026`, `:1122`, `:1266`), and those dispatch a B-spline
without an `EvalRepresentation` to `BSplSLib_Cache`:

| arm | dispatch |
|---|---|
| `EvalD0` | `case GeomAbs_BSplineSurface` (`cxx:1062-1073`): `hasEvalRep` -> `mySurface->EvalD0` (`cxx:1065`), else `aCache->D0(U, V, P)` (`cxx:1072`) |
| `EvalD1` | `cxx:1186-1204`: `LocalD1` (`cxx:1195`) only when `(USide || VSide) && IfUVBound`, else `aBSplData.Cache->D1` (`cxx:1203`) |
| `EvalD2` | `cxx:1361-1391`: `LocalD2` (`cxx:1370`) under the same side condition, else `aBSplData.Cache->D2` (`cxx:1389`) |

`BSplSLib_Cache` is a different arithmetic: it precomputes the value and the
derivative poles at a cache origin and blends a *local* B-spline on a shifted knot
window (`BSplSLib_Cache::D0Local/D1Local/D2Local`), extrapolating inside the window.
So it and `BSplSLib::D0` agree mathematically and differ in the last ulps - which
is invisible everywhere except on a collapsed row, where it is the whole answer.

Measured on `T0M` `FACE 467` at the face's own window, printing both OCCT paths
from `zz_extps801` (the `rawEvalD0` column is `Geom_BSplineSurface::EvalD0`, i.e.
raw `BSplSLib::D0`; `d0` is `GeomAdaptor_Surface::D2`, i.e. the cache):

| uv | adaptor `D2` (cache) | raw `EvalD0` | port `d0` |
|---|---|---|---|
| `(0.25586945031712471, -0.00240891583846039)` | `(14.999379343116898, -120.56323380316499, -157.85691167514003)` | `(14.999379343116894, -120.56323380316501, -157.85691167514)` | `(14.99937934311689958, -120.56323380316500504, -157.85691167514008271)` |
| `(0.07488636363515459, -0.00240891583845848)` | `(...116901, -120.56323380316501, -157.85691167514)` | `(...1169, -120.56323380316501, -157.85691167514)` | `(...11689958, -120.56323380316500504, -157.85691167513999744)` |
| `(0.5, -0.0024089158384594371)` | `(...1169, -120.56323380316499, -157.85691167514)` | `(...116901, -120.56323380316501, -157.85691167514003)` | - |

The pole itself is `(14.99937934311689958, -120.56323380316500504,
-157.85691167513999744)` and the two OCCT paths already disagree by up to 3 ulp on
it, so no single "right" answer exists at the pole - the tie the pole row produces
is decided by which arithmetic ran.

Read the columns carefully, because two of them are not the same call: `adaptor D2`
is `GeomAdaptor_Surface::D2` (the cache) while `port d0` is the port's `D0`. Only
`raw EvalD0` and `port d0` are the same call. The `D0`-vs-`D2` comparison above is
what originally produced the "`x` differs by ~3 ulp" reading; re-measured with the
port printing its own `D0`/`D1`/`D2` point (`PTUV UVATD*`, see the correction
below) the cache arm returns the same point for all three orders, so the proper
`cache-vs-cache` comparison is the one in that correction, not this table. The port's `Surface::d0/d1/d2` - the one
evaluator behind `Extrema`, `SurfaceNewton` and `getLine` - is the raw `BSplSLib`
form, i.e. the wrong one of the two.

Where the port does have the cache: `occt-gp/src/bspl/surface_cache.rs` exists and
is wired into `geom_bnd_lib/surface3d.rs:348-403` only (the bbox grid). It is not
reachable from the surface evaluator, so `BSplSLib_Cache` never runs under
`Extrema`/`Newton`/`getLine`. `geom_bnd_lib/surface3d.rs:250-254` already records
that reproducing the cache branch is what keeps the bbox aligned, which is the same
lesson one layer up.

This supersedes the "irreducible sub-`1e-13` rounding" conclusion in the section
above: the rounding is not irreducible, the port is evaluating on a path OCCT does
not use.

Three follow-ups it names, two done below:

1. Add the `GeomAdaptor_Surface::EvalD0/D1/D2` BSpline dispatch (cache arm plus the
   `(USide || VSide) && IfUVBound` -> `LocalD0/D1/D2` exception) to whatever stands
   in for the adaptor on the projection path. Note `myTolU`/`myTolV` are `0.` for a
   bare `Load(theSurf)` (`GeomAdaptor_Surface.hxx:148-159`, `cxx:402-411`), so the
   side snap only fires on an exact bound match - not the cause here, but it is part
   of the same dispatch. **Done**: `occt-geom/src/geom_adaptor_surface.rs`, wired
   into `Extrema_FuncPSNorm` (`set_adaptor`) and `SurfaceNewton`.
2. The port's raw evaluation still does not match OCCT's raw `EvalD0` bit for bit
   (`x` differs by ~3 ulp in the table above) even though the poles, knots, degrees
   and weights were verified identical at 17 digits for this face. That is a
   separate `PrepareEval`/`BSplCLib::Eval` ordering question and is **not** explained
   by the cache. Still open.



### The adaptor dispatch is wired but moves no cell: the port has one polynomial evaluator, OCCT has two

Implemented (`2a3b8265`): `GeomAdaptorSurface` with the `BSplSLib_Cache` arm
(`value`/`d1`/`d2`), `SurfaceCache::EvaluatePolynomials` + `D1Local`/`D2Local`
(~236 lines), and the wiring into `Extrema_FuncPSNorm` and `SurfaceNewton`.

Measured effect on the graded cells: **none**. `T0M.port.read.txt` and
`TDB.port.read.txt` are byte-identical across three builds - HEAD, HEAD + the whole
change, HEAD + the change with the `SurfaceNewton` wiring reverted - and `l0` (5),
`l1` (4), `l2` (6), `iges` (2), `brep` (12) and `occ` (8) `read` all reproduce
their baselines. So `T0M FACE[255]` keeps its `2.019483917e-28`-vs-`2.05103835357e-28`
residual tie.

The reason is a structural one and it bounds what this family can ever be closed by:
**the difference the table above measures lives *between two OCCT implementations*,
not between OCCT and the port.** `Geom_BSplineSurface::EvalD0` (raw `BSplCLib::Eval`)
and `BSplSLib_Cache::D0Local` (the cached local window) are two separate arithmetic
paths in OCCT, which is why OCCT's own two columns differ by ulps.

**Correction (measured, supersedes the "single evaluator" claim that stood here):**
the port does now have two disagreeing implementations, and they disagree by the same
kind of margin OCCT's do. `record_dump --ptuv` prints the adaptor `D0`/`D1`/`D2` point
and the raw `Geom_Surface::d0` point side by side (`PTUV UVAT` / `UVATD1` / `UVATD2` /
`UVATRAW`). On the strip patch
`bbox = (8.81382721492671983, -120.563233903164999, -158.286689243999007)
.. (14.9993794431168990, -117.806816265149010, -155.698624738272002)`:

| uv | adaptor `D0` = `D1` = `D2` | raw `d0` | delta |
|---|---|---|---|
| `(0.25586945031712471, -0.00240891583846039)` | `(8.87698739696360839, -118.00418906527681884, -157.63119337981217427)` | `(8.87698739696360484, -118.00418906527684726, -157.63119337981220269)` | `+3.5e-15 / -2.8e-14 / +2.8e-14` (`~1.6 / 4.0 / 3.0` ulp) |
| `(0.07488636363515459, -0.00240891583845848)` | `(8.92817828293655325, -117.91722441354556850, -158.09869717590751748)` | `(8.92817828293655147, -117.91722441354555428, -158.09869717590746063)` | `+1.8e-15 / -1.4e-14 / -5.7e-14` |
| `(0.5, -0.00240891583845944)` | `(8.83462115152981653, -118.03628663560284906, -156.98840656134558458)` | `(8.83462115152981653, -118.03628663560289169, -156.98840656134555616)` | `0 / -4.3e-14 / +2.8e-14` (`x` bit-identical) |

Two facts follow. (a) Within the cache arm `D0`, `D1` and `D2` return the **same**
point bit for bit at every tested UV, so the derivative-scaling factors do not perturb
the value. (b) The cache arm and the raw arm already differ by up to ~4 ulp, i.e. the
port reproduces OCCT's *two-arithmetic* structure quantitatively, not just in dispatch.

Consequence for the `pole-row-u-tie` family: the family therefore cannot be an
artifact of the port "having only one evaluator" - it has two, they disagree by the
same ulps OCCT's two do, and the graded cells still do not move (the record files are
byte-identical across the builds listed above). That is the strongest form the
irreducible-tie conclusion can take: matching OCCT's arithmetic structure to within
ulps does not reproduce the tie outcome, because the outcome is decided by a
comparison of two residuals that differ by less than one ulp of the coordinates.

Follow-up 2 is now done and it is **not** the cause either. `BSplSLib` uses two
different primitives depending on the requested order, and the port had them mixed:

| OCCT | primitive sequence |
|---|---|
| `D0` -> `HomogeneousD0` (`BSplSLib.cxx:737-779`, `:781-851`) | two de Boor `BSplCLib::Eval` calls, **never** `Bohm` (`cxx:840-842` rational, `:852-854` non-rational) |
| `D1` (`cxx:1032-1034`) | `Bohm(u1, d1, 1)`, `Bohm(u2, d2, 1)`, then `Eval(u2, d2)` for the last row |
| `D2` (`cxx:1122-1127`) | `Bohm(u1, d1, 2)`, `Bohm(u2, d2, 2)`, `Bohm(u2, d2, 1)`, then `Eval(u2, d2)` |

So the second-direction reduction uses a **decreasing** order per row: row `k` goes
through `Bohm(u2, d2, n1-k)` and the last row through `Eval`. `surface_dn` ran
`Bohm(u2, d2, n2)` on *every* row, which is a different arithmetic sequence for
every row after the first. Fixed to the decreasing order.

Two measurements bound this:

* The `D0` arm was already faithful: `surface_d0::homogeneous_d0`
  (`bspl/surface_d0.rs:33-34`) is exactly the two-`Eval` sequence, so there was no
  `D0` defect to fix. A first attempt that added a `D0` branch to `surface_dn` was
  dead code (the `d0` accessor reaches `surface_d0`, not `surface_dn`) and was
  reverted.
* The `D1`/`D2` fix is a measured no-op on the graded cells: `occ` `read`
  reproduces `T0M`'s four `REAL` pair values to the last digit, because `Extrema`
  reaches `D2` through `GeomAdaptor_Surface::EvalD2` -> `BSplSLib_Cache::D2Local`,
  never through this raw path.

That pins the remaining difference to the **cache** layer rather than the raw
evaluator: `BSplSLib_Cache::D0Local/D1Local/D2Local` (`BSplSLib_Cache.cxx:309-345`
and on) over `BSplSLib::BuildCache` (`cxx:259-297` -> `BSplSLib::BuildCache`). The
primitives under it are already verified equal -
`PLib::NoDerivativeEvalPolynomial` (`PLib.cxx:1030-1048` with
`eval_poly0_runtime` `:815-835`) stores the highest coefficient group at offset
`DegreeDimension` and steps with stride `Dimension`, which is exactly
`no_derivative_eval_polynomial` (`bspl/coefs.rs:144-162`), and
`aCacheCols = aDimension*(aMinDegree+1)` matches the port's
`cache_cols = pw_col*(min_degree+1)`. So the next and last place to look is the
pole array `BuildCache` produces, not the evaluator.

### The cache layer is now audited end to end and is faithful - the tie is therefore a double-precision limit

Followed that last pointer and closed the audit. Every layer under the cache was
read line by line against `D:\source\OCCT-src` `V8_0_1` and each one matches:

| layer | `cxx` | port | verdict |
|---|---|---|---|
| `BSplCLib::Bohm` generic arm | `BSplCLib.cxx:1197-1551` (`:1481-1548`) | `bspl/bohm.rs:10-86` | identical: `DDmi = (Degree<<1)+1`, `min = min(N, Degree)`, `Degm1 = Degree-1`, `Dim2 = Dimension<<1`, `coef = 0` on an equal knot pair, the U-dependent second phase, and the `coef = Degree; coef *= Dmi` tail |
| `BSplCLib::Eval` | `cxx:865-1006` | `bspl/bohm.rs::eval:88-113` | identical `step`/`dms`/`dpi`/`sti` walk, same `X*(p[k]) + Y*(p[k+Dimension])` form |
| `BSplSLib::BuildCache` | `BSplSLib.cxx:2389-2549` | `bspl/build_cache.rs:118-214` | identical: `Index = jj*d2p1 + ii`, the **transpose** into `CachePoles(ii+1, jj+1)`, `factor[0] *= max_deg_domain/(ii+1)` outer and `factor[1] *= min_deg_domain/(jj+1)` inner, and the `flag_u_or_v` swap of the two domains |
| cache array shape | `BSplSLib_Cache.cxx:240-247`: `Array2<double>(1, aMaxDegree+1, 1, aPWColNumber*(aMinDegree+1))` | `cache_rows = max_degree+1`, `cache_cols = pw_col*(min_degree+1)` | identical, and `D0Local`'s `aCacheCols = RowLength()` is the port's `cache_cols` |
| `BSplCLib_CacheParams` | `BSplCLib_CacheParams.hxx:43-116` | `bspl/cache_params.rs:32-110` | identical: `FirstParameter = flat(Lower+Degree)`, `LastParameter = flat(Upper-Degree)`, `SpanIndexMin = Lower+Degree`, `SpanIndexMax = Upper-Degree-1`, the `trunc` period normalization, the `Epsilon(min(|Last|,|new|))` next-knot guard, `SpanStart = flat(SpanIndex)`, `SpanLength = flat(SpanIndex+1)-SpanStart` |
| `toLocalParamsD0` vs `toLocalParams` | `BSplSLib_Cache.cxx:45-61` **divides** by the half-span; `:65-88` multiplies by the inverse | `surface_cache.rs::to_local_params_d0` divides, `::to_local_params` multiplies | identical, and the split matters: OCCT itself uses two different roundings for `D0` and `D1`/`D2` |
| `PLib::NoDerivativeEvalPolynomial` | `PLib.cxx:1030-1048`, `eval_poly0_runtime:815-835` | `bspl/coefs.rs:144-162` | identical: highest group at `+DegreeDimension`, stride `Dimension`, `res = res*par + coeff` |

With the `D1`/`D2` order fix above this makes the whole `BSplSLib` / `BSplSLib_Cache`
chain faithful, and the measured consequence is that **no graded cell moves**. That
restores, now on far stronger evidence than the earlier assertion, the conclusion
that the `T0M` / Honda / `end4` pole-row family is a last-bit tie and not a missing
branch: the port evaluates through the same arithmetic OCCT does, and the cells
still differ because the decision turns on distances whose difference is below one
ulp of the coordinates involved.

Recorded so this is not re-walked: the layers above are now closed on measurement,
so a future note claiming "the cache/the pole array/the local parameters explain the
pole-row family" must not be written without a new measurement that contradicts the
table. The only part of OCCT's evaluator still known to differ is follow-up 2's
`~3 ulp` in the raw path, and that path is not the one Extrema uses.

### `occ` write-mode audit 2026-12-04: the four `T0M` strips are ONE family in four modes, always OCCT +/- one contour sliver

The rung table used to claim `occ` is `0 REAL` outside `read`. Measured, that is
wrong: a full `-Set occ -Modes rt-step,x-step,rt-brep,x-brep,rt-iges,x-iges` run
(48 records, 4 534 s) reports **3 `REAL` records**, all `T0M`, plus the two
known `acs10` `STRUCT`s:

```text
REAL    T0M  rt-step   FACE[44] [46] [47] [52] area, FACE[65] bbox
REAL    T0M  rt-brep   FACE[44] [46] [47] [53] area
REAL    T0M  rt-iges   FACE[44] [45] [46] [52] area
records: 48  structural: 2  real: 3  knife-only: 2  threshold-only: 31  tiny-only: 1
```

`x-step` / `x-brep` / `x-iges` are `0 REAL` on all eight models, so the whole
residual is again reader-side evaluation of the source shape, not the writer.

The pairs (`.target-gate/record/T0M.<mode>.diff.txt`):

| mode | faces | OCCT | port | delta |
|---|---|---|---|---|
| `read` | `[44]` | `0.32084009257000023` | `0.32119232312100499` | `+3.5223e-4` |
| `read` | `[46]` | `0.3208422766881166` | `0.32049055969550966` | `-3.5172e-4` |
| `read` | `[47]` | `0.32084227668818588` | `0.32119312913762849` | `+3.5085e-4` |
| `read` | `[53]` | `0.32084657102619402` | `0.32049652664702066` | `-3.5004e-4` |
| `rt-brep` | `[44] [46] [47] [53]` | `0.32084009257000018` / `0.32084227668811671` / `0.32084227668818582` / `0.32084657102619402` | `0.32119232312100504` / `0.32049055969550971` / `0.32119312913762843` / `0.32049652664702072` | same four, to `1e-14` |
| `rt-step` | `[44] [46] [47] [52]` | `0.32084009254` / `0.32084227672` / `0.32084227673` / `0.32084657103` | `0.32119232309` / `0.32119312917` / `0.32049055973` / `0.32049652665` | same four values, `[46]`/`[47]` **swapped** |
| `rt-iges` | `[44] [45] [46] [52]` | `0.32084080713` / `0.32084155904` / `0.32084155911` / `0.32084585317` | `0.32119232322` / `0.32119312918` / `0.32049055646` / `0.32049652313` | again `+/-3.5e-4` |

Three facts follow, and they are stronger than the earlier single-face note:

* The four OCCT areas are **tight** (`0.3208401..0.3208466`, spread `6.5e-6`)
  while the port's are spread over `7.0e-4`, i.e. `107x` wider. So the port is not
  adding a random perturbation: each face lands at `OCCT +/- 3.5e-4`, and the two
  halves of the family take opposite signs.
* `(port_high + port_low)/2 = 0.3208415` against OCCT's `0.3208401`, so the port's
  two candidate values straddle OCCT's symmetrically. The `3.5e-4` is exactly one
  boundary-contour sliver, the same term already measured on `FACE[255]` as the
  `BRepGProp_Sinert` contribution between `u = 0` and `u = 1/8800`.
* `rt-step` reproduces the **same four numbers** as `read` but assigns the
  high/low pair to `[46]`/`[47]` in the opposite order, and `rt-iges` does the same
  on `[45]`/`[46]`. Which twin gets which sign therefore depends on the file's
  face order, not on the face's own geometry - the signature of a tie between two
  feet that differ only by which end of the degenerate row the projection lands on.

So the family statement is: **each of these strips is off by exactly one grid step
of boundary contour, with the sign decided by a last-bit tie**, and the same four
physical faces show it in `read`, `rt-step`, `rt-brep` and `rt-iges`. That is the
`pole-row-u-tie` / `uv-clamp-equality` mechanism already registered, reported here
with its full mode set rather than registered, because the per-mode face indices
and the `rt-iges` `[45]`/`[46]` pairing are new pairs (`FACE[52]`, `FACE[65]`
bbox) that have not been individually measured.

#### Superseding re-run (2026-12-04, HEAD `ab53e1ae`, `release`, all seven modes)

The 48-record numbers above must not be quoted any more. Re-running the same rung
with `read` included, on a fresh `release` build of `ab53e1ae` (1 137 s):

```text
records: 56  structural: 2  real: 9  knife-only: 0  threshold-only: 33  tiny-only: 2
```

`x-brep` and `x-iges` are still `0 REAL` on all eight models, but **`x-step` is no
longer clean**: `T0M x-step` carries `FACE[148] bbox`. The write-mode `REAL` set is
now:

| mode | `T0M` | `TDB` |
|---|---|---|
| `read` | 10 bbox + 4 area | 2 bbox |
| `rt-step` | 8 bbox (`18 60 65 76 114 148 247 1317`) + 6 area (`44 46 47 52 121 218`) | 1 bbox + 2 area (`278` `313`) |
| `x-step` | 1 bbox (`148`) | - |
| `rt-brep` | 10 bbox + 4 area, i.e. the `read` set | 2 bbox |
| `rt-iges` | 3 bbox (`18 148 247`) + 4 area, `[64]` KNIFE | 1 bbox |

`rt-brep` now reproducing the `read` set exactly is the expected shape for an
ASCII-BREP round trip (the format carries pcurves verbatim), and it is what the
Honda `rt-brep` record has always shown. The extra `bbox` cells in `rt-step` /
`x-step` are the twelve-cell `BndLib` window family above: each one is the same
`1e-13` straddle flip, and commits between the two runs that touch projection
arithmetic (`a3330d83` Bohm derivative order, `05e290aa` SVD, `4c52112b` world/local
sites) re-decide those last bits. That is why the matrix moves without a code path
being added or lost - and why `TDB rt-step` now shows `[278]`/`[313]` area on top of
the area tie. Two `STRUCT` records remain and they are both the `acs10` IGES
pair (OCCT's own non-idempotency), so nothing structural regressed.

### Solver stack fully audited: `SearchDirection`, `Bounds`, `Perform` and `math_FunctionRoot` are faithful
Finished the audit of what the table above left open, against `D:\source\OCCT-src`
`V8_0_1`:

| `cxx` site | port | verdict |
|---|---|---|
| `SearchDirection` (`:439-531`) | `direction.rs:109-176` | identical, incl. `Eps = 1e-32`, `math_Gauss(DF,1e-9)` -> `math_SVD(DF).Solve(-FF, Dir)` with the default `Eps = 1e-6`, `Ninc > Neq` -> SVD, `Ninc < Neq` -> `math_GaussLeastSquare(DF)` with `MinPivot = 1e-20`, `ratio` cap, `Dy >= -Eps` -> gradient, `Dy = -GH.Norm2()` |
| constrained `SearchDirection` (`:534-620`) | `direction.rs:182-251` | identical, incl. the by-value `ChangeDirection` that makes the `Cons == 0` recursion's switch non-propagating (`:564`) and the `!ChangeDirection` reconstruction test reading the caller's own parameter (`:604`) |
| `Bounds` (`:623-705`) | `direction.rs:257-317` | identical, `monratio` only reduced when `-Delta(i) > Tol(i)` / `Delta(i) > Tol(i)`, `monratio == 0` -> `IsNewSol = false` + `Sol = SolSave` + `Delta.Init(0)`, then the per-component re-clamp that refreshes `Delta` |
| `Perform` (`:889-1417`) | `perform.rs:122-741` | identical loop: `Ambda`/`Ambda2` update, the `theStopOnDivergent` early returns, `Sort || F2/PreviousMinimum > Progres` gate, the standard descent, the bordered descent with its `Stop = (Dy >= 0) || (DescenteIter >= 10)`, `DHSave = GH` placement, all six `F.Value(Sol, FF)` before `GetStateNumber`, the `Save(Kount)` history and the `0.95 * Save(Kount-5)` / `0.9 * Oldgr` switches |
| `MyDirFunction` (`:70-195`) | `direction.rs:11-95` | identical, incl. the `<= -1e100 || >= 1e100` rejects and `GH.TMultiply(DF, FF)` |
| `math_FunctionRoot` (`:73-136`) | `function_root.rs:26-131` | identical, incl. `F.GetStateNumber()` *before* reading `Sol.Root()`, and the 1x1 `math_MyFunctionSetWithDerivatives` adapter writing `Fs(1)`/`D(1,1)` by reference |

Three cxx statements are dead assignments and the port documents each instead of
"fixing" them: `Ambda2 = 0.5*Ambda/DH.Norm()` at `:1131` is overwritten by
`:1168` before any read; `Sort = Bounds(...)` at `:997` is overwritten at `:1006`;
`DescenteIter++` at `:1169` is never read before `:1055` resets it.


The remaining pieces of the same chain, all faithful:

`minimize_direction_3pt` / `minimize_direction_2pt`
(`function_set_root/minimize.rs:13-200`) are faithful to
`math_FunctionSetRoot.cxx:198-436` term by term, including the documented
`MyDirFunction::Value` failure (OCCT reads an indeterminate `fsol` at `:360`;
the port models it as `None`). `math_BrentMinimum`
(`brent_minimum.rs`) is faithful to `math_BrentMinimum.cxx:80-205` plus
`IsSolutionReached` (`.lxx:19-23`), `CGOLD = 0.3819660` included.
`math_Gauss` (`linear.rs:20-93`), `math_GaussLeastSquare` (`:182-219`) and
`math_SVD::Solve`/`SVD_Solve` (`linear.rs:144-180`) match `math_Gauss.cxx:23-56`,
`math_GaussLeastSquare.cxx:28-49` and `math_Recipes.cxx:712-748` exactly.

`SVD_Decompose` (`math_Recipes.cxx:391-710`) did **not**: five deviations, all
now fixed to the `.cxx` form.

| `cxx` site | was | now |
|---|---|---|
| `h = f * g - s` (`:428`) | `f * g - g * g` | `f * g - s_acc` |
| `h = f * g - s` (`:476`) | `f * g - f * f` (wrong term entirely) | `f * g - s_acc` |
| `PYTHAG` (`:622`, `:660`, `:671`, `:686`) | `(a*a + b*b).sqrt()` | OCCT's scaled `PYTHAG` (`math_Recipes.cxx:31-45`) |
| descent `for (l = k; l >= 1; l--)` (`:601`) | `while l >= 2`, `flag` left `true` at `l == 1` | `flag = false` at `l < 2`, which is what `fabs(rv1(1)) + anorm == anorm` always decides (`rv1(1)` is `scale * g` with `g == 0.` at `:405`) |
| rotation `a(j, nm)` (`:629`) | `nm = i - 1` recomputed inside the sweep | `nm = l - 1`, the value the descent loop left behind (`:602`) |

For the 2x2 system `Extrema_GenExtPS` actually builds, the two `h` sites were
already numerically equal (`n == 2` means each `s` sum has one term, so
`s == f * f`), the `l == 1` entry was harmless (`fs = sv * rv1(1) == 0`
breaks before any rotation) and the rotation's `nm` coincided (`l == k` on the
only reachable sweep), so the live deviation is `PYTHAG`, which `SVD_Decompose`
calls three times per diagonalization sweep. The other three are fixed anyway so
the routine is faithful for the general non-2x2 callers.

Verified after the fix: `cargo check` clean on `occt-math` and `occt-topo`;
`occt-math` tests `210 passed`; `l0` read `5 OK / 0 STRUCT / 0 REAL`; `occ` read
unchanged at `0 STRUCT / 0 REAL` with the parked `T0M`/`TDB` KNIFE families; and
the Honda `read` record is byte-identical to the pre-fix record (the only
differing line is the `INPUT` path), so the correction is graded-neutral.

`occt-topo --lib` after the fix: `966 passed, 6 failed`. The six
(`bopds::tests::common_block_updates_and_pool_grows`,
`bopds::tests::release_pave_blocks_keeps_common_block_members` and four
`pave_blocks::tests::make_blocks_full_*`) fail identically with `svd.rs` stashed,
so they belong to the uncommitted `pave_blocks`/`bopds` work in the tree and not
to this change. Recorded so a later full-suite run is not misread.

Ungraded gap recorded, not fixed: `SVD::new` (`svd.rs:19`) does not pad `U` to
`max(RowNumber, ColNumber)` rows the way the `math_SVD` constructor does
(`math_SVD.cxx:29-39`), so a non-square input would decompose differently. Every
current caller is square (`svd_padded` pads itself, and the eight
`blend`/`brep_blend` sections pass a 4x4 `gradsol`/`dedx`), so the branch is
unreachable today.

Two earlier readings of the pole-row `nbext` / `ValueOfUV` question in this
document contradicted each other (one said "both sides keep the same three feet",
the other said "OCCT keeps one, the port keeps another"). Both were produced by
the same diagnostic tool with two different mistakes in its arguments; they are
reconciled below.

#### `--ptuv` flag artifact, and the window `ValueOfUV` really uses

Two separate mistakes were made in this cell and both are now measured out of the
way.

**(1) The flag.** `Extrema_ExtPS`'s own default is `Extrema_ExtFlag_MINMAX`
(`Extrema_ExtPS.hxx:60`, `:79`), and `--ptuv` used to call
`occt_geom::extrema_surf::ExtPs::with_window`, which keeps that default. But
`ShapeAnalysis_Surface::ValueOfUV` sets `myExtPS.SetFlag(Extrema_ExtFlag_MIN)`
before its first `Initialize` (`ShapeAnalysis_Surface.cxx:1350`), and the
production projection path
(`numeric_extrema.rs::point_surface_extrema_box_reuse`, `:410-415`) already does
the same. So `--ptuv` was running the **maximum** pass that `ValueOfUV` never
runs. On a collapsed row every grid node sits at the same distance from the
target corner, so the `cxx:1081-1111` neighbourhood test
(`p1..p8 .sqr_distance() <= dist`) holds at every node and the maximum pass
reports a foot per node - that is where the retired
`(0, 0.55819928327097723)` foot in the `end4` "three feet" reading came from, and
where the retired `sol[2] uv=(0.62468448025949086, …)` came from on Honda. Note
that `(0, 1.0)` is *not* an artefact on `end4`: OCCT's own `nbext = 2` list
contains `(0, 1.0)` at `sqdist = 0`, which is why `ValueOfUV` picks it there.
`--ptuv` now mirrors `cxx:1350` (`ExtPs::new()`, `set_flag(Min)`, `initialize`,
`perform`).

**(2) The window.** This one mattered more, and the first correction above
still got it wrong. `ValueOfUV` expands the bounds by
`du = min(myUDelt, UResolution(preci))` / `dv = min(myVDelt, VResolution(preci))`
(`cxx:1340-1352`) and the **`preci` it uses is the face's own**
(`FixShape.Tolerance3d`, `1.0e-2` on Honda), not the `5.08e-2` that was being
passed to `--ptuv`. The window is not cosmetic: `Extrema_ExtPS::Initialize`
decides `bUIsoIsDeg` / `bVIsoIsDeg` by evaluating
`IsoIsDeg(theS, myuinf, …)` at the **window** endpoints (`cxx:246-249`), so
`du = dv = 0` evaluates the degeneracy test exactly on the collapsed row and
reports `nbU = 300`, while the real window lands just outside it and reports
`nbU = 44`. The two runs are therefore different grids, not the same grid with a
different flag.

Measured on Honda `FACE[527]` (OCCT face `5064`, area `0.369245284267`), corner
point `(-197.23772769575197, -58.7091891172497, -49.192525948)`, `preci = 1.0e-2`
(`du = 0`, `dv = 1.326017966e-4`, the values `ZZ_VOU` itself prints), flag `Min`
on both sides. The port reports `nbU = nbV = 44`; OCCT's probe prints the feet but
not its own `myusample`/`myvsample`, so the grid size on its side is inferred
rather than read - the inference is strong, because OCCT enumerates exactly the
same three `u` (`1.1363636363721372e-4`, `0.58137684989429173`,
`0.99988636363636363`), i.e. the three `is_min` accepts of the same grid.
The per-foot `v` and residual pairs are the table in "The two sides
enumerate the same three feet; only `v` and the stored residual differ" above;
foot 3's residual is bit-identical (`8.53231955087046369e-27`), so the solver and
the surface evaluation are aligned and only the residual *ordering* moves.

**(3) Everything the two engines configure is now equal.** With the window and
flag corrected, the remaining candidate causes were checked one by one and all
match: tolerance `Tol = Precision::PConfusion()`
(`ShapeAnalysis_Surface.cxx:1349`, passed to `Initialize` as both `theTolU` and
`theTolV`; the port passes `occt_core::precision::PCONFUSION` to the same two
slots); grid `nbU = nbV = 44` (port; OCCT inferred from the identical foot list);
`is_min` accept list; and the solver construction
`MathFunctionSetRoot::new(&f, &tol, 100)` +
`perform_with_bounds(&mut f, &uv, &uv_inf, &uv_sup, false)`
(`gen_ext_ps/engine.rs:657-658`) against
`math_FunctionSetRoot S(myF, Tol); S.Perform(myF, UV, UVinf, UVsup)`
(`Extrema_GenExtPS.cxx:948-949`, default `NbIterations = 100`, default
`StopOnDivergent = false`). So no configuration knob is left to differ.

**(4) What does differ is the size and sign of the step off the row.** The
`v = vmax` row is not exactly on the target point: the feet that sit on it report
`|S - P|² = 8.53231955087046369e-27` (`d = 9.23705556488130242e-14`), a value
three of the six feet reproduce bit for bit (OCCT foot 3, port feet 2 and 3). The
minimum is a hair off the row, inside the `dv` expansion, and each Newton run
climbs a different distance up that shallow slope - foot 3 on the port even lands
on the other side of the row:

| foot | OCCT `v` | `d²` OCCT | port `v` | `d²` port |
|---|---|---|---|---|
| 1 | `0.00027862086290933615` | `5.705e-27` | `0.00027862086291006` | `9.744e-27` |
| 2 | `0.00027862086290774947` | `8.078e-27` | `0.00027862086290804` | `8.532e-27` |
| 3 | `0.0002786208629064687` | `8.532e-27` | `0.00027862086290494` | `8.532e-27` |

OCCT's three residuals are strictly ascending (`5.705 < 8.078 < 8.532`), so its
strict `dist2Min > dist2` scan keeps foot 1 at the smallest possible residual; the
port's foot 1 overshoots the optimum and reports `9.744e-27`, worse than the row
itself, so the same scan keeps foot 2. Every `v` in the table is within `4e-15`
absolute (`1.4e-11` relative) of `vmax` - four orders of magnitude below the
`1e-7` convergence tolerance, and inside the `dv` expansion - and the whole
residual spread it produces is `4e-27`, the square of the `~1e-13` row offset.
Reproducing this would require
identical floating-point ordering inside `math_FunctionSetRoot`'s iteration, not a
corrected branch. **This family is irreducible by construction**, and the same
argument covers `end4` `FACE[275]`/`[276]`, Honda `FACE[2010]` and `FACE[2250]`.

Consequences for the ledger:

- The `0.476747922832` figure (and the `nb=1` beside it) came from `zz_extps` with
  an assumed `du = 7.60075e-08` and `preci = 5.08e-2`. Neither is what `ValueOfUV`
  uses; it must not be quoted as OCCT's answer.
- The `0.58137684989429173` answer is a genuine `ValueOfUV` answer and it **is**
  an `Extrema_ExtPS` foot (foot 2). The earlier `honda527-cache-seed` /
  `honda527-two-arms` conclusion - that OCCT's `1/8800` comes from
  `NextValueOfUV` carrying a seed along the row and that the port never seeds it
  - is superseded: OCCT's `ValueOfUV` returns `1/8800` from its own `Extrema`
  foot 1, no cache involved. Note `1/8800` is exactly the first `u` grid sample
  (`umin + pas_u/100/2` with `usample = 44`, `[0, 1]`), i.e. the solver never
  moves off its start along the flat direction.
- `Extrema_GenExtPS` enumeration, `ComputeEdgeParameters`, the boundary fill
  indices, the `is_min` classifier, the grid sample counts, the `PConfusion`
  tolerance and the `math_FunctionSetRoot` construction are all confirmed faithful
  on a degenerate row. Do not re-open them for the pole-row family.
- The pole-row / collapsed-row **area** family (`Honda` `FACE[527]`, `[2010]`,
  `[2250]`, `end4` `FACE[275]`/`[276]`, `T0M`/`TDB` pole rows) is now pinned as
  **irreducible**: every configured input matches, and the residual cell is decided
  by a `~4e-15` step along a flat locus whose residual spread is `4e-27`. It must
  not be re-attacked by changing the extrema engine, the projector, `getLine` or
  the pcurve fit; the only lever left would be bit-copying OCCT's Newton ordering.
- Any "port enumerates N feet" number produced with `--ptuv` before this fix used
  the `MINMAX` default and over-counts on a collapsed row; any number produced
  with a `preci` other than the face's own used a different grid. Both mistakes
  are retired here.

Retired extra foot, kept only so the number is not reused: with the `MINMAX`
default `--ptuv` also reported `sol[2] uv=(0.62468448025949086, …)` at
`d = 9.23705556488130242e-14`; its accept site was `max-grad` at cell `(23,1)`,
i.e. it existed only in the maximum pass.

### There is no dedup pass to miss: `nb` counts successful `Perform` calls

Checked the "the port keeps two feet because it does not filter duplicates"
hypothesis and it is closed by source. `Extrema_ExtPS::TreatSolution`
(`Extrema_ExtPS.cxx:97-134`) only re-wraps `U`/`V` in period and appends
unconditionally - no distance or UV comparison. `Extrema_GenExtPS::Perform`
(`Extrema_GenExtPS.cxx:986-1078`) likewise just calls `FindSolution` once per
`is_min` element and stores nothing itself; `FindSolution` (`:932-951`) only runs
`math_FunctionSetRoot::Perform`. The one and only appender is
`Extrema_FuncPSNorm::GetStateNumber` (`Extrema_FuncPSNorm.cxx:139-165`), which
`math_FunctionSetRoot::Perform` calls exactly once, on the `Done = true` exit.
Its `tol2d = PConfusion()^2` scan skips a point only when an *earlier* foot is
within `1e-7` in UV, so two feet 0.136 apart in `u` can never be deduplicated.

Therefore `NbExt()` is exactly "how many `is_min` grid elements ran a `Perform`
that converged". On the Honda `FACE[527]` corner at the production window both
sides report `nbext = 3` and converge to the same three `u`, so the counts agree
(see "`--ptuv` flag artifact, and the window `ValueOfUV` really uses"). The
`is_min` classifier itself
(`Extrema_GenExtPS.cxx:1010-1091`) is reproduced statement for statement in
`gen_ext_ps/engine.rs::perform`, including the `for (NoU = 1; NoU < myusample)`
/ `NoV < myvsample` bounds, the `iV == 1 || iV == myvsample` boundary tests, the
down-face (`NoU, NoV-1`) / right-face (`NoU-1, NoV`) index-equality probes, the
lower-left three-way node check, and the `RealLast()` / `-1.` sentinel fills over
`myFacePntParams` / `myPoints` (`cxx:594-608`, `:740-751`). `ComputeEdgeParameters`
(`cxx:460-526`) is also faithful, including the fact that the node arms return
`theParam0` / `theParam1` **by reference**, so a stored `aEMin` inherits the
originating node's `Extrema_Node` type and `(iU, iV)` - which is why an interior
cell can legitimately report indices other than its own.

Regression after the four `svd.rs` corrections, all on `release`, all
`0 STRUCT`:

| rung | mode | result |
|---|---|---|
| `l0` | read | 5 OK, 0 REAL |
| `l1` | read | 4 OK, 0 REAL |
| `l2` | read | 6 records, 0 REAL (1 THRESH, 1 TINY - pre-existing) |
| `iges` | read | 2 records, 0 REAL (1 THRESH - pre-existing) |
| `brep` | read | 12 OK, 0 REAL |
| `occ` | read | 8 records, 0 REAL (`T0M`/`TDB` KNIFE) |
| `flex` | read | `Honda` 3 REAL + 9 KNIFE (parked), `end4` KNIFE-only - the pinned baseline |

### `allowC0` / `Geom_OffsetSurface::SetBasisSurface`: ported 2026-12-04, correcting an earlier misreading

The `brep_offset` census used to call `allow_c0` "UNPORTED by design", on the
claim that OCCT's third constructor argument gated the osculating probe. Read
against `D:\source\OCCT-src` `V8_0_1` that is wrong on both counts:

* `Geom_OffsetSurface::SetBasisSurface` builds `myOscSurf` for a B-spline or
  Bezier basis **unconditionally** (`Geom_OffsetSurface.cxx:258-267`);
  `isNotCheckC0` never reaches it.
* What the flag actually gates is the C0 basis rejection: `isC0 =
  !isNotCheckC0 && (myBasisSurfContinuity == GeomAbs_C0)` (`cxx:174`), followed
  by the revolution / extrusion generator-curve probe (`cxx:178-238`) and
  `throw Standard_ConstructionError("Offset with no C1 Surface")` (`cxx:240-243`).
* `BRepOffset.cxx:198` forwards its own `allowC0` parameter straight into that
  argument, and `geom::offset_surface` derived it from `BRepOffset::Surface`
  (`BRepOffset.cxx:47`). Of the 90 `new Geom_OffsetSurface(...)` sites in the
  8.0.1 tree only three pass `true`
  (`Geom_RectangularTrimmedSurface.cxx:107`, `:139`,
  `GeomTools_SurfaceSet.cxx:1092`); every other site checks.

Ported as `GeomOffsetSurface::try_new(basis, distance, is_not_check_c0)`, a
line-by-line translation of `cxx:143-268`, with `IsG1` itself ported from
`Geom_BSplineCurve_1.cxx:64-142` plus `LocalD1` (`:455-479`) and `Knot`
(`:355-359`) in `occt-geom/src/bspline_curve/g1.rs`. Three structural effects
come with it, all previously missing:

| `cxx` | effect |
|---|---|
| `:150-171` | a trimmed / offset basis is stripped, and a nested offset's distance is **accumulated** into `Offset()` |
| `:174` / `:197` | `myBasisSurfContinuity` is stored (new `basis_continuity` field, `GetBasisSurfContinuity` at `hxx:365`), raised to `GeomAbs_G1` when the probe passes |
| `:247-250` | a stripped trimmed basis is re-wrapped in `Geom_RectangularTrimmedSurface` over the **input** window |

`BRepOffset::Surface`'s fall-through (`BRepOffset.cxx:193-197`) and
`BRepOffset_SimpleOffset::FillFaceData`'s `BRepOffset::Surface(aS, ..., true)`
(`BRepOffset_SimpleOffset.cxx:228`) now both go through `try_new`, so the
`allow_c0 = true` site is live and was exercised:

`offset_surface_probe` on `data/occ/T0M.stp` offsets 1778 faces with no
rejection - 308 `Geom_BSplineSurface` sources all reach the
`Geom_OffsetSurface` fall-through (each has continuity >= C1, so the `isC0`
block is skipped as OCCT would), and the 3 `Geom_SurfaceOfRevolution` faces of
`data/Shape.step` take the generator-curve arm. Graded checks after the change,
all `release`:

| rung | mode | result |
|---|---|---|
| `intersection_offset_exchange_gates` | - | 5/5, incl. `offset_shell` on a box |
| `modeling_gates` | - | 3/3 |
| `occt-geom` unit tests | - | 143 pass |
| `l0` | read | 5 OK, 0 STRUCT / 0 REAL |
| `l2` | read | 6 records, 0 STRUCT / 0 REAL, 1 THRESH + 1 TINY |
| `brep` | read | 12 OK, 0 STRUCT / 0 REAL |
| `occ` | read | 8 records, 0 STRUCT / 2 REAL - and **byte-identical** with this change stashed (`git stash push -u`), so the change is graded-neutral |

The `occ` `read` REAL cells are the committed-HEAD state, not this change; they
are corrected in the ladder table above.

`Geom_OffsetCurve::SetBasisCurve` (`Geom_OffsetCurve.cxx:148-219`) is the same
routine for curves and was ported the same day as
`GeomOffsetCurve::try_new` (`occt-geom/src/offset.rs`): wrapper stripping
(`cxx:156-185`), the `Vdir = PrevOff*V1 + offsetValue*V2` direction merge with the
input offset's sign selecting the write-back form (`cxx:169-183`), the `IsG1` C0
probe and its `Standard_ConstructionError("Offset on C0 curve")` (`cxx:187-207`),
and the re-trim (`cxx:209-215`). Three details of the `cxx` matter and are
carried over verbatim:

* the rejection is **nested inside** the `IsKind(Geom_BSplineCurve)` test
  (`cxx:191-206`), so a C0 basis of any other type is accepted;
* `myBasisCurveContinuity` is now a stored field (`cxx:187`, raised to
  `GeomAbs_G1` at `:199-200`) and `Continuity` switches on it (`cxx:229-257`),
  instead of re-deriving it from the basis;
* the constructor always calls the routine (`cxx:83-91`), and no site in the
  8.0.1 tree passes `isNotCheckC0 = true` for curves - unlike the surface, where
  three sites do - so every ported call site runs the check.

The port call sites converted to `try_new(.., false)` are the nine that mirror a
`new Geom_OffsetCurve` in OCCT: `StepToGeom::MakeOffsetCurve`
(`StepToGeom.cxx:1383`, both the reader arm and `step_to_geom/curve.rs`),
`GeomTools_CurveSet::ReadCurve` (`cxx:858`), `BinTools_CurveSet` (`cxx:538`),
`ShapeFix_Wire` re-wrap (`ShapeFix_Wire_1.cxx:280`),
`ShapeUpgrade_SplitCurve3d` (`cxx:155`), `ShapeCustom_BSplineRestriction`
(`cxx:1212`), `ShapeUpgrade_ConvertSurfaceToBezierBasis` (`cxx:356`) and `GeomLib`
(`cxx:580`). Two sites keep the unchecked `new`: `ShapeUpgrade_SplitCurve3d`'s
`deep_copy` helper, which mirrors `Geom_OffsetCurve`'s copy constructor - OCCT
copies without validating (`cxx:71-79`) - and the `actor_writectx_swept_offset_parity`
fixture, whose basis is a plain line.

Gate state after the change (`release`-equivalent unit runs): `occt-geom` 143 pass,
`occt-exchange` 128 pass, `intersection_offset_exchange_gates` 5/5 (including
`offset_shell`), `modeling_gates` 3/3. The record-parity rungs are unchanged.
