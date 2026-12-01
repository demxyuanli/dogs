# STEP read/write performance improvement plan (2026-11-29)

Status: proposal, based on the end4/Honda measurements after the pcurve and
end4 round-trip fixes. No code changes in this document.

## 1. Measured baseline

### end4 source read (86 MB, 1,068,169 records, 8,771 SBSM/OPEN_SHELL/face)

Command: record_dump end4.stp <out> --defl 100 --angle 0.5

| stage | time |
|---|---:|
| parse_records | 0.81s |
| Resolver::new + roots/indexes | 4.0s |
| geometry transfer (SBSM items) | ~71s |
| read_colors (load_styles, 0 styled items) | 0.09s |
| total step_read | ~75.7s |

Per-item profile with RECORD_PHASE (logging inflates totals; ratios matter):

| phase | sum over 8,771 SBSM items |
|---|---:|
| SBSM item total | 136.5s |
| ShapeFix_Shell::perform (one face each) | 61.8s |
| close_heal_context tail | 29.3s |
| resolve_shell_faces/face | 1.8s |
| STEP_FACE_TIME (surf+bounds+pcurve+check) | 3.0s |

So read time is dominated by ShapeFix (about 91s of 136.5s in the profiled
run), not by entity resolution or pcurve association.

ShapeFix_Face stage split measured with DOGS_FIX_TIME on the same 8,500 faces
(profile run; the sums are the hot-path share, not wall time):

| stage | time |
|---|---:|
| first wire round | 9.6s |
| second wire round | 33.5s |
| - of which FixSelfIntersection | 21.8s |
| -- adjacent-edge pairs (FixIntersectingEdges) | 12.6s |
| -- single-edge self-intersection | 8.3s |
| -- non-adjacent tail | 0.8s |
| - of which second-round rebuild/apply overhead | 11.7s |
| periodic / seam / tail | 0.3s |

Reference: OCCT 8.0.0 on the same end4 source (read + mesh + record, defl 0.1)
takes 43.3s wall. The port read+record on the same settings is about 132s
(read ~74s + render ~58s), so there is roughly a 3x gap, almost all in
ShapeFix and the 2D intersector.

### end4 rt-step (source read -> write STEP -> re-read -> record)

| stage | time |
|---|---:|
| step_read | 73.7s |
| writer transfer (model build) | 76.6s |
| writer serialization | 7.5s |
| re-read of the 207 MB export | 75.0s |
| render/mesh in record_dump | 58.4s |
| total record_written | 292.5s |

The port export has 2,506,846 entities and 8,771 shells; writer transfer is
~8.7 ms per shell while MakeStepFace itself is ~0.25 ms per face, so per-shell
assembly/product/SDR overhead dominates the writer.

### Honda round-trip re-read (after pcurve fix)

| phase | time |
|---|---:|
| pcurve association | 0.64s |
| CheckPCurves (XSAlgo, T312 enabled) | 12.0s |
| ShapeFix_Solid | 18.8s |
| ShapeFix_Shape heal | 2.0s |
| EncodeRegularity | 3.0s |
| total step_read | 44.9s |

### TDB (styled, 2,180 faces / 2,123 styled items)

read_colors is still about 4.6s because search_using_map walks the whole
sub-shape tree per styled item.

## 2. Bottleneck -> efficient alternative

| area | current | efficient alternative | expected effect | risk |
|---|---|---|---|---|
| SBSM heal granularity | each OPEN_SHELL opens its own ShapeFix_Shape context and runs the heal tail (29.3s) | open one context at the SBSM transfer root, run one ShapeFix_Shape over the compound; per-shell fix only when the shell is itself the transfer root (needs .cxx confirmation) | 15-25s of end4 read | medium: record parity must be unchanged |
| ShapeFix_Face | one ShapeFix_Face per face, 7 ms/face; stage split unknown | stage-level profile of FixMissingSeam / FixWire / FixSmallAreaWire; remove repeated edge scans, reuse pcurves/surface evaluations; compare each branch with ShapeFix_Face.cxx | 20-40s of end4 read | medium-high: geometry-sensitive |
| writer entity model | 2.5M Arc<StepGeomItem> with String args/type names; transfer 76.6s | arena Vec<Item> + u32 refs + interned type names + numeric/ref typed args; serialize from the arena | 30-50% of writer transfer and large memory drop | high: wide refactor |
| per-shell assembly overhead | Part::make_sdr + product/SDR/CDSR per shell, ~8.7 ms/shell | profile the remaining stages; share product/context entities where OCCT shares them; keep the product tree identical | 10-20s writer | medium |
| binder chains | local splice in TransferCompound; add_next_result still O(chain) elsewhere | tail pointer in BinderCore or a chain builder API, O(1) append everywhere | small now, prevents regressions | low |
| shape traversal | explorer_shapes returns Vec<TopoShape> and clones every occurrence | lazy TopExp-style iterator/callback; keep explorer_shapes for order-sensitive callers | 5-15% read/write | medium: wide call sites |
| entity table | HashMap<usize, Record> with 1M entries | dense slot table + id->index Vec; intern type names; avoid to_ascii_uppercase allocations | 5-10% read, memory | medium |
| style lookup | per styled item full sub-shape tree scan (TDB 4.6s) | build shape_id+location -> label and subshape -> main-label maps once (mySubShapes equivalent) | near-linear, seconds on styled files | low |
| CAF attribute passes | each pass re-parses the whole file (public API) | parse records once and cache in CafReader; reuse for AttrScan/GdtEntityIndex/assembly | k x parse -> 1 x | low-medium |
| render/mesh | 58.4s end4 record render | parallel mesh; not part of the core reader | matrix wall time | medium |

## 3. Roadmap

### P0 - SBSM heal context hoist (investigated, rejected as-is)

Files: crates/occt-exchange/src/step/read_topology/translate_shell_solid.rs,
resolve_shell_based_surface_model.

Attempted 2026-11-29: open one heal context at the SBSM root, let child shells
skip their per-shell ShapeFix_Shape, run one ShapeFixShape over the compound
(compound arm clears the same-parameter/vertex-tol tails for children), then
close once. Record/gate semantics looked right, but end4 source read went
75.7s -> 196.4s. The cause is the shared ShapeBuild_ReShape: every child
perform calls Context()->Apply while the replacement map grows with the
8,771 shells, so the per-child apply cost grows too (effectively O(n^2)).
The previous per-shell independent contexts were faster.

Revised options:
1. Keep per-shell contexts and only share what is cheap (does not remove the
   measured 29.3s tail).
2. Make the reader's ReShape apply/lookup sub-linear per child (index the
   replacements by TShape address instead of walking the map), then retry P0.
3. Leave heal granularity alone and take P1 (self-intersection and
   second-round overhead), which is the larger measured share.

Acceptance for a retry: end4 read below 75s, records unchanged except known
REAL diffs; step_obj_gates 4/4.

### P1 - ShapeFix_Face stage profile and optimization (read, biggest single item)

Add DOGS_WRITE-gated timers around FixMissingSeam, FixWire, FixSmallAreaWire,
FixLacking, SameParameter in ShapeFix_Face::perform. Run end4 source read.
Then optimize only the dominant stage, comparing the same branch in
ShapeFix_Face.cxx / ShapeFix_Wire.cxx.

Expected: 20-40s of end4 read. Acceptance as P0.

Measured split (8,500 faces, DOGS_FIX_TIME):

| sub-stage | time | share |
|---|---:|---:|
| second round - FixSelfIntersection | 21.8s | 50% |
| -- adjacent-edge pair check | 12.6s | 29% |
| -- single-edge self-intersection | 8.3s | 19% |
| second round - rebuild/apply overhead | 11.7s | 27% |
| first wire round | 9.6s | 22% |

Code-level candidates already visible:

- FixIntersectingEdges / CheckIntersectingEdges
  (crates/occt-topo/src/shhealing/wire_self_inter.rs:219+) uses the full edge
  domains for every adjacent pair and calls Geom2dIntGInter::perform, which
  polygonises both B-spline pcurves (Geom2dIntIntPolyPolyGen, min samples 20)
  and intersects the polygons. 12.6s for 9,500 wires means ~0.36ms per pair.
  Compare with OCCT's Geom2dInt_GInter / IntCurve_IntPolyPolyGen: check the
  sampling/deflection parameters and the segment bbox pruning. The port's
  kernel is Geom2dIntIntPolyPolyGen (crates/occt-geom2d/src/geom2d_int/
  int_poly_poly_gen): perform_poly / perform_self_poly test polygon segment
  pairs, so the sample count per B-spline pcurve directly drives the cost.
  First measure samples-per-curve and segment-pair counts against OCCT's
  Intf_InterferencePolygon2d; then add the same bbox/sweep rejection OCCT uses.
  Do not skip the check with an invented predicate.

P1a measurement (2026-11-29):

- The self-intersection path made 6,785 calls on end4, with 179.5 segments on
  average (min 18, max 600) and 1.21M segments total. That is roughly 100M
  segment-pair bbox checks for 8.3s, i.e. the cost is the nested polygon loop,
  not the curve sampling itself.
- Intf_InterferencePolygon2d (crates/occt-geombase/src/intf/
  interference_polygon2d.rs) already carries OCCT's per-segment Bnd_Box2d
  rejection in both Interference(Obje) and Interference(Obje1, Obje2)
  (cxx:178-210 / :141-174). There is no missing pruning rule to add.
- A candidate that builds each polygon's segment boxes once instead of once per
  pair was implemented. Measurements were then dominated by host slowdown
  (parse_records 0.8s -> 1.7s, source read 75.7s -> 174s for the same binary
  and settings), so the candidate could not be shown to help and was reverted;
  no gate was run on it.
- Next for P1a: a stable microbenchmark on a fixed pcurve set (same process,
  cache on/off), counting intersect() calls and box constructions. Only then
  decide between box reuse, avoiding the per-pair Vec in Intersect, or a faster
  segment intersector. Do not change the OCCT pair set.
- CheckSelfIntersectingEdge (wire_self_inter.rs:90) runs the single-curve
  polygon self-intersection for every B-spline pcurve (8.3s). A curve already
  known to be non-self-intersecting (e.g. a line/conic, which the intersector
  already short-circuits) is cheap, so the cost is the B-spline families.
  Profile the polygoniser before touching the checker.
- ShapeFix_Wire FIXEdgeCurves paths rebuild stored_manifold_edges(wire) in the
  while condition, in the body, and in is_seam_use on every iteration
  (wire_fix/notched/perform.rs:138-177). For a wire with E edges this is O(E^2)
  Vec rebuilds; hoist the vector once and update it only when the wire changes.
- The second-round rebuild/apply overhead (11.7s) is context.apply /
  stored_children / stored_faces / empty_copied_face per face. Use a scratch
  child iterator or cache the child list for the duration of the face pass.
- The first round (9.6s on end4, which has zero PCURVE records) is dominated by
  FixAddPCurve: every edge gets a projected 2D curve. Check that the projected
  curve is stored once and reused by the second round; do not recompute it.

### P1b - OCCT data-structure comparison

- TopExp_Explorer: OCCT walks with an explicit stack and a lazy iterator. The
  port now has an iterative walk but still materialises Vec<TopoShape>; a lazy
  iterator is the faithful and cheaper form.
- ShapeFix/ShapeBuild_ReShape: OCCT binds replacements in a hash map and reads
  them per shape. The port has the map, but several stages rebuild edge/face
  lists by walking the shape again. Cache per wire, keyed by the wire, and
  invalidate on replace.
- STEP model: OCCT stores entities in a contiguous model and references them
  by entity number; the port stores Arc<StepGeomItem> trees with String args.
  An arena + u32 refs is the Rust equivalent of the OCCT layout and removes
  millions of small allocations.
- STEP writer transfer: OCCT's Transfer_FinderProcess binds results in maps and
  appends binder next-chains with a tail walk. The port now splices child
  chains in O(1) in TransferCompound; the same tail cache should be generalised
  to BinderCore::add_next_result so no other caller falls back to O(n).

### P2 - Writer arena / interning (write, largest structural change)

Replace Arc<StepGeomItem> graph + String payload with:
- Vec<Item> arena and u32 refs,
- interned type names (u16),
- refs/f64 args in typed vectors,
- serialization from the arena.

The binder/product layer stays; only the entity storage/serialization changes.
Expected: 30-50% of 76.6s transfer + lower peak memory. This is the largest
effort and should be a separate branch.

### P3 - Lazy traversal and dense entity table (cross-cutting)

1. Introduce a lazy TopExp-style iterator and migrate hot call sites
   (MakeStepFace/MakeStepWire, ShapeFix, record census).
2. Replace HashMap<usize, Record> with a dense slot table for the 1M-record
   case; keep the API.

Expected: 5-15% across read and write.

### P4 - Styled/CAF paths (non-flex)

1. Build the shape -> label index once in read_colors (mySubShapes equivalent).
2. Cache parsed records in CafReader and reuse them for AttrScan,
   GdtEntityIndex and read_step_assembly.

Expected: TDB read_colors 4.6s -> <0.5s; CAF Transfer parse count k -> 1.

### P5 - Parallelism (long term)

Parallel mesh in record_dump/export and per-shell ShapeFix are candidates, but
the GeometryRegistry and ShapeBuild_ReShape context are global/shared. Only
attempt after P0-P2, with per-thread contexts.

## 4. Measurement protocol

- Read: DOGS_STEP_TIME=1 plus DOGS_STEP_FACE_TIME=1; for per-item use
  RECORD_PHASE=1 (remember its logging overhead).
- Writer: DOGS_WRITE=1 + RECORD_TIME=1; TransferSubShape/compound item lines.
- End-to-end: specs/record_parity/run_record_parity.ps1 -Set flex -Only end4
  -Modes rt-step -Profile release.
- Gates: step_obj_gates 4/4; occt-exchange --lib 128; occt-topology --lib 42.
  The 6 bopds/pave_blocks failures in occt-topo --lib are pre-existing (they
  fail with the 2026-11-29 fixes stashed).

## 5. Non-goals

- Do not change the STEP assembly/product structure to gain speed: it is part
  of record parity.
- Do not disable T312 XSAlgo CheckPCurves; it is a deliberate parity gate.
- Do not trade geometry accuracy for speed; every optimization must keep the
  existing record/gate output.

## 6. Second pass (2026-11-29): where the 3x really is

Read-only, release, same machine, no mesh/record:

| model | port read | port no-fix | OCCT read | OCCT no-fix |
|---|---:|---:|---:|---:|
| Honda | 63.6s | 8.3s | 22.8s | 3.0s |
| end4 | ~75.7s | (unreliable under load) | 22.7s | 8.0s |

The port no-fix number is from a temporary DOGS_NOFIX diagnostic (top-level
FixShape gates zeroed, reverted and not committed); OCCT no-fix is
occt_probe --nofix. The end4 port no-fix run overlapped another record_dump
and is not usable; only Honda supports the split.

What the split says:

- Honda fix delta: port 55.3s vs OCCT 19.8s (2.8x).
- Honda base delta: port 8.3s vs OCCT 3.0s (2.8x).
- The absolute gap is 35.5s in the fix pass and 5.3s outside it. Fixing one
  cache (uv_from_iso is 4.2s) cannot close it.
- Port ShapeFix_Face on Honda is 30s (first round 11.5s, second 16.2s, seam
  1.8s). On end4 the profiled split is first 9.6s, second 33.5s, of which
  FixSelfIntersection 21.8s, rebuild/apply 11.7s; heal 29.3s in the same
  profiled run.

The equal 2.8x on both sides means two layers: a systematic per-operation
constant factor, plus specific missing state/caches inside ShapeFix. The plan
below attacks both, in that order of confidence.

### SF-1 ShapeFix_Wire state (largest, OCCT-faithful)

OCCT ShapeFix_Face owns myFixWire and reuses it for both rounds
(ShapeFix_Face.cxx:348-349). ShapeFix_Wire owns myAnalyzer, myWireData and
myFixEdge (ShapeFix_Wire.cxx:249-269); the analyzer is reloaded only after a
topology-changing self-intersection fix (cxx:1226-1228).

The port instead has free functions perform_wire_first_round /
perform_wire_second_round (wire_fix/notched/perform.rs) that rebuild
stored_manifold_edges, ShapeFixEdge and the projector cache per stage. This is
the structural difference behind the 30s/43.5s ShapeFix_Face totals.

Work: add a WireFixContext owned by ShapeFixFace (edge view, surface,
ShapeAnalysisSurface, ShapeFixEdge, ProjectorCache, context) and pass it
through both rounds; recompute the edge view only when the wire changes.
Expected: 10-20s of Honda fix and 15-25s of the end4 fix; risk medium because
it touches every ShapeFix_Wire call site.

### SF-2 ShapeAnalysis_Surface iso/box cache

OCCT caches the four boundary isos and their boxes on the analysis surface
(myIsoUF/UL/VF/VL, myIsoBoxes; ShapeAnalysis_Surface.cxx:1542, :1898-1922),
then uses box distance to skip a candidate (:1608, :1674). The port's
uv_from_iso is a free function that rebuilds all six iso candidates per sample
(iso_param.rs:444).

Work: per-projection IsoCache for the four boundary isos and boxes, threaded
next to ext_grid; box-distance pruning with the same candidate order.
Expected: the measured 4.2s of uv_from_iso, plus part of the first-round
projection time; risk low.

### SF-3 ShapeFix_Face per-face rebuild

The end4 second round spends 11.7s outside FixSelfIntersection on
context.apply / stored_children / stored_faces / empty-copied-face. OCCT
works through ShapeExtend_WireData and the reshape map; the port re-walks the
shape for each stage. Cache the child/wire view for the face pass and read
replacements from the map; invalidate on replace. Expected 5-8s on end4,
smaller on Honda; risk low-medium.

### SF-4 CheckPCurves / EncodeRegularity

Honda check is 9s and encode 3s after the Extrema fix. Both are still
ShapeAnalysis_Surface / ShapeFix_Edge consumers; compare their cxx branches
and reuse SF-1/SF-2 state instead of constructing tools per curve. Expected
3-6s; risk medium.

### BASE-1 systematic per-operation cost

The no-fix path is already 2.8x (8.3s vs 3.0s) for Honda. Candidate causes to
measure with a sampling profiler, not guess:

- GeometryRegistry global RwLock per pcurve/edge lookup (single-threaded read
  path still pays the lock).
- TopoShape / Arc clones in traversals, especially stored_manifold_edges
  returning Vec<TopoShape>.
- dyn Surface / dyn Curve dispatch and by-value GpPnt / BndBox arguments in
  the inner loops.

Work: borrow/index-based traversal views, per-reader (not global) registry, and
avoid cloning the edge list in the ShapeFix loops. Expected 2-4s of the 5.3s
base delta; risk medium, wide call sites.

### MESH-1 and WR-1 (separate budgets)

Not part of the read comparison above, but they explain the end-to-end 3x:
port render Honda 39.6s vs OCCT 20.9s; end4 58.4s vs 15-20s. Mesh is 2-4x
and should be its own track (parallelism or BRepMesh hot loops). Writer
transfer is 76.6s for end4 and needs the arena/interner work (P2), not
ShapeFix.

### Order and acceptance

1. SF-1 + SF-2: same subsystem, expected 15-25s Honda / 20-30s end4.
2. SF-3 + SF-4: 8-14s.
3. BASE-1: 2-4s, after a profiler run.
4. MESH-1 / WR-1 only if the end-to-end number is the target.

Acceptance for every item: record hash bit-identical, step_obj_gates 4/4,
Honda read target below 40s and end4 below 55s (medians of 3 runs, same
binary, nofix split repeated). Do not judge from one run: parse_records moved
0.8s -> 1.7s on this host during the investigation, which alone invalidates a
3x/2x wall comparison.

## 7. Implemented (2026-12-01)

### SF-2 - ShapeAnalysis_Surface iso/box cache (done)

`pcurve_full/surface_projector/iso_param.rs`:

- `IsoCache` holds `myUF/myUL/myVF/myVL`, the four bound isos
  (`ComputeBoundIsos`, `cxx:612-623`) and their `Bnd_Box`es (`ComputeBoxes`,
  `cxx:1898-1922`), each memoized like `myIsos` / `myIsoBoxes`.
- `uv_from_iso` takes `&mut IsoCache`, builds all four isos and boxes on the
  first call that passes the `theMin < preci/10` early return (`cxx:1542`), and
  rejects a bound candidate whose box is farther than the running minimum
  (`cxx:1608` `anIsoBox->Distance(aPBox) > theMin`). Candidates 2 and 5 (the
  isos through the seed) go through `IsoCache::u_iso` / `v_iso`, i.e. OCCT's
  `UIso` / `VIso` bound-handle shortcut (`cxx:627-640`, `:644-657`); they carry
  no box, as in OCCT.
- The refinement loop's per-pass `UIso(UU)` / `VIso(VV)` use the same cache.

`pcurve_full/surface_projector/newton_uv.rs`: `ProjectorReuse` keeps the
existing `Extrema_ExtPS` grid next to `iso: IsoCache`, so one projected curve
builds the four isos and boxes once instead of once per sample.

`pcurve_full/surface_projector/curve_projection.rs`: the per-curve sample loop
owns one `ProjectorReuse` (the former `ext_grid`).

Not ported (reported, unchanged): OCCT returns `theMin` outright when any bound
iso is null (`cxx:1543-1548`); in the port a null handle means an unported
surface kind rather than a `ComputeIso` exception, so only that candidate is
skipped. The `GeomAbs_OffsetSurface` arm of `UVFromIso` (`cxx:1629-1685`, the
`Adaptor3d_IsoCurve` + adaptor-`Project` form) is also still unported;
`uv_from_iso` keeps the `Geom_Curve` overload for every surface type.

Evidence: step_obj_gates 4/4 (23 STEP models, 174.7s); occt-exchange --lib 128;
occt-topology --lib 42; `record_dump data/occ/TDB.stp` (2,180 faces) with the
cache + pruning enabled is byte-identical to the same binary rebuilt with a
fresh cache per call and the box test disabled (only the `INPUT` path line
differs between the two runs). The Honda/end4 sets that measured the 4.2s of
`uv_from_iso` are not in this workspace, so that number was not re-measured
here.

### P4 - Styled / CAF paths (done)

- `step/read_colors.rs`: `ShapeIndex` builds `(TShape, LocationKey)` -> model
  shape maps for exact matches and for every cumulated subshape once per
  model, replacing the per-styled-item `contains_subshape` recursive walk
  (`XCAFDoc_ShapeTool::SearchUsingMap`).
- `step_caf_control/reader`: `CafReader` caches the `AttrScan` in a
  `OnceCell`, so `read_colors` / `read_names` / `read_layers` / `read_shuos` /
  the other attribute passes stop re-parsing the whole record section.
- `occt-topology/src/debug_flags.rs`: presence-only probes resolve through
  `OnceLock` flags instead of one `GetEnvironmentVariableW` per query; the
  remaining `value(...)` probes are the ones whose value is the input.

### Side issues found (not fixed)

- `specs/record_parity` on `data/occ/TDB.stp` still reports
  `REAL:FACE[167] bbox, FACE[213] area` against the OCCT probe. The same
  records come out of the pre-SF-2 code path, so it predates this work.
- `curve_projection.rs`'s module doc still lists the `isoParam` arms and the
  `GetBoxUF..` accessors as PARK/unported, but the arms are in the file
  (`iso_out` / `iso_param`); the doc block is stale.
