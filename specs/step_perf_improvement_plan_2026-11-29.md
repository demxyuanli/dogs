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

### P0 - SBSM heal context hoist (read, quick win)

Files: crates/occt-exchange/src/step/read_topology/translate_shell_solid.rs,
resolve_shell_based_surface_model.

Experiment: open_heal_context at SBSM root, let child shells see the open
context, close once on the compound. Confirm against
StepToTopoDS_TranslateShellBasedSurfaceModel / STEPControl_ActorRead that
FixShape is applied once per transfer root, not per child shell.

Acceptance: end4 read time, end4/Honda rt-step records unchanged except known
REAL diffs; step_obj_gates 4/4.

### P1 - ShapeFix_Face stage profile and optimization (read, biggest single item)

Add DOGS_WRITE-gated timers around FixMissingSeam, FixWire, FixSmallAreaWire,
FixLacking, SameParameter in ShapeFix_Face::perform. Run end4 source read.
Then optimize only the dominant stage, comparing the same branch in
ShapeFix_Face.cxx / ShapeFix_Wire.cxx.

Expected: 20-40s of end4 read. Acceptance as P0.

Code-level candidates already visible:

- crates/occt-topo/src/shhealing/wire_fix/notched/perform.rs:138-177 calls
  stored_manifold_edges(wire) in the while condition, again in the body, and
  again for is_seam_use on every iteration. For a wire with E edges this is
  O(E^2) Vec rebuilds; hoist the vector once and update it only when the wire
  actually changes. Same pattern appears in several FixEdgeCurves loops.
- ShapeFix_Face::perform runs a first and a second wire round per face
  (perform.rs:116, :232). On one-face shells the second round is often a no-op;
  measure the split before changing, and keep both rounds if they still fix
  the same cases as cxx.
- The per-face context.apply / stored_children / stored_faces calls each build
  a Vec; a scratch buffer or a lazy child iterator would remove the allocations
  without changing control flow.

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
