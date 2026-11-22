# T001 Scout — BRep IO inventory

Source tree (historical inventory used `_occt_src_tmp/OCCT-7_9_3` from vcpkg `V7_9_3` tarball). Canonical port baseline is now `D:\source\OCCT-src` (OCCT 8.0.1 / tag `V8_0_1`); flat 7.9.3 temp extract is stale — do not use for new work.

## Entry points

- `BRepTools::Write(shape, stream|file)` → `BRepTools_ShapeSet::Add` + `Write` + `Write(shape)`
- File form prefixes `DBRep_DrawableShape\n` then ShapeSet payload
- `BRepTools::Read` → `ShapeSet::Read` + `Read(shape)`
- Binary twin: `BinTools::Write` / `Read` via `BinTools_ShapeSet`

## LOC (non-blank approx from Measure-Object -Line)

### Phase A ASCII

| File | Lines |
|------|------:|
| GeomTools_SurfaceSet.cxx | 925 |
| GeomTools_CurveSet.cxx | 710 |
| GeomTools_Curve2dSet.cxx | 688 |
| TopTools_ShapeSet.cxx | 669 |
| TopTools_LocationSet.cxx | 232 |
| GeomTools.cxx (GetReal + facades) | 88 |
| GeomTools_UndefinedTypeHandler.cxx | 71 |
| BRepTools_ShapeSet.cxx | 1446 |
| BRepTools.cxx (IO only ~70 of 1287) | ~70 |
| **ASCII core** | **~4.9k** |

### Phase B BinTools

| File | Lines |
|------|------:|
| BinTools_ShapeSet.cxx | 1406 |
| BinTools_SurfaceSet.cxx | 734 |
| BinTools_CurveSet.cxx | 555 |
| BinTools_Curve2dSet.cxx | 541 |
| BinTools_ShapeReader.cxx | 544 |
| BinTools_ShapeWriter.cxx | 455 |
| BinTools_OStream.cxx | 322 |
| BinTools_IStream.cxx | 228 |
| BinTools_LocationSet.cxx | 214 |
| BinTools.cxx | 177 |
| BinTools_ShapeSetBase.cxx | 49 |
| **BinTools** | **~5.2k+** |

**Grand total extracted IO stack: ~11.3k lines.**

## Crate map

| OCCT | Target crate |
|------|--------------|
| GeomTools::* | `occt-geom::geom_tools` |
| TopTools_LocationSet | `occt-gp` (TopLoc neighbor) |
| TopTools_ShapeSet | `occt-topology` or `occt-topo` |
| BRepTools_ShapeSet / Write/Read | `occt-topo` (replace triangulation-only story) |

## Existing gaps

- `brep_tools_write.rs` = triangulation dump only
- No `GeomTools_*` modules
- No ShapeSet serialization

## Gate plan (existing baselines)

1. cargo check per package
2. G0-RT: write/read prim-* → L1/L2 vs `data/modeling/*.txt` (example harness, not new `#[test]`)
3. modeling_gates regression green
4. G0-XR when OCCT `.brep` fixtures produced via modeling_probe extension
