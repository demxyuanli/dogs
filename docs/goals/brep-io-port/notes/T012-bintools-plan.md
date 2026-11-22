# T012 Phase B — BinTools plan

Source (canonical): `D:\source\OCCT-src\src\ModelingData\TKBRep\BinTools\` (OCCT 8.0.1 / `V8_0_1`).
Do not use `_occt_src_tmp/OCCT-7_9_3` (stale flat layout).

## LOC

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
| **sum** | **~5225** |

## Task slices

1. **T012b** Put*/Get* + OStream/IStream + ObjectType/FormatVersion + LocationSet + CurveSet + SurfaceSet — **DONE**
2. **T012c** Curve2dSet (~541) — **DONE**
3. **T012d** ShapeSet + Write/Read + G0 binary RT — **DONE** (`G0-RT PASS ascii+bin 6/6`)
4. **T012e** Judge: binary G0-RT PASS — **DONE**; triangles still optional **T011**

## Oracle

Same L1/L2 as ASCII G0-RT on `prim-*` after binary Write→Read. No new `#[test]`.
Endian: host LE, no `DO_INVERSE` (matches typical OCCT Windows/Linux LE builds).
