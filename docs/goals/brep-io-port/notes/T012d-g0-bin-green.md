# T012d — BinTools ShapeSet + binary G0-RT

Canonical source: `D:\source\OCCT-src\src\ModelingData\TKBRep\BinTools\` (8.0.1).

## Gate

`rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`

Result: **G0-RT PASS ascii+bin (6 models)** — prim-box/cylinder/cone/sphere/torus/prism.

## Fix that unblocked NotTShapes

`ascii_header::skip_spaces` skipped only space/tab/CR. After `Triangulations 0\n` the writer emits `\nTShapes N\n`; C++ `operator>>` skips LF, so `read_word` must too. Without LF skip, empty word mapped to `NotTShapes`.

## Side notes (not fixed this slice)

- `_occt_src_tmp/OCCT-7_9_3` is a stale vcpkg extract; do not use.
- Bezier/BSpline surface binary still UNPORTED (same as ASCII park).
- Polygon3D / PolygonOnTriangulations / Triangulations bodies still empty-header only (`WithTriangles=false`) — T011.
