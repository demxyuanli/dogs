# T015 — G0-XR WithTriangles=true

## Fixtures

`modeling_probe` after `IncrementalMesh(0.1)` writes:

- `data/modeling/<prim>.tri.brep` — `BRepTools::Write(..., true, false, CURRENT)`
- `data/modeling/<prim>.tri.binbrep` — `BinTools::Write(..., true, false, CURRENT)`

## Port fixes

1. **Read mesh reps**: ASCII/Bin edge vals 5/6/7 always applied when indices valid (cxx Read has no `myWithTriangles` gate).
2. **`CheckPolygonOnTriangulation`**: apply `Edge.Location() * repr.Location` to triangulation nodes (`BRepCheck_Edge.cxx:763-781`). Prism XR-tri was failing `InvalidPolygonOnTriangulation` without this.

## Oracle

`rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`

→ `G0-RT PASS ascii+bin (6 models)`  
→ `G0-XR PASS (24 fixture reads)` (geom + tri × ascii + bin)
