# T010b — G0-RT green

## Fixes

1. **`TopTools_LocationSet::write_trsf`** (`occt-gp/.../location_set.rs`):
   `GpXyz::coord` is 0-based; Write used 1-based indices → translation
   `(0,0,4)` became `(0,4,4)`. Broke prism centroid / validity after RT.

2. **`BRepCheck_Edge::Minimum` exists predicate** (`brep_check/mod.rs`):
   `edge_geom()` returned `None` when `curve` Arc absent even if
   `curve3d_null` marked a present null `BRep_Curve3D` (degenerated poles).
   Count TShape `edge_core` as representation present (`cxx:100-128`).

## Verify

```
rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip
→ G0-RT PASS (6 models)
```

## Side notes (parked)

- WithTriangles / polygon tables still empty headers only (T011).
- BinTools phase B parked (~6.4k cxx).
