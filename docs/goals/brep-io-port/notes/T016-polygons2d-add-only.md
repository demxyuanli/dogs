# T016 — `myPolygons2D` / PolygonOnSurface (Add-only)

## OCCT 8.0.1 fact

`BRepTools_ShapeSet` / `BinTools_ShapeSet` `AddGeometry` under `WithTriangles` adds
`PolygonOnSurface` into `myPolygons2D` (+ surface + location)
(`BRepTools_ShapeSet.cxx:201-209`, `BinTools_ShapeSet.cxx:225-233`).

There is **no** `WritePolygon2D` / `ReadPolygon2D` and no edge val for
PolygonOnSurface in WriteGeometry/ReadGeometry. Inventing stream IO would
violate OCCT control-flow gates.

## Port

- `AsciiPolygon2DSet` / `BinPolygon2DSet`: Add / Clear / index only
- Wired into ASCII + Bin ShapeSet clear + AddGeometry
- No Write/Read stream arms (matches cxx)

## Oracle

`rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`

→ `G0-RT PASS ascii+bin (6 models)`  
→ `G0-XR PASS (24 fixture reads)`
