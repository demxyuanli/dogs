# T013 — ASCII mesh tables (Polygon3D / POT / Triangulation)

OCCT 8.0.1: `BRepTools_ShapeSet::{Write,Read}Polygon3D|PolygonOnTriangulation|Triangulation`.

## Landed

- `brep_tools_shape_set/mesh_tables.rs` — ASCII sets mirroring BinTools mesh_sets
- AddGeometry / WriteGeometry / ReadGeometry wired for edge vals 5/6/7 and face `2` marker
- Face optional triangulation: peek token `2` (tokenized stand-in for cxx getline BUC60769)
- `ShapeSetGeomHooks::read_geometry*` takes `Peekable` for that peek
- Note: `myPolygons2D` has no Write/Read in ShapeSet.cxx — not ported as IO

## Oracle

`rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline`
`rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`

→ `G0-RT PASS ascii+bin (6 models)` (WithTriangles=false default; empty mesh tables).
