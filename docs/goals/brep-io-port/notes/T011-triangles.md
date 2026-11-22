# T011 — WithTriangles polygon / triangulation tables

Canonical: `D:\source\OCCT-src\...\BinTools\BinTools_ShapeSet.cxx` Write/Read Polygon3D, PolygonOnTriangulation, Triangulation (OCCT 8.0.1).

## Landed

- `bin_tools/mesh_sets.rs`: `BinPolygon3DSet`, `BinPotSet`, `BinTriangulationSet` (Arc ptr index).
- `BinShapeSet` owns the three tables; `WriteGeometry`/`ReadGeometry` always emit/parse real sections (N=0 when empty).
- `AddGeometry` / edge reps 5–7 / face tag 2 when `with_triangles` (or null face surface).
- `with_normals` flag reserved for face triangulation normals (format >= V4).

## Gate

Default `WithTriangles=false` must keep:

`rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip`

→ `G0-RT PASS ascii+bin (6 models)`.

## Side notes

- ASCII `brep_tools_shape_set` still empty polygon headers only (same G0 default).
- PolygonOnSurface (`myPolygons2D`) still UNPORTED (OCCT writes it only under WithTriangles + that CR type).
- Bezier/BSpline surface ASCII+binary IO: landed after T011 (GeomTools/BinTools SurfaceSet).
