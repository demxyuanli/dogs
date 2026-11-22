# T004 / P002 — GeomTools_SurfaceSet

## Done

- `crates/occt-geom/src/geom_tools/surface_set.rs` — SurfaceSet Add/Write/Read + Print/Read for Plane/Cylinder/Cone/Sphere/Torus/Extrusion/Revolution/Rectangular/Offset
- Exported via `geom_tools::SurfaceSet`

## Verify

`rtk cargo check --manifest-path crates/occt-geom/Cargo.toml --offline` — 0 error

## Parks

- BezierSurface / BSplineSurface Print+Read (`GeomTools_SurfaceSet.cxx` tags 8–9) — UNPORTED
- UndefinedTypeHandler for unknown stype

## Next

T005 Curve2dSet (688 cxx) or T006 LocationSet — Judge prefers Curve2dSet (pcurve tables required before BRepTools_ShapeSet).
