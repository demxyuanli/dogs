# T012b — BinTools foundation landed

`rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline` → 0 error.

## Landed (`crates/occt-topo/src/bin_tools/`)

| Module | OCCT source | Notes |
|--------|-------------|-------|
| `put_get` | `BinTools.cxx` Put*/Get* | host LE, no DO_INVERSE |
| `object_type` / `format_version` | `.hxx` enums | CURRENT = V3 |
| `ostream` / `istream` | `BinTools_OStream/IStream` | refs, WriteShape pack, Trsf x/y/z |
| `location_set` | `BinTools_LocationSet` | ASCII `"Locations N\n"` + binary body; FirstPower=1 |
| `curve_set` | `BinTools_CurveSet` | LINE..OFFSET; header `"Curves N\n"` |
| `surface_set` | `BinTools_SurfaceSet` | PLANE..OFFSET; Bezier/BSpline UNPORTED (same as ASCII) |
| `curve2d_set` | `BinTools_Curve2dSet` | LINE..OFFSET; Circle-before-Line; header `"Curve2ds N\n"` |

## Side notes (do not fix in this slice)

- ShapeSet / Writer / Reader / `BinTools::Write/Read` not started (~1406+ ShapeSet).
- Binary G0-RT harness not yet wired.
