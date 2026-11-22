# T003 / P001 — GeomTools GetReal + CurveSet

## Done

- `crates/occt-geom/src/geom_tools/get_real.rs` — `GeomTools::GetReal` + compact pnt/dir
- `crates/occt-geom/src/geom_tools/curve_set.rs` — `GeomTools_CurveSet` Add/Write/Read + `PrintCurve`/`ReadCurve` for LINE..OFFSET (cxx tags 1–9)
- Wired `pub mod geom_tools` in `occt-geom/src/lib.rs`

## Verify

`rtk cargo check --manifest-path crates/occt-geom/Cargo.toml --offline` — 0 error

## Parks

- `UndefinedTypeHandler` Print/Read unknown ctype → emit `0` / return `None` (cite `GeomTools_UndefinedTypeHandler.cxx`)

## Next

T004 SurfaceSet (925 cxx) — largest remaining Phase A geometry file.
