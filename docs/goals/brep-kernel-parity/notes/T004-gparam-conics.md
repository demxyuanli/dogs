# T004 Worker — GParamOnReference conic arms

## Change

`crates/occt-topo/src/topopebrep/build/builder/grid.rs` — `Builder::param_on_reference`

Wired `GeomAbs_Ellipse` / `Hyperbola` / `Parabola` to existing `ElCLib` 2d
`Parameter` ports (`occt_core::elib::clib2d::{parameter_elips2d,parameter_hypr2d,parameter_parab2d}`), matching `TopOpeBRepBuild_Grid.cxx:1092-1108`.

Previously those three arms fell through to `false` with an outdated note that
the 2d Parameter overloads were missing (they already live in `clib2d`).

## Verify

```
rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline
  -> 0 errors

rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline fuse_box_cylinder_is_closed_solid
  -> 1 passed

rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test pave_filler_gates
  -> 5 passed
```

## Side findings (not fixed)

- Local `D:\source\OCCT-src\...\TopOpeBRepBuild_Grid.cxx` appears truncated (~465
  lines); cite remains from port comments / fuller OCCT tree.
- `fuse_box_cylinder` uses BOPAlgo, not TopOpeBRep Builder — this package closes
  a topopebrep residual with regression on G1/G5, not a curved-BOP stress hit.
- Next largest actionable residual still in topopebrep (many debug-only UNPORTED)
  or brep_offset `shell_offset` general path (registered park).
