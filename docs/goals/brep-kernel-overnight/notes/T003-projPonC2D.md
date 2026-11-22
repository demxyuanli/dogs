# T003 Worker — FUN_tool_projPonC2D + VP_PositionOnR no-C3D

## Change

- `tool/project_curve.rs`: `fun_tool_proj_pon_c2d*` + `fun_tool_getindex_pc2d` (`PROJECT.cxx:59-74`, `:146-222`)
- `faces_filler/vp_position.rs`: `FC2D_HasC3D` / Curve2d Line / `FUN_projPonL` 2d arm (`FacesFiller.cxx:45-74`, `:473-491`)

## Verify

```
cargo check occt-topo — 0 errors
fuse_box_cylinder_is_closed_solid — 1 passed
pave_filler_gates — 5 passed
```
