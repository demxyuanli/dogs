# Workers — FC2D_Prepare + pcurveonF UV + End tolpc

## P004 FC2D_Prepare wire

`ds_filler/insert.rs` calls `fc2d_prepare()` at `InsertIntersection` start
(`DSFiller.cxx:448-449` / `2d.cxx:96-135`).

`FDSSDM_prepare` parked: only live OCCT consumer `FDSSDM_sordor` is commented
in `ffsfs.cxx`.

## P005 FUN_tool_pcurveonF via CurveTool

`tool/topology.rs` now calls `CurveTool::make_pcurve_on_face` with face UV
bounds and edge `[f,l]` (`TOPOLOGY.cxx:1347-1367`), including sphere/periodic
UV shift (`CurveTool.cxx:1084-1153`).

## P006 End.cxx tolpc

`build/builder/end.rs`: missing pcurve arm uses `c2d::fc2d_curve_on_surface`
and `UpdateEdge` tolerance `max(tolE, tolpc)` (`End.cxx:294-306`).

## Verify

```
cargo check — 0 errors
fuse_box_cylinder_is_closed_solid — PASS
pave_filler_gates — PASS
offset_polygon_and_shell — PASS
```
