# Workers — CorrectONUVISO wire + FuseEdges ExtendCurveToPoint

## P002 CorrectONUVISO

`k_part/merge_koletge.rs` `FUN_makefaces` now calls `correct_on_uv_iso(f, &mut Newf)`
per `KPart.cxx:508-516` (success → corrected, else original).

## P003 FuseEdges ExtendCurveToPoint

`fuse_edges/result_edges.rs`: on `init_3d_projecting` failure, convert to BSpline,
`extend_curve_to_point` both ends (C1), retry Init (`FuseEdges.cxx:334-363`).

## Verify

```
cargo check — 0 errors
fuse_box_cylinder_is_closed_solid — PASS
pave_filler_gates — PASS
```
