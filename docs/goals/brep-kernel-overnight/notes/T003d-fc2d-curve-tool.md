# Workers — FC2D / CurveTool alignment (P007-P012)

## P007 FUN_stateedgeface

`ds/fir.rs` uses `fsc_get_psc` + `StateP2DReference` (`FIR.cxx:355-358`).

## P008 FC2D_make2d

`tool/c2d.rs` built arm uses `CurveTool::make_pcurve_on_face` with
`tolReached2d` and `trim3d` window (`2d.cxx:282-305`).

## P009 Edge type helpers

`FUN_tool_typ` / `FUN_tool_line(E)` / `FUN_tool_quad(E)` / BAC line overload
(`TOPOLOGY.cxx:674-687`, `:1070-1083`).

## P010 Prepare + FancestorE

`fc2d_prepare(s1,s2)` stores shapes; `fc2d_f_ancestor_e` lazy edge→face map
(`2d.cxx:57-135`).

## P011 UpdateEdgeOnFace tolpc

`build/tools/pcurve.rs` reads `tolpc` from FC2D and writes `max(tolE,tolpc)`.

## P012 Hctxee2d

`project_edge_on_face` uses CurveTool for the non-degen arm (`hxxee2d.cxx:165-172`).

## Verify

```
cargo check — 0 errors
fuse_box_cylinder_is_closed_solid — PASS
pave_filler_gates — PASS
```
