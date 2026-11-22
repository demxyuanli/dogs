# T001 Scout — BRep residual map (2026-11-17)

## Counts (`crates/occt-topo/src`, literal `UNPORTED`)

| Domain | Markers | Gate that already exercises path |
|---|---|---|
| topopebrep | ~103 | `pave_filler_gates` (box DS); G1 BOP lib (`fuse_box_cylinder_is_closed_solid`) — planar/faceted only |
| brep_offset | ~29 | `intersection_offset_exchange_gates::offset_polygon_and_shell`; G4 `Offset.step` / `OffsetPlaneHoleEdge.step` via `step_obj_gates` |
| brep_fill | ~17 | No MODELS row; park unless a live gate already calls fill |
| shhealing | ~13 | G3 `T0M` / `acs10` / `TDB` / `a3n00` (heal+seam drift tolerances) |
| blend | ~9 | `curved_boolean_xcaf_gates::curved_face_fillet_sphere_plane`; `fillet_curved` lib |
| meshing | ~8 | G2/G3 `step_obj_gates` + `export_data_obj` |
| pcurve | ~6 | Same G2/G3; put_pcurve / make_pcurve arms |
| bop_* | ~6 | G1 + `bopalgo_builder_gates` + `boolean_mesh_exchange_gates` |

Total ~245 markers in `occt-topo` src.

## Hot spots (sample)

- topopebrep: `face_edge_filler`, `kpart`, `line_inter`, `shape_intersector2d` (HBoxTool arms)
- brep_offset: `shell_offset` general offset registered; `allow_c0` flag UNPORTED by design
- brep_fill: `UnifySameDomain`, some `MakeFace` / ExtPC project arms
- bop: polygon/triangulation arms; CUT21; planar gate notes (audit A5)

## Verdict

Largest **actionable** residual with a live baseline is **topopebrep/BOP** (G1 + pave_filler) and **brep_offset** (offset_shell gate + Offset* MODELS). brep_fill stays parked (no fixture).
