# T002 Scout — BRep fixture matrix G0–G5 (frozen)

Existing baselines only. No new `#[test]`.

| Tier | Gate / binary | Instances | Oracle |
|---|---|---|---|
| G0 | `modeling_gates` | prim-box, cylinder, cone, sphere, torus, prism | `data/modeling/*.txt` + `*.obj` |
| G1 | `bop_builder` lib + `bopalgo_builder_gates` + `boolean_mesh_exchange_gates` | fuse/cut/common boxes; `fuse_box_cylinder_is_closed_solid`; multi-box | closed shell + volume |
| G2 | `step_obj_gates` + `export_data_obj` | 15 `data/*.step` | `data/occ-*.obj` defl 0.1 |
| G3 | `step_obj_gates` occ/* | ATU01038, bottom, motoc, top, T0M, acs10, TDB, a3n00 | `data/occ/occ-*.obj` (tracked tol) |
| G4 | subset of G2 | Offset, OffsetPlaneHoleEdge, HoledPlate, rev | same occ-* rows |
| G5 | `pave_filler_gates`, `curved_boolean_xcaf_gates`, `intersection_offset_exchange_gates` | box pave; sphere+box fillet; `offset_shell` analytic | gate-local asserts |

## Domain → verify binding

| Domain | Instance | Verify |
|---|---|---|
| BRepPrim / sweep | G0 six prims | `rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test modeling_gates` |
| BOP solid | `fuse_box_cylinder_is_closed_solid` | `rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline fuse_box_cylinder_is_closed_solid` |
| PaveFiller | overlapping boxes | `rtk cargo test --manifest-path crates/occt-topo/Cargo.toml --offline --test pave_filler_gates` |
| brep_offset | `offset_polygon_and_shell` + Offset* MODELS | `intersection_offset_exchange_gates` + `step_obj_gates` |
| fillet curved | `curved_face_fillet_sphere_plane` | `curved_boolean_xcaf_gates` |
| heal / seam / mesh | T0M / TDB / a3n00 + 15 samples | `step_obj_gates`; `export_data_obj` |

## First Worker preference (for T003)

Largest residual with a **tight** existing baseline: **brep_offset** (`offset_shell` analytic + Offset* mesh) **or** **topopebrep/BOP** (`fuse_box_cylinder` + `pave_filler_gates`). Prefer offset first if Scout finds a single cxx-aligned gap that those gates hit; else BOP closed-solid.
