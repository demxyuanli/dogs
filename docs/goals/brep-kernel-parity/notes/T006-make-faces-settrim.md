# T006 Worker — GFABUMakeFaces RTS SetTrim

## Change

`crates/occt-topo/src/topopebrep/build/builder/make_faces.rs`

Ported `TopOpeBRepBuild_makefaces.cxx:706-733`: when `Surf` is a
`Geom_RectangularTrimmedSurface`, widen its trim window to cover
`BRepTools::UVBounds(newFace)`, then rebind the face via
`GeometryRegistry::set_face` and update the loop-local `Surf` so later faces
of the same call share the widened handle (OCCT mutates in place).

## Verify

```
rtk cargo check --manifest-path crates/occt-topo/Cargo.toml --offline  -> 0 errors
rtk cargo test … fuse_box_cylinder_is_closed_solid                     -> 1 passed
rtk cargo test … --test pave_filler_gates                              -> 5 passed
```

## Side findings

- G1 still exercises BOPAlgo more than TopOpeBRep `GFABUMakeFaces`; gates are
  regression, not a curved-RTS stress hit.
- Remaining UNPORTED in this file: `OCCT_DEBUG` traces only.
