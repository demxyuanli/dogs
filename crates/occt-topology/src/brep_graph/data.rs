//! `BRepGraph_Data` — internal PIMPL ownership stand-in.
//!
//! Source: `BRepGraph_Data.hxx` (55 lines).
//!
//! OCCT keeps incidence storage, layer registry, cache registry, and stable
//! view objects behind `BRepGraph::myData`. Rust folds the same ownership into
//! [`super::graph::BRepGraph`] fields (`storage`, `layer_registry`,
//! `cache_registry`) with views constructed on demand (`topo` / `mesh` /
//! `editor_gen` / ...).
//!
//! | OCCT field            | Rust owner                             |
//! |-----------------------|----------------------------------------|
//! | `myIncStorage`        | `BRepGraph::storage`                   |
//! | `myLayerRegistry`     | `BRepGraph::layer_registry`            |
//! | `myCacheRegistry`     | `BRepGraph::cache_registry`            |
//! | `myTopoView`          | `BRepGraph::topo()`                    |
//! | `myUIDsView`          | `BRepGraph::uids()`                    |
//! | `myRefsView`          | `BRepGraph::refs()`                    |
//! | `myShapesView`        | `BRepGraph::shapes()`                  |
//! | `myEditorView`        | `BRepGraph::editor()` / `editor_gen()` |
//! | `myMeshView`          | `BRepGraph::mesh()` / `mesh_mut()`     |

#![allow(dead_code)]

/// Marker type documenting `BRepGraph_Data` ownership mapping (`hxx:35-54`).
pub struct DataOwnershipDocs;
