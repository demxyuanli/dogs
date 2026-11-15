//! `TransferBRep` static helpers (`TransferBRep.cxx`).

use occt_topo::abs::Orientation;
use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::transfer::binder::{Binder, BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::ShapeMapper;
use crate::transfer::process::{FinderProcess, TransientProcess};

use super::binder_of_shape::BinderOfShape;
use super::shape_list_binder::ShapeListBinder;

/// Append shapes from a binder chain (`ShapeAppend`, `cxx:37-75`).
pub fn shape_append(binder: Option<&dyn Binder>, shapes: &mut Vec<TopoShape>) {
    let Some(binder) = binder else {
        return;
    };
    if let Some(sh) = binder.as_any().downcast_ref::<BinderOfShape>() {
        if let Some(r) = sh.result() {
            shapes.push(r);
        }
    } else if let Some(list) = binder.as_any().downcast_ref::<ShapeListBinder>() {
        shapes.extend(list.result());
    } else if let Some(simple) = binder.as_any().downcast_ref::<SimpleBinderOfTransient>() {
        if let Some(sh) = simple.shape() {
            shapes.push(sh);
        } else if let Some(r) = simple.result() {
            if let Some(sh) = r.downcast_ref::<TopoShape>() {
                shapes.push(sh.clone());
            }
        }
    }
    if let Some(next) = binder.next_result() {
        shape_append(Some(next.as_ref()), shapes);
    }
}

/// Alias used by module re-exports.
pub type ShapeAppend = fn(Option<&dyn Binder>, &mut Vec<TopoShape>);

/// `TransferBRep::ShapeResult(binder)` (`cxx:77-100`).
pub fn shape_result_from_binder(binder: Option<&dyn Binder>) -> Option<TopoShape> {
    let mut shapes = Vec::new();
    shape_append(binder, &mut shapes);
    shapes.into_iter().next()
}

/// `TransferBRep::ShapeResult(TP, ent)` (`cxx:102-121`).
pub fn shape_result(tp: &TransientProcess, ent: EntityId) -> Option<TopoShape> {
    shape_result_from_binder(tp.find(ent).as_deref())
}

/// `TransferBRep::SetShapeResult` (`cxx:123-132`).
pub fn set_shape_result(tp: &TransientProcess, ent: EntityId, result: TopoShape) {
    let binder: BinderHandle = BinderOfShape::with_shape(result);
    tp.bind(ent, binder);
}

/// `TransferBRep::Shapes(TP, roots)` (`cxx:134-153`).
pub fn shapes_from_process(tp: &TransientProcess, roots_only: bool) -> Vec<TopoShape> {
    let mut out = Vec::new();
    if roots_only {
        for i in 1..=tp.nb_roots() {
            let ent = tp.root(i);
            shape_append(tp.find(ent).as_deref(), &mut out);
        }
    } else {
        for i in 1..=tp.nb_mapped() {
            shape_append(tp.map_item(i).as_deref(), &mut out);
        }
    }
    out
}

/// `TransferBRep::Shapes(TP, list)` (`cxx:155-174`).
pub fn shapes_from_list(tp: &TransientProcess, ents: &[EntityId]) -> Vec<TopoShape> {
    let mut out = Vec::new();
    for &ent in ents {
        shape_append(tp.find(ent).as_deref(), &mut out);
    }
    out
}

/// `TransferBRep::ShapeState` (`cxx:176-201`).
pub fn shape_state(fp: &FinderProcess, shape: &TopoShape) -> Orientation {
    let mapper = ShapeMapper::new(shape.clone());
    let index = fp.map_index(mapper.as_ref());
    if index == 0 {
        return Orientation::External;
    }
    if let Some(mapped) = fp.mapped(index) {
        if let Some(sm) = mapped.as_any().downcast_ref::<ShapeMapper>() {
            if sm.value().orientation() != shape.orientation() {
                return Orientation::Reversed;
            }
            return Orientation::Forward;
        }
    }
    Orientation::External
}

/// `TransferBRep::ResultFromShape` (`cxx:203-214`).
pub fn result_from_shape(fp: &FinderProcess, shape: &TopoShape) -> Option<BinderHandle> {
    let mapper = ShapeMapper::new(shape.clone());
    fp.find(mapper.as_ref())
}

/// `TransferBRep::TransientFromShape` (`cxx:216-227`).
pub fn transient_from_shape(fp: &FinderProcess, shape: &TopoShape) -> Option<EntityId> {
    let mapper = ShapeMapper::new(shape.clone());
    fp.find_transient(mapper.as_ref())
}

/// `TransferBRep::SetTransientFromShape` (`cxx:229-239`).
pub fn set_transient_from_shape(fp: &FinderProcess, shape: &TopoShape, ent: EntityId) {
    let mapper = ShapeMapper::new(shape.clone());
    let binder = SimpleBinderOfTransient::new();
    binder.set_result(std::sync::Arc::new(ent));
    fp.bind(mapper, binder);
}

/// `TransferBRep::ShapeMapper` (`cxx:241-252`).
pub fn shape_mapper_key(shape: &TopoShape) -> usize {
    shape.shape_addr()
}
