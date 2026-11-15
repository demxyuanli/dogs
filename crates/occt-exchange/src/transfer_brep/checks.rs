//! TransferBRep check helpers (`TransferBRep.cxx:423-580`).

use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::if_select::interface::{Check, InterfaceCheckIterator};
use crate::if_select::model::InterfaceModel;
use crate::transfer::finder::ShapeMapper;
use crate::transfer::process::FinderProcess;

use super::binder_of_shape::BinderOfShape;

/// `TransferBRep::ResultCheckList` (`cxx:423-456`).
pub fn result_check_list(
    chl: &InterfaceCheckIterator,
    fp: &FinderProcess,
    model: &dyn InterfaceModel,
) -> InterfaceCheckIterator {
    let mut nchl = InterfaceCheckIterator::new();
    for (i, ach) in chl.checks().iter().enumerate() {
        if ach.nb_fails() + ach.nb_warnings() == 0 {
            continue;
        }
        let mut ach = ach.clone();
        let mut num = chl.numbers().get(i).copied().unwrap_or(0);
        if let Some(ent_any) = ach.entity() {
            if let Some(eid) = ent_any.downcast_ref::<EntityId>() {
                // Model Number(ent) stand-in: entity id is already 1-based when
                // within NbEntities (`Interface_InterfaceModel::Number`).
                if *eid > 0 && (*eid as i32) <= model.nb_entities() {
                    num = *eid as i32;
                }
                ach.set_entity_num(num);
            }
        } else if let Some(n) = ach.entity_num() {
            let _ = (fp, n);
        }
        nchl.add(ach, num);
    }
    nchl
}

/// `TransferBRep::Checked` (`cxx:458-488`).
pub fn checked(chl: &InterfaceCheckIterator, also_shapes: bool) -> Vec<EntityId> {
    let mut ls = Vec::new();
    for ach in chl.checks() {
        if ach.nb_fails() + ach.nb_warnings() == 0 {
            continue;
        }
        let Some(ent) = ach.entity() else {
            continue;
        };
        if !also_shapes {
            if ent.downcast_ref::<BinderOfShape>().is_some()
                || ent.downcast_ref::<TopoShape>().is_some()
                || ent.downcast_ref::<ShapeMapper>().is_some()
            {
                continue;
            }
        }
        if let Some(id) = ent.downcast_ref::<EntityId>() {
            ls.push(*id);
        } else if let Some(n) = ach.entity_num() {
            ls.push(n as EntityId);
        }
    }
    ls
}

/// `TransferBRep::CheckedShapes` (`cxx:490-523`).
pub fn checked_shapes(chl: &InterfaceCheckIterator) -> Vec<TopoShape> {
    let mut ls = Vec::new();
    for ach in chl.checks() {
        if ach.nb_fails() + ach.nb_warnings() == 0 {
            continue;
        }
        let Some(ent) = ach.entity() else {
            continue;
        };
        if let Some(sh) = ent.downcast_ref::<TopoShape>() {
            ls.push(sh.clone());
        } else if let Some(sb) = ent.downcast_ref::<BinderOfShape>() {
            if let Some(r) = sb.result() {
                ls.push(r);
            }
        } else if let Some(sm) = ent.downcast_ref::<ShapeMapper>() {
            ls.push(sm.value().clone());
        }
    }
    ls
}

/// `TransferBRep::CheckObject` (`cxx:525+`) — filter checks for one object.
pub fn check_object(
    chl: &InterfaceCheckIterator,
    obj: Option<&TopoShape>,
) -> InterfaceCheckIterator {
    let mut out = InterfaceCheckIterator::new();
    for (i, ach) in chl.checks().iter().enumerate() {
        if ach.nb_fails() + ach.nb_warnings() == 0 {
            continue;
        }
        let keep = match obj {
            None => true,
            Some(shape) => ach.entity().is_some_and(|e| {
                e.downcast_ref::<TopoShape>()
                    .is_some_and(|s| s.same_tshape(shape))
                    || e.downcast_ref::<ShapeMapper>()
                        .is_some_and(|m| m.value().same_tshape(shape))
                    || e.downcast_ref::<BinderOfShape>()
                        .is_some_and(|b| b.result().is_some_and(|r| r.same_tshape(shape)))
            }),
        };
        if keep {
            out.add(
                ach.clone(),
                chl.numbers().get(i).copied().unwrap_or(0),
            );
        }
    }
    out
}

/// Build a Check from fail/warning strings (helper for TransferResultInfo path).
pub fn check_from_messages(fails: &[&str], warnings: &[&str]) -> Check {
    let mut c = Check::new();
    for f in fails {
        c.add_fail(f);
    }
    for w in warnings {
        c.add_warning(w);
    }
    c
}
