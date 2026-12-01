//! `IGESToBRep_Actor::Recognize` and `Transfer` (`IGESToBRep_Actor.cxx:135-237`).
//!
//! After `TransferGeometry`, `ProcessShape` runs the ported `FixShape` steps
//! (`IGESToBRep_Actor.cxx:204-228`). See `iges_process_shape`.

use occt_topo::shape::TopoShape;

use super::iges_data_iges_model::IgesModel;
use super::iges_process_shape::process_iges_shape;
use super::iges_to_brep_curve_and_surface::{is_curve_and_surface, transfer_geometry, Session};

/// `IGESToBRep_Actor::Recognize` (`IGESToBRep_Actor.cxx:116-131`). Needs the
/// model: `IsCurveAndSurface` inspects the entity (402 form 9's members).
pub(in crate::iges_read) fn actor_recognize(model: &IgesModel, index: usize) -> bool {
    // `cxx:120-123`: a null entity is not recognized.
    let Ok(ent) = model.entity(index) else {
        return false;
    };
    // `cxx:128-130`.
    if is_curve_and_surface(model, index) {
        return true;
    }
    if ent.type_number == 402 && matches!(ent.form_number, 1 | 7 | 14 | 15) {
        return true;
    }
    ent.type_number == 408 || ent.type_number == 308
}

pub(in crate::iges_read) fn actor_transfer(
    model: &IgesModel,
    index: usize,
) -> Result<Option<TopoShape>, String> {
    let _ent = model.entity(index)?;
    if !actor_recognize(model, index) {
        return Ok(None);
    }
    // `read.precision.mode` default 0 uses `GlobalSection::Resolution`
    // (`IGESToBRep_Actor.cxx:171-175`). Not used as a length filter.
    let _eps = model.resolution;
    let mut session = Session::new(model);
    let shape = transfer_geometry(&mut session, index)?;
    if occt_topo::debug_flags::iges_trace_group() {
        if let Some(s) = shape.as_ref() {
            let faces = occt_topo::topo_tools::explorer_shapes(s, occt_topo::abs::ShapeType::Face);
            let pc = occt_topo::topo_tools::shape_counts(s);
            let distinct = pc
                .get(&occt_topo::abs::ShapeType::Face)
                .copied()
                .unwrap_or(0);
            let fixed = process_iges_shape(s, model);
            let after = occt_topo::topo_tools::shape_counts(&fixed)
                .get(&occt_topo::abs::ShapeType::Face)
                .copied()
                .unwrap_or(0);
            let after_occ =
                occt_topo::topo_tools::explorer_shapes(&fixed, occt_topo::abs::ShapeType::Face)
                    .len();
            eprintln!(
                "ROOT index={index} rawocc={} rawdistinct={} fixeddistinct={} fixedocc={}",
                faces.len(),
                distinct,
                after,
                after_occ
            );
        }
    }
    Ok(shape.map(|s| process_iges_shape(&s, model)))
}
