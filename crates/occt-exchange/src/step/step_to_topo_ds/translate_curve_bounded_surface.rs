//! `StepToTopoDS_TranslateCurveBoundedSurface`
//! (`StepToTopoDS_TranslateCurveBoundedSurface.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::precision::CONFUSION;
use occt_topo::brep_lib_make_face::make_face_from_surface;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Face, TopoShape};
use occt_topo::shhealing::ShapeAlgoAlgoContainer;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{CurveBoundedSurface, StepGeomHandle};
use crate::step::step_to_geom::{make_surface, SurfaceInput};
use crate::step::transfer::Record;

use super::translate_composite_curve::translate_composite_curve_on_surface;

/// `StepToTopoDS_TranslateCurveBoundedSurface::Init` (`cxx:56-128`).
///
/// Translates the basis surface, optionally forces BSpline periodicity,
/// builds a face (natural bounds when `implicit_outer`), then adds each
/// boundary `COMPOSITE_CURVE` / `BOUNDARY_CURVE` wire.
pub fn translate_curve_bounded_surface(
    cbs: &CurveBoundedSurface,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    factors: &StepDataFactors,
    records: Option<&HashMap<usize, Record>>,
    read_surface_curve_mode: Option<i32>,
    warnings: &mut Vec<String>,
) -> Option<Face> {
    let basis_input = SurfaceInput::from_handle(&cbs.basis_surface)?;
    let mut surf = make_surface(&basis_input, factors)?;

    // `cxx:78-87`: force periodic on STEP BSpline basis.
    let basis_ty = cbs.basis_surface.type_name().to_ascii_uppercase();
    if basis_ty.contains("B_SPLINE_SURFACE") {
        let algo = ShapeAlgoAlgoContainer::new();
        if let Some(periodic) = algo.convert_to_periodic(surf.clone()) {
            warnings.push("Surface forced to be periodic".into());
            surf = periodic;
        }
    }

    let b = TopoBuilder::new();
    let mut face = if cbs.implicit_outer {
        // `cxx:94-104`: natural bounds only when surface is bounded.
        let is_bounded = surf.bspline_surface_poles().is_some()
            || surf.rectangular_trimmed_basis().is_some();
        if is_bounded {
            make_face_from_surface(surf.clone(), CONFUSION)
        } else {
            warnings.push("Cannot make natural bounds on infinite surface".into());
            b.make_face_with_tolerance(surf.clone(), &[], CONFUSION)
        }
    } else {
        // `cxx:90-91`: empty face on surface.
        b.make_face_with_tolerance(surf.clone(), &[], CONFUSION)
    };

    // Boundary composite curves (`cxx:107-124`).
    for &bnd_id in &cbs.boundaries {
        let Some(bnd_h) = typed.get(&bnd_id) else {
            warnings.push("Boundary not translated".into());
            continue;
        };
        let Some(cc) = bnd_h.as_composite_curve() else {
            warnings.push("Boundary not translated".into());
            continue;
        };
        match translate_composite_curve_on_surface(
            cc,
            typed,
            factors,
            Some(cbs.basis_surface.as_ref()),
            Some(&surf),
            records,
            read_surface_curve_mode,
            warnings,
        ) {
            Some(tr) => {
                b.add_wire(&mut face, &tr.wire);
            }
            None => {
                warnings.push("Boundary not translated".into());
            }
        }
    }

    Some(face)
}

/// GeometricSet CurveBoundedSurface arm (`Builder.cxx:819-831`).
pub fn translate_curve_bounded_surface_for_geometric_set(
    eid: usize,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
    warnings: &mut Vec<String>,
) -> Option<TopoShape> {
    let h = typed.get(&eid)?;
    let cbs = h.as_curve_bounded_surface()?;
    let face = translate_curve_bounded_surface(
        cbs,
        typed,
        factors,
        Some(records),
        None,
        warnings,
    )?;
    Some(face.0)
}
