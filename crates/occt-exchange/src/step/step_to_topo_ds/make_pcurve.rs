//! `StepToTopoDS_TranslateEdge::MakePCurve`
//! (`StepToTopoDS_TranslateEdge.cxx:557-587`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Pcurve;
use crate::step::transfer::{parse_ref, parse_ref_list, Record, Resolver};

/// `TranslateEdge::MakePCurve(PCU, ConvSurf, factors)` (`cxx:557-587`).
///
/// Resolves the `DEFINITIONAL_REPRESENTATION` 2d curve, then applies
/// `GeomConvert_Units::DegreeToRadian` on `ConvSurf` (RTS basis when present).
pub fn make_pcurve(
    pcu: &Pcurve,
    conv_surf: &Arc<dyn Surface>,
    factors: &StepDataFactors,
    records: &HashMap<usize, Record>,
) -> Option<Arc<dyn Curve2d>> {
    make_pcurve_by_id(pcu.entity_id, conv_surf, factors, records)
}

/// Same as [`make_pcurve`] keyed by STEP entity id (PCURVE record).
///
/// Compatibility entry point for callers that only hold the record table. The
/// STEP read path must use [`make_pcurve_by_id_in`] with its existing
/// [`Resolver`]: a fresh resolver here re-runs `step_precision` (three full
/// passes over the record table), which dominated the round-trip re-read of a
/// 1.16M-record file at ~31ms per pcurve.
pub fn make_pcurve_by_id(
    pcurve_id: usize,
    conv_surf: &Arc<dyn Surface>,
    factors: &StepDataFactors,
    records: &HashMap<usize, Record>,
) -> Option<Arc<dyn Curve2d>> {
    let mut resolver = Resolver::new(records);
    if factors.length_factor > 0.0 {
        resolver.length_factor = factors.length_factor;
    }
    if factors.plane_angle_factor > 0.0 {
        resolver.plane_angle_factor = factors.plane_angle_factor;
    }
    make_pcurve_by_id_in(&resolver, pcurve_id, conv_surf)
}

/// `MakePCurve` against the caller's transfer resolver: `resolve_curve_2d` /
/// `degree_to_radian` use that resolver's caches and unit factors, matching
/// `StepToTopoDS_TranslateEdge::MakePCurve(PCU, ConvSurf, factors)`
/// (`cxx:557-587`), which never rescans the model.
pub(in crate::step) fn make_pcurve_by_id_in(
    resolver: &Resolver<'_>,
    pcurve_id: usize,
    conv_surf: &Arc<dyn Surface>,
) -> Option<Arc<dyn Curve2d>> {
    let rec = resolver.record(pcurve_id).ok()?;
    if !rec.type_name.eq_ignore_ascii_case("PCURVE") {
        return None;
    }
    // `ReferenceToCurve` (`cxx:563-568`): null DRI → null result.
    let dri = parse_ref(rec.args.get(2)?)?;
    let dri_rec = resolver.record(dri).ok()?;
    if !dri_rec
        .type_name
        .eq_ignore_ascii_case("DEFINITIONAL_REPRESENTATION")
    {
        return None;
    }
    let items = dri_rec
        .args
        .get(1)
        .map(|s| parse_ref_list(s))
        .unwrap_or_default();
    let curve_ref = *items.first()?;
    let (c2d, _) = resolver.resolve_curve_2d(curve_ref).ok()?;

    // `cxx:574-576`: RectangularTrimmedSurface → BasisSurface for units.
    let unit_surf = conv_surf
        .rectangular_trimmed_basis()
        .unwrap_or_else(|| conv_surf.clone());
    Some(resolver.degree_to_radian(c2d, curve_ref, unit_surf.as_ref()))
}
