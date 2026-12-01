
use super::*;


use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;
use occt_topo::tgeometry::GeometryRegistry;

use super::super::iges_data_iges_model::EntityData;
use super::super::iges_to_brep_curve_and_surface::Session;
use super::super::iges_to_brep_topo_curve::transfer_curve_on_face;

pub(super) fn transfer_trimmed_surface(session: &mut Session<'_>, index: usize) -> Result<TopoShape, String> {
    // `IGESToBRep_TopoSurface::TransferTrimmedSurface` (`cxx:1219-1376`).
    let (surface, outer, inners) = match &session.model.entity(index)?.data {
        EntityData::Trimmed {
            surface,
            outer,
            inners,
        } => (*surface, *outer, inners.clone()),
        _ => return Err("IGES 144 has no trimmed-surface parameters".into()),
    };
    let basis = transfer_topo_surface(session, surface)?;
    if !basis.is_face() {
        return Err(
            "IGES 144 basis surface is not a face: IGESToBRep_TopoSurface.cxx:1254-1291".into(),
        );
    }
    let surf = GeometryRegistry::global()
        .face_surface(&basis)
        .ok_or_else(|| "IGES 144 basis face has no surface".to_string())?;
    let (trans, u_fact) = uv_map(session, surface, &basis)?;
    // `HasOuterContour` is a non-null outer curve (`IGESGeom_TrimmedSurface.cxx:53-55`).
    // `EmptyCopy` then `TransferCurveOnFace` (`cxx:1304-1319`).
    let mut face = make_face(surf, &[]);
    let mut added = false;
    let mut fallback = false;
    let mut n_inners = 0usize;
    if let Some(outer) = outer {
        // `cxx:1307-1313`: a null contour result is not a transfer failure. The
        // basis face comes back with the natural restriction cleared, "au moins
        // la face avec NaturalRestriction".
        match transfer_curve_on_face(session, outer, &face.0, &trans, u_fact, true) {
            Ok(wire) => {
                TopoBuilder::new().add_wire(&mut face, &wire);
                added = true;
            }
            Err(_) => {
                face = occt_topo::shape::Face(basis.clone());
                GeometryRegistry::global().set_natural_restriction(&face.0, false);
                fallback = true;
            }
        }
    }
    for inner in inners.into_iter().flatten() {
        // `cxx:1316-1319`: the inner result is not inspected, so a failing
        // contour only leaves that wire out.
        if let Ok(wire) = transfer_curve_on_face(session, inner, &face.0, &trans, u_fact, true) {
            TopoBuilder::new().add_wire(&mut face, &wire);
            added = true;
            n_inners += 1;
        }
    }
    if !added && !fallback {
        return Ok(basis);
    }
    if occt_topo::debug_flags::iges_trace() {
        // Diagnostics: which 144 produced which face, and how many contours it
        // carries (`IGESGeom_TrimmedSurface::NbInnerContours`).
        let fb = occt_topo::brep_bnd_lib::shape_bnd_box(&face.0);
        eprintln!(
            "TRIM index={index} basis={surface} outer={} inners={} bbox={:.9} {:.9} {:.9} {:.9} {:.9} {:.9}",
            outer.is_some(),
            n_inners,
            fb.corner_min().x(),
            fb.corner_min().y(),
            fb.corner_min().z(),
            fb.corner_max().x(),
            fb.corner_max().y(),
            fb.corner_max().z()
        );
    }
    apply_trimmed_transform(session, index, &mut face.0)?;
    if occt_topo::debug_flags::iges_trace()
        && face.0.shape_type() != occt_topo::abs::ShapeType::Face
    {
        eprintln!("TRIMX index={index} type={} ", face.0.shape_type() as u8);
    }
    Ok(face.0)
}
