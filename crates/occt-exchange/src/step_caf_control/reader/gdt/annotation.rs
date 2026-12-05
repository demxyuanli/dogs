//! `readAnnotationPlane` / `readAnnotation`
//! (`STEPCAFControl_Reader.cxx:2732-2904`).
//!
//! Plane axes and text-attach location from AnnotationPlane / DMIA; PMI
//! tessellation via [`super::read_pmi_presentation`].

use occt_core::gp::dir::DirAxis;
use occt_core::gp::{GpAx2, GpDir, GpPnt};

use crate::step::construct::UnitContext;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};

use super::pmi_presentation::{read_pmi_presentation, PmiPresentation};

/// Resolved annotation presentation for a GDT object (`cxx:2772-2904`).
#[derive(Debug, Clone, Default)]
pub struct AnnotationPresentation {
    pub has_plane: bool,
    pub plane: Option<GpAx2>,
    pub text_attach: Option<GpPnt>,
    pub present_name: Option<String>,
    /// True when DMIA / AnnotationPlane graph was found (`cxx:2802-2804`).
    pub found_link: bool,
    /// `readPMIPresentation` inventory (`cxx:2857`).
    pub pmi: PmiPresentation,
}

/// `readAnnotationPlane` (`cxx:2732-2764`).
pub fn read_annotation_plane(
    idx: &GdtEntityIndex,
    annotation_plane_id: usize,
    length_factor: f64,
) -> Option<GpAx2> {
    let Some(ty) = idx.type_name(annotation_plane_id).map(type_upper) else {
        return None;
    };
    // Direct Axis2Placement3d (`SRWP` items / GISU axis).
    if ty.contains("AXIS2_PLACEMENT") {
        return axis2_from_a2p3d(idx, annotation_plane_id, length_factor);
    }
    // AnnotationPlane.Item (`cxx:2740`) — first shared representation item.
    let item_id = idx
        .shareds_of(annotation_plane_id)
        .iter()
        .copied()
        .find(|&id| {
            idx.type_name(id)
                .map(|t| {
                    let u = type_upper(t);
                    u.contains("PLANE") || u.contains("PLANAR_BOX") || u.contains("AXIS2_PLACEMENT")
                })
                .unwrap_or(false)
        })
        .or_else(|| {
            idx.records.get(&annotation_plane_id).and_then(|r| {
                crate::step::dim_tol::parse_util::opt_ref(r.args.get(1).map(String::as_str))
            })
        })?;

    axis2_from_plane_or_placement(idx, item_id, length_factor)
}

fn axis2_from_plane_or_placement(
    idx: &GdtEntityIndex,
    item_id: usize,
    length_factor: f64,
) -> Option<GpAx2> {
    let ty = idx.type_name(item_id).map(type_upper)?;
    if ty.contains("AXIS2_PLACEMENT") {
        return axis2_from_a2p3d(idx, item_id, length_factor);
    }
    if ty.contains("PLANE") || ty.contains("PLANAR_BOX") {
        // Plane.Position / PlanarBox.Placement -> Axis2Placement3d (`cxx:2747-2755`).
        for &shared in idx.shareds_of(item_id) {
            if idx
                .type_name(shared)
                .map(|t| type_upper(t).contains("AXIS2_PLACEMENT"))
                .unwrap_or(false)
            {
                return axis2_from_a2p3d(idx, shared, length_factor);
            }
        }
        if let Some(rec) = idx.records.get(&item_id) {
            if let Some(pos) =
                crate::step::dim_tol::parse_util::opt_ref(rec.args.get(1).map(String::as_str))
            {
                return axis2_from_a2p3d(idx, pos, length_factor);
            }
        }
    }
    None
}

pub(super) fn axis2_from_a2p3d(idx: &GdtEntityIndex, a2p_id: usize, length_factor: f64) -> Option<GpAx2> {
    // AXIS2_PLACEMENT_3D(name, location, axis, ref_direction)
    let rec = idx.records.get(&a2p_id)?;
    let loc_id = crate::step::dim_tol::parse_util::opt_ref(rec.args.get(1).map(String::as_str))?;
    let loc = cartesian_point(idx, loc_id, length_factor)?;
    let axis_dir = rec
        .args
        .get(2)
        .and_then(|a| crate::step::dim_tol::parse_util::opt_ref(Some(a.as_str())))
        .and_then(|id| direction(idx, id))
        .unwrap_or_else(|| GpDir::from_axis(DirAxis::Z));
    let ref_dir = rec
        .args
        .get(3)
        .and_then(|a| crate::step::dim_tol::parse_util::opt_ref(Some(a.as_str())))
        .and_then(|id| direction(idx, id))
        .unwrap_or_else(|| GpDir::from_axis(DirAxis::X));
    GpAx2::new(loc, axis_dir, ref_dir).ok()
}

pub(super) fn cartesian_point(idx: &GdtEntityIndex, id: usize, length_factor: f64) -> Option<GpPnt> {
    let rec = idx.records.get(&id)?;
    let list = rec.args.get(1).map(String::as_str).unwrap_or("");
    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
    let vals: Vec<f64> = inner
        .split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect();
    if vals.len() >= 3 {
        let f = if length_factor > 0.0 { length_factor } else { 1.0 };
        Some(GpPnt::new(vals[0] * f, vals[1] * f, vals[2] * f))
    } else {
        None
    }
}

fn direction(idx: &GdtEntityIndex, id: usize) -> Option<GpDir> {
    let rec = idx.records.get(&id)?;
    let list = rec.args.get(1).map(String::as_str).unwrap_or("");
    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
    let vals: Vec<f64> = inner
        .split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect();
    if vals.len() >= 3 {
        GpDir::new(vals[0], vals[1], vals[2]).ok()
    } else {
        None
    }
}

/// `readAnnotation` (`cxx:2772-2904`) — DMIA link + AnnotationPlane + PMI presentation.
pub fn read_annotation(
    idx: &GdtEntityIndex,
    gdt_id: usize,
    local_length: f64,
) -> AnnotationPresentation {
    let mut out = AnnotationPresentation::default();

    // Find DraughtingModelItemAssociation with PMI link name (`cxx:2786-2800`).
    let mut dmia_id = None;
    for &sharer in idx.sharings_of(gdt_id) {
        if idx.dmias.contains_key(&sharer)
            || idx.is_kind(sharer, "DRAUGHTING_MODEL_ITEM_ASSOCIATION")
        {
            let name = idx
                .dmias
                .get(&sharer)
                .map(|d| d.name.to_ascii_lowercase())
                .or_else(|| {
                    idx.records.get(&sharer).map(|r| {
                        crate::step::dim_tol::parse_util::req_str(r.args.first().map(String::as_str))
                            .to_ascii_lowercase()
                    })
                })
                .unwrap_or_default();
            if name.contains("pmi representation to presentation link") || name.is_empty() {
                dmia_id = Some(sharer);
                break;
            }
            if dmia_id.is_none() {
                dmia_id = Some(sharer);
            }
        }
    }
    let Some(dmia) = dmia_id else {
        return out;
    };
    out.found_link = true;

    let identified = idx
        .dmias
        .get(&dmia)
        .map(|d| d.identified_item.clone())
        .unwrap_or_else(|| idx.shareds_of(dmia).to_vec());
    if identified.is_empty() {
        return out;
    }
    let dmiae = identified[0];

    // Length factor from draughting model units when present (`cxx:2808-2814`).
    let mut length_factor = local_length;
    if let Some(d) = idx.dmias.get(&dmia) {
        if let Some(repr) = d.used_representation {
            let mut ctx = UnitContext::default();
            if ctx.compute_factors_context(&idx.records, repr, local_length) == 0 && ctx.has_length()
            {
                length_factor = ctx.length_factor();
            }
        }
    }

    // AnnotationPlane sharings of DMIAE (`cxx:2822-2829`).
    let mut plane_ax = None;
    for &sharer in idx.sharings_of(dmiae) {
        if idx
            .type_name(sharer)
            .map(|t| type_upper(t).contains("ANNOTATION_PLANE"))
            .unwrap_or(false)
        {
            plane_ax = read_annotation_plane(idx, sharer, length_factor);
            break;
        }
    }
    if let Some(ax) = plane_ax {
        out.has_plane = true;
        out.text_attach = Some(ax.location());
        out.plane = Some(ax);
    }

    // `readPMIPresentation` (`cxx:2857`) — polyline / tess inventory.
    out.pmi = read_pmi_presentation(&idx.records, dmiae, length_factor);
    if !out.pmi.present_name.is_empty() {
        out.present_name = Some(out.pmi.present_name.clone());
    } else if let Some(rec) = idx.records.get(&dmiae) {
        let n = crate::step::dim_tol::parse_util::req_str(rec.args.first().map(String::as_str));
        if !n.is_empty() {
            out.present_name = Some(n);
        }
    }

    // When a plane exists and presentation did not supply attach geometry,
    // default text attach to the plane location (`cxx:2878-2879`).
    if out.text_attach.is_none() {
        if let Some(ax) = out.plane.as_ref() {
            out.text_attach = Some(ax.location());
        }
    }
    out
}
