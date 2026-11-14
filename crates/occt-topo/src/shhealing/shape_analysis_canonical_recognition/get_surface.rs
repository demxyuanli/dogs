//! `GetSurface` overloads (`ShapeAnalysis_CanonicalRecognition.cxx:559-807`).

use std::sync::Arc;

use occt_core::gp::GpAx3;
use occt_core::kernel::geomabs::SurfaceType;
use occt_geom::geom_convert::SurfToAnaSurf;
use occt_geom::Surface;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Shell, TopoShape, Wire};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{edges_of_wire, faces_of};

use super::helpers::{
    compare_surf_params, deviation_surf_params, get_nb_pars_surf, set_surf_params,
};

/// Re-export `GeomConvert_ConvType` for CanonicalRecognition callers.
pub use occt_geom::geom_convert::ConvType;

/// Analytic surface via `GeomConvert_SurfToAnaSurf::ConvertToAnalytical`
/// (`GeomConvert_SurfToAnaSurf.cxx:753-1111`).
pub(crate) fn convert_surf_to_analytical(
    surf: &Arc<dyn Surface>,
    tol: f64,
    conv: ConvType,
    target: SurfaceType,
    gap: &mut f64,
) -> Option<Arc<dyn Surface>> {
    let mut a_conv = SurfToAnaSurf::with_surface(surf.clone());
    a_conv.set_conv_type(conv);
    a_conv.set_target(target);
    let ana = a_conv.convert_to_analytical(tol)?;
    *gap = a_conv.gap();
    Some(ana)
}

/// `GetSurface(Face, ...)` (`cxx:559-591`).
pub(crate) fn get_surface_face(
    face: &Face,
    tol: f64,
    conv: ConvType,
    target: SurfaceType,
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Surface>> {
    *status = 0;
    let Some(a_surf) = BRepTool::face_surface(face) else {
        *status = 1;
        return None;
    };
    let loc = face.0.location().clone();
    let mut world = a_surf;
    if !loc.is_identity() {
        world = Arc::from(world.transformed(&loc.transformation()));
    }
    convert_surf_to_analytical(&world, tol, conv, target, gap)
}

/// `GetSurface(Shell, ...)` (`cxx:595-649`).
pub(crate) fn get_surface_shell(
    shell: &Shell,
    tol: f64,
    conv: ConvType,
    target: SurfaceType,
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Surface>> {
    let faces = faces_of(&shell.0);
    let Some(first) = faces.first() else {
        *status = 1;
        return None;
    };
    let nb = get_nb_pars_surf(target).max(1);
    let mut a_pos1 = GpAx3::default();
    let mut a_params1 = vec![0.0; nb];
    let an_elem = get_surface_face(first, tol, conv, target, gap, status)?;
    if !set_surf_params(target, an_elem.as_ref(), &mut a_pos1, &mut a_params1) {
        *status = 1;
        return None;
    }
    for face in faces.iter().skip(1) {
        let mut a_pos = GpAx3::default();
        let mut a_params = vec![0.0; nb];
        let an_elem1 = get_surface_face(face, tol, conv, target, gap, status)?;
        let _ = set_surf_params(target, an_elem.as_ref(), &mut a_pos, &mut a_params);
        if !compare_surf_params(target, tol, &a_pos1, &a_params1, &a_pos, &a_params) {
            return None;
        }
        let _ = an_elem1;
    }
    Some(an_elem)
}

/// Indexed `BRep_Tool::CurveOnSurface(edge, ..., j)` walk (`cxx:667-695`).
fn edge_pcurve_surfaces(edge: &Edge) -> Vec<(Arc<dyn Surface>, f64)> {
    let mut out = Vec::new();
    for (s, _pc, _f, _l) in GeometryRegistry::global().edge_pcurve_reps(&edge.0) {
        out.push((s, 0.0));
    }
    let _ = ShapeType::Face;
    out
}

/// `GetSurface(Edge, ...)` (`cxx:653-737`).
pub(crate) fn get_surface_edge(
    edge: &Edge,
    tol: f64,
    conv: ConvType,
    target: SurfaceType,
    the_pos: &mut GpAx3,
    the_params: &mut [f64],
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Surface>> {
    let mut a_surfs: Vec<Arc<dyn Surface>> = Vec::new();
    let mut a_gaps: Vec<f64> = Vec::new();
    for (a_surf, _) in edge_pcurve_surfaces(edge) {
        let mut g = 0.0;
        if let Some(ana) = convert_surf_to_analytical(&a_surf, tol, conv, target, &mut g) {
            a_surfs.push(ana);
            a_gaps.push(g);
        }
    }
    if a_surfs.is_empty() {
        *status = 1;
        return None;
    }
    let nb = get_nb_pars_surf(target).max(1);
    let mut a_pos = GpAx3::default();
    let mut a_params = vec![0.0; nb];
    let mut ifit: isize = -1;
    let mut a_min_dev = f64::MAX;
    if a_surfs.len() == 1 {
        ifit = 0;
    } else {
        for (i, s) in a_surfs.iter().enumerate() {
            set_surf_params(target, s.as_ref(), &mut a_pos, &mut a_params);
            let a_dev =
                deviation_surf_params(target, the_pos, the_params, &a_pos, &a_params);
            if a_dev < a_min_dev {
                a_min_dev = a_dev;
                ifit = i as isize;
            }
        }
    }
    if ifit >= 0 {
        let i = ifit as usize;
        set_surf_params(target, a_surfs[i].as_ref(), the_pos, the_params);
        *gap = a_gaps[i];
        Some(a_surfs[i].clone())
    } else {
        *status = 1;
        None
    }
}

/// `GetSurface(Wire, ...)` (`cxx:741-807`).
pub(crate) fn get_surface_wire(
    wire: &Wire,
    tol: f64,
    conv: ConvType,
    target: SurfaceType,
    the_pos: &mut GpAx3,
    the_params: &mut [f64],
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Surface>> {
    let edges = edges_of_wire(wire);
    let Some(an_edge1) = edges.first() else {
        *status = 1;
        return None;
    };
    let mut a_pos1 = *the_pos;
    let a_nb = get_nb_pars_surf(target).max(1);
    let mut a_params1 = the_params[..a_nb.min(the_params.len())].to_vec();
    if a_params1.len() < a_nb {
        a_params1.resize(a_nb, 0.0);
    }
    let mut a_gap1 = 0.0;
    let an_elem1 = get_surface_edge(
        an_edge1,
        tol,
        conv,
        target,
        &mut a_pos1,
        &mut a_params1,
        &mut a_gap1,
        status,
    )?;
    if *status != 0 {
        return None;
    }
    for an_edge in edges.iter().skip(1) {
        let mut a_pos = a_pos1;
        let mut a_params = a_params1.clone();
        let mut a_gap = 0.0;
        let an_elem = get_surface_edge(
            an_edge,
            tol,
            conv,
            target,
            &mut a_pos,
            &mut a_params,
            &mut a_gap,
            status,
        )?;
        if *status != 0 {
            return None;
        }
        if !compare_surf_params(target, tol, &a_pos1, &a_params1, &a_pos, &a_params) {
            return None;
        }
        let _ = (an_elem, a_gap);
    }
    set_surf_params(target, an_elem1.as_ref(), the_pos, the_params);
    *gap = a_gap1;
    Some(an_elem1)
}

/// Dispatch `GetSurface` by shape type for `IsElementarySurf`.
pub(crate) fn get_surface_for_shape(
    shape: &TopoShape,
    tol: f64,
    target: SurfaceType,
    the_pos: &mut GpAx3,
    the_params: &mut [f64],
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Surface>> {
    let conv = ConvType::Target;
    match shape.shape_type() {
        ShapeType::Face => {
            let face = Face::wrap(shape.clone())?;
            get_surface_face(&face, tol, conv, target, gap, status)
        }
        ShapeType::Shell => {
            let shell = Shell::wrap(shape.clone())?;
            get_surface_shell(&shell, tol, conv, target, gap, status)
        }
        ShapeType::Edge => {
            let edge = Edge::wrap(shape.clone())?;
            get_surface_edge(
                &edge, tol, conv, target, the_pos, the_params, gap, status,
            )
        }
        ShapeType::Wire => {
            let wire = Wire::wrap(shape.clone())?;
            get_surface_wire(
                &wire, tol, conv, target, the_pos, the_params, gap, status,
            )
        }
        _ => {
            *status = 1;
            None
        }
    }
}
