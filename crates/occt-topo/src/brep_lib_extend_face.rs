//! `BRepLib::ExtendFace` (`BRepLib.cxx:3127-3295`).

use std::sync::Arc;

use occt_core::precision::Precision;
use occt_geom::geom_lib_extend_surf::extend_surf_by_length;
use occt_geom::surface::Surface;

use crate::abs::Orientation;
use crate::brep_lib_make_face::make_face_uv;
use crate::brep_tool::BRepTool;
use crate::geom_bnd_lib_surface3d::GeomAbsSurfaceType;
use crate::shape::{Face, TopoShape};
use crate::topopebrep::tool::adaptor::SurfaceAdaptor;

/// `BRepLib::ExtendFace` (`cxx:3127-3295`).
pub fn extend_face(
    the_f: &TopoShape,
    the_ext_val: f64,
    the_ext_u_min: bool,
    the_ext_u_max: bool,
    the_ext_v_min: bool,
    the_ext_v_max: bool,
) -> TopoShape {
    let Some(face) = Face::wrap(the_f.clone()) else {
        return the_f.clone();
    };
    // Default Restriction = true (`BRepAdaptor_Surface(F)`).
    let bas = SurfaceAdaptor::of_face_restricted(&face);
    let mut fu_min = bas.first_u_parameter();
    let mut fu_max = bas.last_u_parameter();
    let mut fv_min = bas.first_v_parameter();
    let mut fv_max = bas.last_v_parameter();
    let tol = BRepTool::face_tolerance(&face);

    let a_type = bas.get_type();
    let a_s: Arc<dyn Surface>;

    if matches!(
        a_type,
        GeomAbsSurfaceType::Plane
            | GeomAbsSurfaceType::Sphere
            | GeomAbsSurfaceType::Cylinder
            | GeomAbsSurfaceType::Torus
            | GeomAbsSurfaceType::Cone
    ) {
        let Some(surf) = bas.surface().cloned() else {
            return the_f.clone();
        };
        let (su_min, su_max) = surf.u_range();
        let (sv_min, sv_max) = surf.v_range();

        let is_u_periodic = surf.is_u_periodic();
        let an_u_period = if is_u_periodic { surf.u_period() } else { 0.0 };
        if is_u_periodic {
            let a_delta = fu_max - fu_min;
            fu_min = su_min.max(fu_min + an_u_period * ((su_min - fu_min) / an_u_period).ceil());
            fu_max = fu_min + a_delta;
        }

        let is_v_periodic = surf.is_v_periodic();
        let a_v_period = if is_v_periodic { surf.v_period() } else { 0.0 };
        if is_v_periodic {
            let a_delta = fv_max - fv_min;
            fv_min = sv_min.max(fv_min + a_v_period * ((sv_min - fv_min) / a_v_period).ceil());
            fv_max = fv_min + a_delta;
        }

        let mut an_u_res = 0.0;
        let mut a_v_res = 0.0;
        if the_ext_u_min || the_ext_u_max {
            an_u_res = bas.u_resolution(the_ext_val);
        }
        if the_ext_v_min || the_ext_v_max {
            a_v_res = bas.v_resolution(the_ext_val);
        }

        if the_ext_u_min {
            fu_min = su_min.max(fu_min - an_u_res);
        }
        if the_ext_u_max {
            fu_max = if is_u_periodic {
                fu_min + an_u_period
            } else {
                su_max
            }
            .min(fu_max + an_u_res);
        }
        if the_ext_v_min {
            fv_min = sv_min.max(fv_min - a_v_res);
        }
        if the_ext_v_max {
            fv_max = if is_v_periodic {
                fv_min + a_v_period
            } else {
                sv_max
            }
            .min(fv_max + a_v_res);
        }

        let an_eps = Precision::PCONFUSION;
        if is_u_periodic && (fu_max - fu_min - an_u_period).abs() < an_eps {
            fu_min = su_min;
            fu_max = su_max;
        }
        if is_v_periodic && (fv_max - fv_min - a_v_period).abs() < an_eps {
            fv_min = sv_min;
            fv_max = sv_max;
        }
        a_s = surf;
    } else {
        let Some(surf) = BRepTool::face_surface(&face) else {
            return the_f.clone();
        };
        // BoundedSurface downcast — non-bounded returns the original face.
        if !surf.is_u_closed() && !surf.is_v_closed() {
            // Still may be bounded (BSpline etc.). Proceed; ExtendSurfByLength
            // returns None for non-extendable surfaces.
        }
        let (su_min, su_max) = surf.u_range();
        let (_sv_min, sv_max) = surf.v_range();
        let is_u_closed = surf.is_u_closed();
        let is_v_closed = surf.is_v_closed();

        let mut is_ext_u_min = false;
        let mut is_ext_u_max = false;
        let mut is_ext_v_min = false;
        let mut is_ext_v_max = false;
        let mut cur = surf;

        if the_ext_u_min && !is_u_closed && !Precision::is_infinite(su_min) {
            if let Some(ext) = extend_surf_by_length(&cur, the_ext_val, 1, true, false) {
                cur = ext;
                is_ext_u_min = true;
            }
        }
        if the_ext_u_max && !is_u_closed && !Precision::is_infinite(su_max) {
            if let Some(ext) = extend_surf_by_length(&cur, the_ext_val, 1, true, true) {
                cur = ext;
                is_ext_u_max = true;
            }
        }
        // OCCT uses `aSVMax` for both VMin/VMax infinite guards (`cxx:3255,3261`).
        if the_ext_v_min && !is_v_closed && !Precision::is_infinite(sv_max) {
            if let Some(ext) = extend_surf_by_length(&cur, the_ext_val, 1, false, false) {
                cur = ext;
                is_ext_v_min = true;
            }
        }
        if the_ext_v_max && !is_v_closed && !Precision::is_infinite(sv_max) {
            if let Some(ext) = extend_surf_by_length(&cur, the_ext_val, 1, false, true) {
                cur = ext;
                is_ext_v_max = true;
            }
        }

        let (nsu_min, nsu_max) = cur.u_range();
        let (nsv_min, nsv_max) = cur.v_range();
        if is_ext_u_min {
            fu_min = nsu_min;
        }
        if is_ext_u_max {
            fu_max = nsu_max;
        }
        if is_ext_v_min {
            fv_min = nsv_min;
        }
        if is_ext_v_max {
            fv_max = nsv_max;
        }
        a_s = cur;
    }

    let mut extended = make_face_uv(a_s, fu_min, fu_max, fv_min, fv_max, tol).0;
    if the_f.orientation() == Orientation::Reversed {
        extended.reverse();
    }
    extended
}
