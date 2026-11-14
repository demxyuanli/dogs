//! `IntPatch_SpecialPoints` — cone apex / sphere pole / UV seam.

use occt_core::gp::GpPnt;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::geom_int::surface_parameters;
use crate::int_tools_wline::PntOn2S;

/// `IntPatch_SpecPntType` (`IntPatch_SpecPntType.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpecPntType {
    /// `IntPatch_SPntNone`
    None,
    /// `IntPatch_SPntPole`
    Pole,
    /// `IntPatch_SPntSeamU`
    SeamU,
    /// `IntPatch_SPntSeamV`
    SeamV,
    /// `IntPatch_SPntSeamUV`
    SeamUv,
    /// `IntPatch_SPntPoleSeamU`
    PoleSeamU,
}

/// `IntPatch_SpecialPoints::AddSingularPole`.
pub fn add_singular_pole(
    s_quad: &dyn Surface,
    s_other: &dyn Surface,
    p_ref: &PntOn2S,
    pnt: &GpPnt,
    reversed: bool,
) -> Option<PntOn2S> {
    match classify_surface(s_quad) {
        SurfaceKind::Cone => {
            let apex = s_quad.d0(0.0, 0.0);
            if pnt.square_distance(&apex) > 1.0e-10 {
                return None;
            }
            let (uq, vq) = surface_parameters(s_quad, &apex)?;
            let (uo, vo) = surface_parameters(s_other, &apex)
                .unwrap_or((p_ref.u2, p_ref.v2));
            Some(pack(apex, uq, vq, uo, vo, reversed))
        }
        SurfaceKind::Sphere => {
            let (_u, v) = surface_parameters(s_quad, pnt)?;
            let pole = std::f64::consts::FRAC_PI_2;
            if (v - pole).abs() > 1.0e-5 && (v + pole).abs() > 1.0e-5 {
                return None;
            }
            let (uo, vo) = surface_parameters(s_other, pnt)
                .unwrap_or((p_ref.u2, p_ref.v2));
            let uref = if reversed { p_ref.u2 } else { p_ref.u1 };
            Some(pack(*pnt, uref, v, uo, vo, reversed))
        }
        _ => None,
    }
}

/// `IntPatch_SpecialPoints::AddCrossUVIsoPoint`.
pub fn add_cross_uv_iso_point(
    s_quad: &dyn Surface,
    s_other: &dyn Surface,
    p_ref: &PntOn2S,
    tol3d: f64,
    reversed: bool,
) -> Option<PntOn2S> {
    if classify_surface(s_quad) != SurfaceKind::Torus {
        return None;
    }
    let (u, v) = surface_parameters(s_quad, &p_ref.p)?;
    let (u0, u1) = s_quad.u_range();
    let (v0, v1) = s_quad.v_range();
    let near_u = near_bound(u, u0, u1);
    let near_v = near_bound(v, v0, v1);
    if !near_u || !near_v {
        return None;
    }
    let p = s_quad.d0(u0, v0);
    if p.distance(&p_ref.p) > tol3d.max(CONFUSION) * 100.0 {
        return None;
    }
    let (uo, vo) = surface_parameters(s_other, &p).unwrap_or((p_ref.u2, p_ref.v2));
    Some(pack(p, u0, v0, uo, vo, reversed))
}

fn near_bound(x: f64, a: f64, b: f64) -> bool {
    (x - a).abs() <= PCONFUSION * 10.0 || (x - b).abs() <= PCONFUSION * 10.0
}

fn pack(p: GpPnt, uq: f64, vq: f64, uo: f64, vo: f64, reversed: bool) -> PntOn2S {
    if reversed {
        PntOn2S {
            p,
            u1: uo,
            v1: vo,
            u2: uq,
            v2: vq,
        }
    } else {
        PntOn2S {
            p,
            u1: uq,
            v1: vq,
            u2: uo,
            v2: vo,
        }
    }
}

/// `IntPatch_SpecialPoints::AddPointOnUorVIso`
/// (`IntPatch_SpecialPoints.cxx:300-350`).
///
/// Unported: needs `FuncPreciseSeam` + `math_FunctionSetRoot`
/// (`IntPatch_SpecialPoints.cxx:317-320`). Returns `None` so
/// `DecomposeResult` keeps the reference point (`ImpPrm.cxx:3481+`).
pub fn add_point_on_u_or_v_iso(
    _s_quad: &dyn Surface,
    _s_other: &dyn Surface,
    _p_ref: &PntOn2S,
    _is_u: bool,
    _iso_parameter: f64,
    _tol: [f64; 3],
    _start: [f64; 3],
    _inf: [f64; 3],
    _sup: [f64; 3],
    _reversed: bool,
) -> Option<PntOn2S> {
    // UNPORTED: IntPatch_SpecialPoints.cxx:300-350 (FuncPreciseSeam).
    None
}

/// `IntPatch_SpecialPoints::ContinueAfterSpecialPoint`
/// (`IntPatch_SpecialPoints.cxx:990-1078`).
///
/// Cone+Pole `ProcessCone` arm (`cxx:1009-1045`) is not ported; the period
/// adjust path (`cxx:1064-1077`) is.
pub fn continue_after_special_point(
    s_quad: &dyn Surface,
    s_other: &dyn Surface,
    ref_pt: &PntOn2S,
    sp_type: SpecPntType,
    tol2d: f64,
    new_point: &mut PntOn2S,
    reversed: bool,
) -> bool {
    if sp_type == SpecPntType::None {
        return false;
    }
    if new_point.is_same(ref_pt, CONFUSION, tol2d) {
        return false;
    }
    if sp_type == SpecPntType::Pole && classify_surface(s_quad) == SurfaceKind::Cone {
        // UNPORTED: ProcessCone path (IntPatch_SpecialPoints.cxx:1009-1045).
        // Fall through to the period adjust shared with every SpecPntType.
    }
    let period = if sp_type == SpecPntType::Pole {
        std::f64::consts::FRAC_PI_2
    } else {
        2.0 * std::f64::consts::PI
    };
    let up = if s_other.is_u_periodic() {
        s_other.u_period()
    } else {
        0.0
    };
    let uq = if s_quad.is_u_periodic() { period } else { 0.0 };
    let vp = if s_other.is_v_periodic() {
        s_other.v_period()
    } else {
        0.0
    };
    let vq = if s_quad.is_v_periodic() { period } else { 0.0 };
    let periods = if reversed {
        [up, vp, uq, vq]
    } else {
        [uq, vq, up, vp]
    };
    adjust_point_and_vertex(ref_pt, &periods, new_point, None);
    true
}

/// `IntPatch_SpecialPoints::AdjustPointAndVertex` (`IntPatch_SpecialPoints.cxx:1082-1128`).
///
/// Adjusts `new_point` UV toward `ref_point` by integer periods; optional vertex
/// parameters mirror the same UV when `vertex` is `Some`.
pub fn adjust_point_and_vertex(
    ref_point: &PntOn2S,
    periods: &[f64; 4],
    new_point: &mut PntOn2S,
    vertex: Option<&mut crate::int_tools_wline::PatchPoint>,
) {
    let mut par = [new_point.u1, new_point.v1, new_point.u2, new_point.v2];
    for i in 0..4 {
        if periods[i] == 0.0 {
            continue;
        }
        let period = periods[i];
        let half = 0.5 * period;
        let ref_par = if i < 2 {
            [ref_point.u1, ref_point.v1]
        } else {
            [ref_point.u2, ref_point.v2]
        };
        let ref_ind = i % 2;
        let mut delta = ref_par[ref_ind] - par[i];
        let incr = if delta >= 0.0 { period } else { -period };
        while delta > half || delta < -half {
            par[i] += incr;
            delta = ref_par[ref_ind] - par[i];
        }
    }
    if let Some(v) = vertex {
        v.set_parameters(par[0], par[1], par[2], par[3]);
    }
    new_point.set_parameters(par[0], par[1], par[2], par[3]);
}
