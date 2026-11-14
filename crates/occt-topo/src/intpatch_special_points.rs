//! `IntPatch_SpecialPoints` — cone apex / sphere pole / UV seam.

use occt_core::elib::clib;
use occt_core::gp::{GpCone, GpPnt, GpVec, GpVec2d, GpXyz};
use occt_core::precision::{CONFUSION, PCONFUSION, SQUARE_CONFUSION};
use occt_geom::Surface;
use occt_math::function_set_root::MathFunctionSetWithDerivatives;
use occt_math::{MathFunctionSetRoot, MathMatrix, MathVector};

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
            let (uo, vo) = surface_parameters(s_other, &apex).unwrap_or((p_ref.u2, p_ref.v2));
            Some(pack(apex, uq, vq, uo, vo, reversed))
        }
        SurfaceKind::Sphere => {
            let (_u, v) = surface_parameters(s_quad, pnt)?;
            let pole = std::f64::consts::FRAC_PI_2;
            if (v - pole).abs() > 1.0e-5 && (v + pole).abs() > 1.0e-5 {
                return None;
            }
            let (uo, vo) = surface_parameters(s_other, pnt).unwrap_or((p_ref.u2, p_ref.v2));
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

/// `IntSurf::SetPeriod` (`IntSurf.cxx:79-87`).
fn set_period(first: &dyn Surface, second: &dyn Surface) -> [f64; 4] {
    [
        if first.is_u_periodic() {
            first.u_period()
        } else {
            0.0
        },
        if first.is_v_periodic() {
            first.v_period()
        } else {
            0.0
        },
        if second.is_u_periodic() {
            second.u_period()
        } else {
            0.0
        },
        if second.is_v_periodic() {
            second.v_period()
        } else {
            0.0
        },
    ]
}

/// `FuncPreciseSeam` (`IntPatch_SpecialPoints.cxx:32-131`).
struct FuncPreciseSeam<'a> {
    q_surf: &'a dyn Surface,
    p_surf: &'a dyn Surface,
    /// `mySeamCoordInd`: 1 for U-seam (V free), 0 for V-seam (U free).
    seam_coord_ind: usize,
    iso_parameter: f64,
}

impl<'a> FuncPreciseSeam<'a> {
    fn new(q_surf: &'a dyn Surface, p_surf: &'a dyn Surface, is_u_seam: bool, iso: f64) -> Self {
        Self {
            q_surf,
            p_surf,
            seam_coord_ind: if is_u_seam { 1 } else { 0 },
            iso_parameter: iso,
        }
    }

    fn quad_uv(&self, x3: f64) -> (f64, f64) {
        let mut uv = [self.iso_parameter, self.iso_parameter];
        uv[self.seam_coord_ind] = x3;
        (uv[0], uv[1])
    }
}

impl MathFunctionSetWithDerivatives for FuncPreciseSeam<'_> {
    fn nb_variables(&self) -> usize {
        3
    }

    fn nb_equations(&self) -> usize {
        3
    }

    fn value(&mut self, x: &MathVector, f: &mut MathVector) -> bool {
        let lower = x.lower();
        let fl = f.lower();
        let (u_q, v_q) = self.quad_uv(x.value(lower + 2));
        let p1 = self.p_surf.d0(x.value(lower), x.value(lower + 1));
        let p2 = self.q_surf.d0(u_q, v_q);
        f.set_value(fl, p1.x() - p2.x());
        f.set_value(fl + 1, p1.y() - p2.y());
        f.set_value(fl + 2, p1.z() - p2.z());
        true
    }

    fn derivatives(&mut self, x: &MathVector, d: &mut MathMatrix) -> bool {
        let lower = x.lower();
        let rd = d.lower_row();
        let cd = d.lower_col();
        let (u_q, v_q) = self.quad_uv(x.value(lower + 2));
        let (_p1, d1u, d1v) = self.p_surf.d1(x.value(lower), x.value(lower + 1));
        let (_p2, d2u, d2v) = self.q_surf.d1(u_q, v_q);
        d.set_value(rd, cd, d1u.x());
        d.set_value(rd + 1, cd, d1u.y());
        d.set_value(rd + 2, cd, d1u.z());
        d.set_value(rd, cd + 1, d1v.x());
        d.set_value(rd + 1, cd + 1, d1v.y());
        d.set_value(rd + 2, cd + 1, d1v.z());
        let d2 = if self.seam_coord_ind == 1 { d2v } else { d2u };
        // `aD2[mySeamCoordInd].Reversed()`
        d.set_value(rd, cd + 2, -d2.x());
        d.set_value(rd + 1, cd + 2, -d2.y());
        d.set_value(rd + 2, cd + 2, -d2.z());
        true
    }

    fn values(&mut self, x: &MathVector, f: &mut MathVector, d: &mut MathMatrix) -> bool {
        if !self.value(x, f) {
            return false;
        }
        self.derivatives(x, d)
    }
}

/// `IntPatch_SpecialPoints::AddPointOnUorVIso`
/// (`IntPatch_SpecialPoints.cxx:300-350`).
pub fn add_point_on_u_or_v_iso(
    s_quad: &dyn Surface,
    s_other: &dyn Surface,
    p_ref: &PntOn2S,
    is_u: bool,
    iso_parameter: f64,
    tol: [f64; 3],
    start: [f64; 3],
    inf: [f64; 3],
    sup: [f64; 3],
    reversed: bool,
) -> Option<PntOn2S> {
    let periods = if reversed {
        set_period(s_other, s_quad)
    } else {
        set_period(s_quad, s_other)
    };

    let mut func = FuncPreciseSeam::new(s_quad, s_other, is_u, iso_parameter);
    let mut toler = MathVector::new(1, 3);
    toler.set_value(1, tol[0]);
    toler.set_value(2, tol[1]);
    toler.set_value(3, tol[2]);
    let mut init = MathVector::new(1, 3);
    init.set_value(1, start[0]);
    init.set_value(2, start[1]);
    init.set_value(3, start[2]);
    let mut binf = MathVector::new(1, 3);
    binf.set_value(1, inf[0]);
    binf.set_value(2, inf[1]);
    binf.set_value(3, inf[2]);
    let mut bsup = MathVector::new(1, 3);
    bsup.set_value(1, sup[0]);
    bsup.set_value(2, sup[1]);
    bsup.set_value(3, sup[2]);

    let mut solver = MathFunctionSetRoot::new(&func, &toler, 100);
    solver.perform_with_bounds(&mut func, &init, &binf, &bsup, false);
    if !solver.is_done() {
        return None;
    }
    let roots = solver.root();
    let a_u0 = roots.value(1);
    let a_v0 = roots.value(2);
    let a_uquad = if is_u { 0.0 } else { roots.value(3) };
    let a_vquad = if is_u { roots.value(3) } else { 0.0 };
    let p_quad = s_quad.d0(a_uquad, a_vquad);
    let p0 = s_other.d0(a_u0, a_v0);
    let mid = GpPnt::new(
        0.5 * (p0.x() + p_quad.x()),
        0.5 * (p0.y() + p_quad.y()),
        0.5 * (p0.z() + p_quad.z()),
    );
    let mut added = if reversed {
        PntOn2S {
            p: mid,
            u1: a_u0,
            v1: a_v0,
            u2: a_uquad,
            v2: a_vquad,
        }
    } else {
        PntOn2S {
            p: mid,
            u1: a_uquad,
            v1: a_vquad,
            u2: a_u0,
            v2: a_v0,
        }
    };
    adjust_point_and_vertex(p_ref, &periods, &mut added, None);
    Some(added)
}

/// `GetTangent` (`IntPatch_SpecialPoints.cxx:138-148`).
fn get_tangent(cone_semi_angle: f64, parameter: f64) -> GpXyz {
    let w2 = parameter * parameter;
    let cos_un = (1.0 - w2) / (1.0 + w2);
    let sin_un = 2.0 * parameter / (1.0 + w2);
    let tan_a = cone_semi_angle.tan();
    GpXyz::new(tan_a * cos_un, tan_a * sin_un, 1.0)
}

/// `IntPatch_SpecialPoints::GetTangentToIntLineForCone`
/// (`IntPatch_SpecialPoints.cxx:749-798`).
fn get_tangent_to_int_line_for_cone(
    cone_semi_angle: f64,
    pln_normal: &GpXyz,
    result: &mut [GpXyz; 2],
) -> i32 {
    // `Epsilon(1.0)` (`Standard_Real.hxx:242-246`).
    let null_tol = {
        let v = 1.0f64;
        f64::from_bits(v.to_bits() + 1) - v
    };
    let tan_a = cone_semi_angle.tan();
    let a_a = pln_normal.z() / tan_a - pln_normal.x();
    let a_b = pln_normal.y();
    let a_c = pln_normal.z() / tan_a + pln_normal.x();

    if a_a.abs() < null_tol {
        if a_b.abs() > null_tol {
            result[0] = get_tangent(cone_semi_angle, -a_c / (a_b + a_b));
            return 1;
        }
        return 0;
    }

    let mut a_discr = pln_normal.z() / cone_semi_angle.sin();
    a_discr = 1.0 - a_discr * a_discr;

    if a_discr.abs() < null_tol {
        result[0] = get_tangent(cone_semi_angle, -a_b / a_a);
        return 1;
    } else if a_discr > 0.0 {
        let a_rd = a_discr.sqrt();
        result[0] = get_tangent(cone_semi_angle, (-a_b + a_rd) / a_a);
        result[1] = get_tangent(cone_semi_angle, (-a_b - a_rd) / a_a);
        return 2;
    }
    0
}

/// `IntPatch_SpecialPoints::ProcessCone` (`IntPatch_SpecialPoints.cxx:589-719`).
fn process_cone(
    pt_iso: &PntOn2S,
    du_of_p: &GpVec,
    dv_of_p: &GpVec,
    cone: &GpCone,
    is_reversed: bool,
    u_quad: &mut f64,
) -> bool {
    let mut is_iso_choosen = false;
    let tg_plane_z = *du_of_p.crossed(dv_of_p).xyz();
    let sq_mod_tg = tg_plane_z.square_modulus();
    if sq_mod_tg < SQUARE_CONFUSION {
        is_iso_choosen = true;
    }

    let mut tg_iline = [GpXyz::new(0.0, 0.0, 0.0), GpXyz::new(0.0, 0.0, 0.0)];
    let nb_tangent = if !is_iso_choosen {
        let n = tg_plane_z.divided(sq_mod_tg.sqrt());
        get_tangent_to_int_line_for_cone(cone.semi_angle(), &n, &mut tg_iline)
    } else {
        0
    };

    if nb_tangent == 0 {
        is_iso_choosen = true;
    } else {
        let period = std::f64::consts::PI + std::f64::consts::PI;
        let (mut a_u_iso, _a_v_iso) = if is_reversed {
            pt_iso.parameters_on_s2()
        } else {
            pt_iso.parameters_on_s1()
        };
        a_u_iso = clib::in_period(a_u_iso, 0.0, period);

        let mut a_min_delta = f64::MAX;
        for an_idx in 0..nb_tangent as usize {
            let mut a_vec_cs = GpVec2d::new(tg_iline[an_idx].x(), tg_iline[an_idx].y());
            let sq_mod = a_vec_cs.square_magnitude();
            if sq_mod < SQUARE_CONFUSION {
                is_iso_choosen = true;
                break;
            }
            a_vec_cs = a_vec_cs.divided(sq_mod.sqrt());

            let mut an_uq = if a_vec_cs.x().abs() < a_vec_cs.y().abs() {
                a_vec_cs.x().abs().acos()
            } else {
                a_vec_cs.y().abs().asin()
            };

            if a_vec_cs.y() < 0.0 {
                if a_vec_cs.x() > 0.0 {
                    an_uq = -an_uq;
                } else {
                    an_uq += std::f64::consts::PI;
                }
            } else if a_vec_cs.x() < 0.0 {
                an_uq = std::f64::consts::PI - an_uq;
            }

            an_uq = clib::in_period(an_uq, 0.0, period);
            let mut a_delta = (an_uq - a_u_iso).abs();
            if a_delta > std::f64::consts::PI {
                a_delta = period - a_delta;
            }
            if a_delta < a_min_delta {
                a_min_delta = a_delta;
                *u_quad = an_uq;
            }
        }
    }

    if is_iso_choosen {
        let (a_u_iso, _a_v_iso) = if is_reversed {
            pt_iso.parameters_on_s2()
        } else {
            pt_iso.parameters_on_s1()
        };
        *u_quad = a_u_iso;
        return true;
    }
    true
}

/// `IntPatch_SpecialPoints::ContinueAfterSpecialPoint`
/// (`IntPatch_SpecialPoints.cxx:990-1078`).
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
        // `cxx:1009-1045`: ProcessCone path.
        let (a_u0, a_v0, mut a_uquad, a_vquad) = if reversed {
            let (u0, v0, uq, vq) = new_point.parameters();
            (u0, v0, uq, vq)
        } else {
            let (uq, vq, u0, v0) = new_point.parameters();
            (u0, v0, uq, vq)
        };
        let (_p_temp, mut a_vec_du, mut a_vec_dv) = s_other.d1(a_u0, a_v0);
        if let Some(cone) = s_quad.gp_cone() {
            // Transforms parametric surface derivatives into the cone frame
            // (`cxx:1034-1039`).
            let mut tr = occt_core::gp::GpTrsf::default();
            tr.set_transformation(&cone.position());
            a_vec_du.transform(&tr);
            a_vec_dv.transform(&tr);
            let _ = process_cone(ref_pt, &a_vec_du, &a_vec_dv, &cone, reversed, &mut a_uquad);
            new_point.set_uv_on(!reversed, a_uquad, a_vquad);
        }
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
