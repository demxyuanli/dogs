//! ImpPrm seam/boundary helpers.
//! Source: `IntPatch_ImpPrmIntersection.cxx:1968-3137`.

use occt_core::gp::{GpPnt, GpPnt2d};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::fclass2d::FaceState;
use crate::geom_int::TopolTool;
use crate::int_tools_wline::{PatchPoint, PntOn2S};
use crate::intpatch::impimp::ImplicitQuad;

/// `AdjustUFirst` (IntPatch_ImpPrmIntersection.cxx:1968-2054).
pub(crate) fn adjust_u_first(u1: f64, u2: f64) -> f64 {
    let dbl_pi = 2.0 * std::f64::consts::PI;
    let mut u = u1;

    if u1 > 0.0 && u1 < dbl_pi {
        return u;
    }

    if u1 == 0.0 || u1.abs() <= 1.0e-9 {
        if u2 > 0.0 && u2 < dbl_pi {
            return if u2 < (dbl_pi - u2) { 0.0 } else { dbl_pi };
        }
        let mut uu = u2;
        if u2 > dbl_pi {
            while uu > dbl_pi {
                uu -= dbl_pi;
            }
        } else {
            while uu < 0.0 {
                uu += dbl_pi;
            }
        }
        return if uu < (dbl_pi - uu) { 0.0 } else { dbl_pi };
    }

    if u1 == dbl_pi || (dbl_pi - u1.abs()).abs() <= 1.0e-9 {
        if u2 > 0.0 && u2 < dbl_pi {
            return if u2 < (dbl_pi - u2) { 0.0 } else { dbl_pi };
        }
        let mut uu = u2;
        if u2 > dbl_pi {
            while uu > dbl_pi {
                uu -= dbl_pi;
            }
        } else {
            while uu < 0.0 {
                uu += dbl_pi;
            }
        }
        return if uu < (dbl_pi - uu) { 0.0 } else { dbl_pi };
    }

    if u1 < 0.0 {
        while u < 0.0 {
            u += dbl_pi;
        }
    }
    if u1 > dbl_pi {
        while u > dbl_pi {
            u -= dbl_pi;
        }
    }
    u
}

/// `GetVertices` (cxx:2057-2142).
pub(crate) fn get_vertices(vertices: &[PatchPoint], tol3d: f64, tol2d: f64) -> Vec<PntOn2S> {
    let nb = vertices.len();
    let mut marks = vec![0i32; nb];
    for i in 0..nb {
        if marks[i] == -1 {
            continue;
        }
        let pi = &vertices[i];
        for k in (i + 1)..nb {
            if marks[k] == -1 {
                continue;
            }
            let pk = &vertices[k];
            if pi.p.distance(&pk.p) <= tol3d {
                let (u1, v1) = pi.parameters_on_s1();
                let (u2, v2) = pk.parameters_on_s1();
                let same_u1 = (u1 - u2).abs() <= tol2d;
                let same_v1 = (v1 - v2).abs() <= tol2d;
                let (u1, v1) = pi.parameters_on_s2();
                let (u2, v2) = pk.parameters_on_s2();
                let same_u2 = (u1 - u2).abs() <= tol2d;
                let same_v2 = (v1 - v2).abs() <= tol2d;
                if same_u1 && same_v1 && same_u2 && same_v2 {
                    marks[k] = -1;
                }
            }
        }
    }
    let mut out = Vec::new();
    for i in 0..nb {
        if marks[i] != -1 {
            out.push(vertices[i].pnt_on_2s());
        }
    }
    out
}

/// `SearchVertices` (cxx:2144-2165). `p_types[0]` unused; indices 1-based.
pub(crate) fn search_vertices(line: &[PntOn2S], vertices: &[PntOn2S], p_types: &mut [i32]) {
    let nbp = line.len();
    for ip in 1..=nbp {
        let a_p = &line[ip - 1];
        let mut ty = 0i32;
        for (iv, a_v) in vertices.iter().enumerate() {
            if a_p.is_same(a_v, CONFUSION, PCONFUSION) {
                ty = (iv + 1) as i32;
                break;
            }
        }
        p_types[ip] = ty;
    }
}

/// `IsSeamParameter` (cxx:2167-2170).
#[inline]
pub(crate) fn is_seam_parameter(u: f64, tol2d: f64) -> bool {
    u.abs() <= tol2d || (2.0 * std::f64::consts::PI - u).abs() <= tol2d
}

/// `AdjustU` (cxx:2172-2193).
#[inline]
pub(crate) fn adjust_u(u_in: f64) -> f64 {
    let dbl_pi = 2.0 * std::f64::consts::PI;
    let mut u = u_in;
    if u < 0.0 || u > dbl_pi {
        if u < 0.0 {
            while u < 0.0 {
                u += dbl_pi;
            }
        } else {
            while u > dbl_pi {
                u -= dbl_pi;
            }
        }
    }
    u
}

/// `Correct2DBounds` (cxx:2195-2224).
fn correct_2d_bounds(uf: f64, ul: f64, vf: f64, vl: f64, tol2d: f64, u: &mut f64, v: &mut f64) {
    const EPS: f64 = 1.0e-16;
    let d_uf = (*u - uf).abs();
    let d_ul = (*u - ul).abs();
    let d_vf = (*v - vf).abs();
    let d_vl = (*v - vl).abs();
    if d_uf <= tol2d && d_uf > EPS {
        *u = uf;
    }
    if d_ul <= tol2d && d_ul > EPS {
        *u = ul;
    }
    if d_vf <= tol2d && d_vf > EPS {
        *v = vf;
    }
    if d_vl <= tol2d && d_vl > EPS {
        *v = vl;
    }
}

/// `AdjustLine` (cxx:2226-2255).
pub(crate) fn adjust_line(line: &mut [PntOn2S], is_reversed: bool, q_surf: &dyn Surface, tol2d: f64) {
    let (uf, ul) = q_surf.u_range();
    let (vf, vl) = q_surf.v_range();
    for p in line.iter_mut() {
        if is_reversed {
            let (mut u, mut v) = p.parameters_on_s2();
            u = adjust_u(u);
            correct_2d_bounds(uf, ul, vf, vl, tol2d, &mut u, &mut v);
            p.set_uv_on(false, u, v);
        } else {
            let (mut u, mut v) = p.parameters_on_s1();
            u = adjust_u(u);
            correct_2d_bounds(uf, ul, vf, vl, tol2d, &mut u, &mut v);
            p.set_uv_on(true, u, v);
        }
    }
}

/// `InsertSeamVertices` (cxx:2257-2397).
pub(crate) fn insert_seam_vertices(
    line: &mut Vec<PntOn2S>,
    is_reversed: bool,
    vertices: &mut Vec<PntOn2S>,
    p_types: &[i32],
    tol2d: f64,
) -> bool {
    let nbp = line.len();
    for ip in 1..=nbp {
        let ipt = p_types[ip];
        if ipt == 0 {
            continue;
        }
        let a_p = line[ip - 1];
        let (mut u, v) = if is_reversed {
            a_p.parameters_on_s2()
        } else {
            a_p.parameters_on_s1()
        };
        u = adjust_u(u);
        if !is_seam_parameter(u, tol2d) {
            continue;
        }
        if ip == 1 || ip == nbp {
            let ipp = if ip == 1 { ip + 1 } else { ip - 1 };
            let (u1, _v1) = if is_reversed {
                line[ipp - 1].parameters_on_s2()
            } else {
                line[ipp - 1].parameters_on_s1()
            };
            let adj = adjust_u_first(u, u1);
            if (adj - u).abs() >= 1.5 * std::f64::consts::PI {
                if is_reversed {
                    let (u2, v2) = line[ip - 1].parameters_on_s1();
                    line[ip - 1].set_uv_on(false, adj, v);
                    line[ip - 1].set_uv_on(true, u2, v2);
                } else {
                    let (u2, v2) = line[ip - 1].parameters_on_s2();
                    line[ip - 1].set_uv_on(true, adj, v);
                    line[ip - 1].set_uv_on(false, u2, v2);
                }
            }
        } else {
            let ipp = ip - 1;
            let ipn = ip + 1;
            let (mut u1, _v1) = if is_reversed {
                line[ipp - 1].parameters_on_s2()
            } else {
                line[ipp - 1].parameters_on_s1()
            };
            let (mut u2, _v2) = if is_reversed {
                line[ipn - 1].parameters_on_s2()
            } else {
                line[ipn - 1].parameters_on_s1()
            };
            u1 = adjust_u(u1);
            u2 = adjust_u(u2);
            let pnear_zero = u1.abs() < (2.0 * std::f64::consts::PI - u1).abs();
            let cnear_zero = u.abs() < (2.0 * std::f64::consts::PI - u).abs();
            if pnear_zero == cnear_zero {
                if !is_seam_parameter(u2, tol2d) && !is_seam_parameter(u1, tol2d) {
                    let n_u = if cnear_zero {
                        2.0 * std::f64::consts::PI
                    } else {
                        0.0
                    };
                    let mut n_p = a_p;
                    n_p.set_point(a_p.value());
                    if is_reversed {
                        let (u3, v3) = line[ip - 1].parameters_on_s1();
                        n_p.set_uv_on(false, n_u, v);
                        n_p.set_uv_on(true, u3, v3);
                    } else {
                        let (u3, v3) = line[ip - 1].parameters_on_s2();
                        n_p.set_uv_on(true, n_u, v);
                        n_p.set_uv_on(false, u3, v3);
                    }
                    line.insert(ipn - 1, n_p);
                    vertices.push(n_p);
                    return true;
                }
            } else if !is_seam_parameter(u2, tol2d) && !is_seam_parameter(u1, tol2d) {
                let n_u = if cnear_zero {
                    2.0 * std::f64::consts::PI
                } else {
                    0.0
                };
                let mut n_p = a_p;
                n_p.set_point(a_p.value());
                if is_reversed {
                    let (u3, v3) = line[ip - 1].parameters_on_s1();
                    n_p.set_uv_on(false, n_u, v);
                    n_p.set_uv_on(true, u3, v3);
                } else {
                    let (u3, v3) = line[ip - 1].parameters_on_s2();
                    n_p.set_uv_on(true, n_u, v);
                    n_p.set_uv_on(false, u3, v3);
                }
                line.insert(ip - 1, n_p);
                vertices.push(n_p);
                return true;
            }
        }
    }
    false
}

/// `ToSmooth` (cxx:2399-2525).
pub(crate) fn to_smooth(
    line: &mut [PntOn2S],
    is_reversed: bool,
    quad: &ImplicitQuad,
    is_first: bool,
    d3d: &mut f64,
) {
    if line.len() <= 10 {
        return;
    }
    *d3d = 0.0;
    let mut nb_test = line.len() / 5;
    if nb_test < 5 {
        nb_test = 5;
    }
    let startp = if is_first {
        2
    } else {
        line.len() - nb_test - 2
    };
    let mut ddu = 0.0;
    for ip in startp..=nb_test {
        if ip == 0 || ip >= line.len() {
            continue;
        }
        let (uc, _vc) = if is_reversed {
            line[ip - 1].parameters_on_s2()
        } else {
            line[ip - 1].parameters_on_s1()
        };
        if ip >= line.len() {
            break;
        }
        let (un, _vn) = if is_reversed {
            line[ip].parameters_on_s2()
        } else {
            line[ip].parameters_on_s1()
        };
        ddu += (uc.abs() - un.abs()).abs();
        if ip > startp && ip >= 2 {
            let dp = line[ip - 1].value().distance(&line[ip - 2].value());
            *d3d += dp;
        }
    }
    ddu /= nb_test as f64 + 1.0;
    *d3d /= nb_test as f64 + 1.0;

    let index1 = if is_first { 1 } else { line.len() };
    let index2 = if is_first { 2 } else { line.len() - 1 };
    let index3 = if is_first { 3 } else { line.len() - 2 };
    if index1 == 0 || index2 == 0 || index3 == 0 || index1 > line.len() || index2 > line.len()
        || index3 > line.len()
    {
        return;
    }

    let mut do_u = false;
    let (mut u1, v1) = if is_reversed {
        line[index1 - 1].parameters_on_s2()
    } else {
        line[index1 - 1].parameters_on_s1()
    };
    let (u2, _v2) = if is_reversed {
        line[index2 - 1].parameters_on_s2()
    } else {
        line[index2 - 1].parameters_on_s1()
    };
    let (u3, _v3) = if is_reversed {
        line[index3 - 1].parameters_on_s2()
    } else {
        line[index3 - 1].parameters_on_s1()
    };

    if matches!(quad, ImplicitQuad::Sphere(_)) {
        if (u1.abs() - u2.abs()).abs() > (std::f64::consts::PI / 16.0) {
            do_u = true;
        }
        if do_u && (u1.abs() <= 1.0e-9 || (u1 - 2.0 * std::f64::consts::PI).abs() <= 1.0e-9) {
            let half = std::f64::consts::FRAC_PI_2;
            if (v1 - half).abs() <= 1.0e-9 || (v1 + half).abs() <= 1.0e-9 {
            } else {
                do_u = false;
            }
        }
    }

    if let ImplicitQuad::Cone(co) = quad {
        let apex = co.apex();
        let (_uapx, vapx) = quad.parameters(&apex);
        if (u1.abs() - u2.abs()).abs() > std::f64::consts::PI / 32.0 {
            do_u = true;
        }
        if do_u && (u1.abs() <= 1.0e-9 || (u1 - 2.0 * std::f64::consts::PI).abs() <= 1.0e-9) {
            if (v1 - vapx).abs() <= 1.0e-9 {
            } else {
                do_u = false;
            }
        }
    }

    if do_u {
        let du = (ddu / 10.0).min(5.0e-8);
        let u = if u2 > u3 { u2 + du } else { u2 - du };
        if is_reversed {
            line[index1 - 1].set_uv_on(false, u, v1);
        } else {
            line[index1 - 1].set_uv_on(true, u, v1);
        }
        u1 = u;
        let _ = u1;
    }
}

/// `TestMiddleOnPrm` (cxx:2527-2554).
fn test_middle_on_prm(
    a_p: &PntOn2S,
    a_v: &PntOn2S,
    is_reversed: bool,
    arc_tol: f64,
    p_domain: &TopolTool,
) -> bool {
    let (up, vp, uv, vv) = if is_reversed {
        let (a, b) = a_p.parameters_on_s1();
        let (c, d) = a_v.parameters_on_s1();
        (a, b, c, d)
    } else {
        let (a, b) = a_p.parameters_on_s2();
        let (c, d) = a_v.parameters_on_s2();
        (a, b, c, d)
    };
    let um = (up + uv) * 0.5;
    let vm = (vp + vv) * 0.5;
    let pos = p_domain.classify(GpPnt2d::new(um, vm), arc_tol);
    matches!(pos, FaceState::On | FaceState::In)
}

/// `VerifyVertices` (cxx:2556-2824).
pub(crate) fn verify_vertices(
    line: &mut [PntOn2S],
    is_reversed: bool,
    vertices: &mut [PntOn2S],
    tol2d: f64,
    arc_tol: f64,
    p_domain: &TopolTool,
) -> (PntOn2S, bool, PntOn2S, bool) {
    let nbp = line.len();
    let nbv = vertices.len();
    let mut f_index_same = 0i32;
    let mut f_index_near = 0i32;
    let mut l_index_same = 0i32;
    let mut l_index_near = 0i32;
    let a_pf = line[0];
    let a_pl = line[nbp - 1];
    let (uf, vf) = if is_reversed {
        a_pf.parameters_on_s2()
    } else {
        a_pf.parameters_on_s1()
    };
    let (ul, vl) = if is_reversed {
        a_pl.parameters_on_s2()
    } else {
        a_pl.parameters_on_s1()
    };
    let a2d_pf = GpPnt2d::new(uf, vf);
    let a2d_pl = GpPnt2d::new(ul, vl);
    let mut dist_min_f = 1.0e100;
    let mut dist_min_l = 1.0e100;
    let mut f_conjugated = 0i32;
    let mut l_conjugated = 0i32;

    for iv in 1..=nbv {
        let (mut uv, vv) = if is_reversed {
            vertices[iv - 1].parameters_on_s2()
        } else {
            vertices[iv - 1].parameters_on_s1()
        };
        uv = adjust_u(uv);
        if is_reversed {
            vertices[iv - 1].set_uv_on(false, uv, vv);
        } else {
            vertices[iv - 1].set_uv_on(true, uv, vv);
        }
    }

    for iv in 1..=nbv {
        let a_v = vertices[iv - 1];
        if a_pf.is_same(&a_v, CONFUSION, PCONFUSION) {
            f_index_same = iv as i32;
            break;
        }
        let (uv, vv) = if is_reversed {
            a_v.parameters_on_s2()
        } else {
            a_v.parameters_on_s1()
        };
        let a2d_v = GpPnt2d::new(uv, vv);
        let dist = a2d_v.distance(&a2d_pf);
        if dist < dist_min_f {
            dist_min_f = dist;
            f_index_near = iv as i32;
            if f_conjugated != 0 {
                f_conjugated = 0;
            }
        }
        if is_seam_parameter(uv, tol2d) {
            let ucv = if uv.abs() < (2.0 * std::f64::consts::PI - uv).abs() {
                2.0 * std::f64::consts::PI
            } else {
                0.0
            };
            let a2d_cv = GpPnt2d::new(ucv, vv);
            let c_dist = a2d_cv.distance(&a2d_pf);
            if c_dist < dist_min_f {
                dist_min_f = c_dist;
                f_conjugated = iv as i32;
                f_index_near = iv as i32;
            }
        }
    }

    for iv in 1..=nbv {
        let a_v = vertices[iv - 1];
        if a_pl.is_same(&a_v, CONFUSION, PCONFUSION) {
            l_index_same = iv as i32;
            break;
        }
        let (uv, vv) = if is_reversed {
            a_v.parameters_on_s2()
        } else {
            a_v.parameters_on_s1()
        };
        let a2d_v = GpPnt2d::new(uv, vv);
        let dist = a2d_v.distance(&a2d_pl);
        if dist < dist_min_l {
            dist_min_l = dist;
            l_index_near = iv as i32;
            if l_conjugated != 0 {
                l_conjugated = 0;
            }
        }
        if is_seam_parameter(uv, tol2d) {
            let ucv = if uv.abs() < (2.0 * std::f64::consts::PI - uv).abs() {
                2.0 * std::f64::consts::PI
            } else {
                0.0
            };
            let a2d_cv = GpPnt2d::new(ucv, vv);
            let c_dist = a2d_cv.distance(&a2d_pl);
            if c_dist < dist_min_l {
                dist_min_l = c_dist;
                l_conjugated = iv as i32;
                l_index_near = iv as i32;
            }
        }
    }

    let mut add_first = false;
    let mut add_last = false;
    let mut vrt_f = PntOn2S {
        p: GpPnt::new(0.0, 0.0, 0.0),
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
    };
    let mut vrt_l = vrt_f;

    if f_index_same == 0 && f_index_near != 0 {
        let a_v = vertices[(f_index_near - 1) as usize];
        let (uv, vv) = if is_reversed {
            a_v.parameters_on_s2()
        } else {
            a_v.parameters_on_s1()
        };
        if is_seam_parameter(uv, tol2d) {
            let ucv = if uv.abs() < (2.0 * std::f64::consts::PI - uv).abs() {
                2.0 * std::f64::consts::PI
            } else {
                0.0
            };
            if test_middle_on_prm(&a_pf, &a_v, is_reversed, arc_tol, p_domain) {
                vrt_f.set_point(a_v.value());
                if is_reversed {
                    let (u2, v2) = a_v.parameters_on_s1();
                    vrt_f.set_uv_on(true, u2, v2);
                    if f_conjugated == 0 {
                        vrt_f.set_uv_on(false, uv, vv);
                    } else {
                        vrt_f.set_uv_on(false, ucv, vv);
                    }
                } else {
                    let (u2, v2) = a_v.parameters_on_s2();
                    vrt_f.set_uv_on(false, u2, v2);
                    if f_conjugated == 0 {
                        vrt_f.set_uv_on(true, uv, vv);
                    } else {
                        vrt_f.set_uv_on(true, ucv, vv);
                    }
                }
                let dist3d = vrt_f.value().distance(&a_pf.value());
                if dist3d > 1.5e-7 && dist_min_f > tol2d {
                    add_first = true;
                }
            }
        }
    }

    if l_index_same == 0 && l_index_near != 0 {
        let a_v = vertices[(l_index_near - 1) as usize];
        let (uv, vv) = if is_reversed {
            a_v.parameters_on_s2()
        } else {
            a_v.parameters_on_s1()
        };
        if is_seam_parameter(uv, tol2d) {
            let ucv = if uv.abs() < (2.0 * std::f64::consts::PI - uv).abs() {
                2.0 * std::f64::consts::PI
            } else {
                0.0
            };
            if test_middle_on_prm(&a_pl, &a_v, is_reversed, arc_tol, p_domain) {
                vrt_l.set_point(a_v.value());
                if is_reversed {
                    let (u2, v2) = a_v.parameters_on_s1();
                    vrt_l.set_uv_on(true, u2, v2);
                    if l_conjugated == 0 {
                        vrt_l.set_uv_on(false, uv, vv);
                    } else {
                        vrt_l.set_uv_on(false, ucv, vv);
                    }
                } else {
                    let (u2, v2) = a_v.parameters_on_s2();
                    vrt_l.set_uv_on(false, u2, v2);
                    if l_conjugated == 0 {
                        vrt_l.set_uv_on(true, uv, vv);
                    } else {
                        vrt_l.set_uv_on(true, ucv, vv);
                    }
                }
                let dist3d = vrt_l.value().distance(&a_pl.value());
                if dist3d > 1.5e-7 && dist_min_l > tol2d {
                    add_last = true;
                }
            }
        }
    }

    (vrt_f, add_first, vrt_l, add_last)
}

/// `AddVertices` (cxx:2826-2854).
pub(crate) fn add_vertices(
    line: &mut Vec<PntOn2S>,
    vrt_f: &PntOn2S,
    add_first: bool,
    vrt_l: &PntOn2S,
    add_last: bool,
    d3df: f64,
    d3dl: f64,
) -> bool {
    let mut result = false;
    if add_first {
        let df = line[0].value().distance(&vrt_f.value());
        if (d3df * 2.0) > df && df > 1.5e-7 {
            line.insert(0, *vrt_f);
            result = true;
        }
    }
    if add_last {
        let dl = line[line.len() - 1].value().distance(&vrt_l.value());
        if (d3dl * 2.0) > dl && dl > 1.5e-7 {
            line.push(*vrt_l);
            result = true;
        }
    }
    result
}

/// `PutIntVertices` (cxx:2856-2920) — walking / restriction share PatchPoint vertices.
pub(crate) fn put_int_vertices(
    is_rline: bool,
    arc: Option<&crate::geom_int::RestrictionArc>,
    is_reversed: bool,
    result: &[PntOn2S],
    vertices: &[PntOn2S],
    arc_tol: f64,
    out_vertices: &mut Vec<PatchPoint>,
) {
    let nbp = result.len();
    let _nbv = vertices.len();
    if nbp < 3 {
        return;
    }
    for ip in 2..=(nbp - 1) {
        let a_p = &result[ip - 1];
        for a_v in vertices {
            if a_p.is_same(a_v, CONFUSION, PCONFUSION) {
                let a_pnt = result[ip - 1].value();
                let (u1, v1, u2, v2) = result[ip - 1].parameters();
                let mut the_pnt = PatchPoint::new(a_pnt, 0.0, u1, v1, u2, v2);
                the_pnt.set_value(a_pnt, arc_tol, false);
                the_pnt.set_parameters(u1, v1, u2, v2);
                let mut a_param = ip as f64;
                if is_rline {
                    if let Some(arc) = arc {
                        let a_p_surf = if is_reversed {
                            GpPnt2d::new(u1, v1)
                        } else {
                            GpPnt2d::new(u2, v2)
                        };
                        a_param = arc.project_uv(a_p_surf).0;
                    }
                }
                the_pnt.set_parameter(a_param);
                out_vertices.push(the_pnt);
            }
        }
    }
}

/// `HasInternals` (cxx:2922-2953).
pub(crate) fn has_internals(line: &[PntOn2S], vertices: &[PntOn2S]) -> bool {
    let nbp = line.len();
    if nbp < 3 {
        return false;
    }
    for ip in 2..=(nbp - 1) {
        let a_p = &line[ip - 1];
        for a_v in vertices {
            if a_p.is_same(a_v, CONFUSION, PCONFUSION) {
                return true;
            }
        }
    }
    false
}

/// `IsPointOnBoundary` (cxx:3043-3060).
pub(crate) fn is_point_on_boundary(
    toler2d: f64,
    boundary: f64,
    period: f64,
    param: f64,
) -> bool {
    let mut a_delta = (param - boundary).abs();
    if period != 0.0 {
        a_delta %= period;
        return a_delta < toler2d || (period - a_delta) < toler2d;
    }
    a_delta < toler2d
}

/// `DetectOfBoundaryAchievement` (cxx:3067-3137).
pub(crate) fn detect_of_boundary_achievement(
    q_surf: &dyn Surface,
    is_reversed: bool,
    source: &[PntOn2S],
    point_index: usize,
    toler2d: f64,
    new_line: &mut Vec<PntOn2S>,
    is_on_boundary: &mut bool,
) {
    let a_u_period = if q_surf.is_u_periodic() {
        q_surf.u_period()
    } else {
        0.0
    };
    let a_v_period = if q_surf.is_v_periodic() {
        q_surf.v_period()
    } else {
        0.0
    };
    let (a_uf, a_ul) = q_surf.u_range();
    let (a_vf, a_vl) = q_surf.v_range();

    let a_p_prev = &source[point_index - 2];
    let a_p_curr = &source[point_index - 1];
    let (a_u_prev, a_v_prev) = if is_reversed {
        a_p_prev.parameters_on_s2()
    } else {
        a_p_prev.parameters_on_s1()
    };
    let (mut a_u_curr, mut a_v_curr) = if is_reversed {
        a_p_curr.parameters_on_s2()
    } else {
        a_p_curr.parameters_on_s1()
    };

    if is_point_on_boundary(toler2d, a_uf, a_u_period, a_u_curr)
        && !is_point_on_boundary(toler2d, a_uf, a_u_period, a_u_prev)
    {
        *is_on_boundary = true;
    } else if is_point_on_boundary(toler2d, a_ul, a_u_period, a_u_curr)
        && !is_point_on_boundary(toler2d, a_ul, a_u_period, a_u_prev)
    {
        *is_on_boundary = true;
    } else if is_point_on_boundary(toler2d, a_vf, a_v_period, a_v_curr)
        && !is_point_on_boundary(toler2d, a_vf, a_v_period, a_v_prev)
    {
        *is_on_boundary = true;
    } else if is_point_on_boundary(toler2d, a_vl, a_v_period, a_v_curr)
        && !is_point_on_boundary(toler2d, a_vl, a_v_period, a_v_prev)
    {
        *is_on_boundary = true;
    }

    if *is_on_boundary {
        let a_du = a_u_prev - a_u_curr;
        let a_dv = a_v_prev - a_v_curr;
        if a_u_period > 0.0 && (2.0 * a_du.abs() > a_u_period) {
            a_u_curr += a_u_period.copysign(a_du);
        }
        if a_v_period > 0.0 && (2.0 * a_dv.abs() > a_v_period) {
            a_v_curr += a_v_period.copysign(a_dv);
        }
        let mut a_point = *a_p_curr;
        a_point.set_uv_on(!is_reversed, a_u_curr, a_v_curr);
        new_line.push(a_point);
    }
}


