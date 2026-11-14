//! `ShapeCustom_BSplineRestriction::ConvertSurface` (`cxx:534-1003`)
//! and static `ConvertExtrusion` (`cxx:504-532` range in cite block).

use std::sync::Arc;

use occt_core::gp::GpTrsf;
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::offset_surface::GeomOffsetSurface;
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::surface_of_linear_extrusion::GeomSurfaceOfLinearExtrusion;
use occt_geom::surface_of_revolution::GeomSurfaceOfRevolution;
use occt_geom::{Curve, GeomConvertApproxSurface, Surface};

use crate::shhealing::shape_construct::convert_curve_to_bspline_approx;

use super::helpers::{
    cont_to_integer, integer_to_geom_abs_shape, is_convert_surface, shape_from_continuity_u8,
};
use super::ShapeCustomBSplineRestriction;

fn convert_extrusion(
    curve: &dyn Curve,
    shift_f: &GpTrsf,
    shift_l: &GpTrsf,
    vf: f64,
    vl: f64,
) -> Option<GeomBSplineSurface> {
    let bspl = curve.as_bspline_curve()?;
    let (u_knots, u_mults) = bspl.distinct_knots_and_mults();
    let nu = bspl.poles.len();
    let mut poles = Vec::with_capacity(nu);
    let mut weights = Vec::with_capacity(nu);
    for i in 0..nu {
        let w = bspl.weight((i as i32) + 1);
        poles.push(vec![
            bspl.poles[i].transformed(shift_f),
            bspl.poles[i].transformed(shift_l),
        ]);
        weights.push(vec![w, w]);
    }
    let flat_u =
        occt_core::bspl::banded_interp::knot_sequence(&u_knots, &u_mults, bspl.degree as i32);
    let flat_v = occt_core::bspl::banded_interp::knot_sequence(&[vf, vl], &[2, 2], 1);
    let mut built =
        GeomBSplineSurface::rational(poles, weights, flat_u, flat_v, bspl.degree, 1).ok()?;
    built.set_u_periodic_flag(bspl.periodic());
    built.set_v_periodic_flag(false);
    Some(built)
}

fn distinct_knot_count(flat: &[f64]) -> i32 {
    if flat.is_empty() {
        return 0;
    }
    let mut n = 1i32;
    for w in flat.windows(2) {
        if (w[1] - w[0]).abs() > 0.0 {
            n += 1;
        }
    }
    n
}

impl ShapeCustomBSplineRestriction {
    /// `ConvertSurface` (`ShapeCustom_BSplineRestriction.cxx:534-1003`).
    pub fn convert_surface(
        &mut self,
        a_surface: &dyn Surface,
        uf: f64,
        ul: f64,
        vf: f64,
        vl: f64,
        is_of: bool,
    ) -> Option<Arc<dyn Surface>> {
        if !is_convert_surface(
            a_surface,
            self.max_degree,
            self.nb_max_seg,
            self.rational,
            &self.params,
        ) {
            return None;
        }

        let mut a_surf: Arc<dyn Surface> = Arc::from(a_surface.clone_dyn());

        // Plane (`cxx:548-568`).
        if a_surf.gp_pln().is_some() && !a_surf.is_surface_of_revolution() && self.params.conv_plane
        {
            let poles = vec![
                vec![a_surf.d0(uf, vf), a_surf.d0(uf, vl)],
                vec![a_surf.d0(ul, vf), a_surf.d0(ul, vl)],
            ];
            let s = GeomBSplineSurface::from_poles_knots_mults(
                poles,
                vec![uf, ul],
                vec![vf, vl],
                vec![2, 2],
                vec![2, 2],
                1,
                1,
            )
            .ok()?;
            return Some(Arc::new(s));
        }

        // Revolution (`cxx:569-616`).
        if a_surf.is_surface_of_revolution() {
            let bas = a_surf.revolution_basis_curve()?;
            let axis = a_surf.revolution_axis()?;
            let mut tol_s = CONFUSION;
            let first = vf.max(bas.first_parameter());
            let last = vl.min(bas.last_parameter());
            if self.params.conv_revol_surf {
                if bas.offset_curve().is_some() {
                    if let Some(res) =
                        self.convert_curve(bas.as_ref(), false, first, last, &mut tol_s, false)
                    {
                        a_surf = Arc::new(GeomSurfaceOfRevolution::new(res, axis));
                    }
                }
            } else if let Some(res) =
                self.convert_curve(bas.as_ref(), false, first, last, &mut tol_s, is_of)
            {
                return Some(Arc::new(GeomSurfaceOfRevolution::new(res, axis)));
            } else {
                return None;
            }
        }

        // Extrusion (`cxx:617-662`).
        if a_surf.is_surface_of_linear_extrusion() {
            let mut bas = a_surf.extrusion_basis_curve()?;
            let dir = a_surf.extrusion_direction()?;
            let mut tol_s = CONFUSION;
            if self.params.conv_extr_surf {
                let mut cnt = shape_from_continuity_u8(a_surf.continuity());
                if (cnt as u8) > (Shape::C2 as u8) {
                    cnt = Shape::C2;
                }
                if let Some(bspl) = convert_curve_to_bspline_approx(
                    bas.as_ref(),
                    uf,
                    ul,
                    tol_s,
                    cnt,
                    self.nb_max_seg,
                    self.max_degree,
                ) {
                    bas = Arc::new(bspl);
                }
                let first = uf.max(bas.first_parameter());
                let last = ul.min(bas.last_parameter());
                let res = self
                    .convert_curve(bas.as_ref(), true, first, last, &mut tol_s, is_of)
                    .unwrap_or(bas);
                let mut shift_f = GpTrsf::identity();
                shift_f.set_translation_pnts(&a_surf.d0(uf, 0.0), &a_surf.d0(uf, vf));
                let mut shift_l = GpTrsf::identity();
                shift_l.set_translation_pnts(&a_surf.d0(uf, 0.0), &a_surf.d0(uf, vl));
                let s = convert_extrusion(res.as_ref(), &shift_f, &shift_l, vf, vl)?;
                return Some(Arc::new(s));
            }
            let first = uf.max(bas.first_parameter());
            let last = ul.min(bas.last_parameter());
            if let Some(res) =
                self.convert_curve(bas.as_ref(), false, first, last, &mut tol_s, is_of)
            {
                return Some(Arc::new(GeomSurfaceOfLinearExtrusion::new(res, dir)));
            }
            return None;
        }

        // Rectangular trimmed (`cxx:663-681`).
        if let Some(basis) = a_surf.rectangular_trimmed_basis() {
            let (u1, u2) = a_surf.u_range();
            let (v1, v2) = a_surf.v_range();
            return self.convert_surface(basis.as_ref(), u1, u2, v1, v2, is_of);
        }

        // Offset (`cxx:682-707`).
        if a_surf.is_offset_surface() && is_of {
            let basis = a_surf.offset_basis_surface()?;
            let offset = a_surf.offset_distance().unwrap_or(0.0);
            if let Some(res) = self.convert_surface(basis.as_ref(), uf, ul, vf, vl, true) {
                if res.continuity() != 0 {
                    return Some(Arc::new(GeomOffsetSurface::new(res, offset)));
                }
                return self.convert_surface(a_surf.as_ref(), uf, ul, vf, vl, false);
            }
            return None;
        }

        // Bezier -> BSpline (`cxx:708-731`).
        if a_surf.is_bezier_surface() && self.params.conv_bezier_surf {
            let (poles_flat, nu, nv) = a_surf.bezier_control_grid()?;
            let udeg = a_surf.u_degree() as usize;
            let vdeg = a_surf.v_degree() as usize;
            let mut poles = Vec::with_capacity(nu);
            for i in 0..nu {
                let mut row = Vec::with_capacity(nv);
                for j in 0..nv {
                    row.push(poles_flat[i * nv + j]);
                }
                poles.push(row);
            }
            let u_knots = vec![0.0, 1.0];
            let v_knots = vec![0.0, 1.0];
            let u_mults = vec![(udeg + 1) as i32, (udeg + 1) as i32];
            let v_mults = vec![(vdeg + 1) as i32, (vdeg + 1) as i32];
            let flat_u =
                occt_core::bspl::banded_interp::knot_sequence(&u_knots, &u_mults, udeg as i32);
            let flat_v =
                occt_core::bspl::banded_interp::knot_sequence(&v_knots, &v_mults, vdeg as i32);
            let bspline = if let Some((wflat, _, _)) = a_surf.bezier_weights() {
                let mut weights = Vec::with_capacity(nu);
                for i in 0..nu {
                    let mut row = Vec::with_capacity(nv);
                    for j in 0..nv {
                        row.push(wflat[i * nv + j]);
                    }
                    weights.push(row);
                }
                GeomBSplineSurface::rational(poles, weights, flat_u, flat_v, udeg, vdeg).ok()?
            } else {
                GeomBSplineSurface::from_poles_knots_mults(
                    poles, u_knots, v_knots, u_mults, v_mults, udeg, vdeg,
                )
                .ok()?
            };
            if let Some(out) = self.convert_surface(&bspline, uf, ul, vf, vl, is_of) {
                return Some(out);
            }
            return Some(Arc::new(bspline));
        }

        // Degree / segment gate for BSpline / Bezier (`cxx:742-769`).
        if a_surf.is_bspline_surface() {
            let udeg = a_surf.u_degree();
            let vdeg = a_surf.v_degree();
            let uk = a_surf
                .bspline_surface_uknots()
                .map(distinct_knot_count)
                .unwrap_or(1);
            let vk = a_surf
                .bspline_surface_vknots()
                .map(distinct_knot_count)
                .unwrap_or(1);
            let nb_seg = (uk - 1) * (vk - 1);
            let (urat, vrat) = a_surf.bspline_rational_flags().unwrap_or((false, false));
            let is_r = self.rational && (urat || vrat);
            if udeg <= self.max_degree && vdeg <= self.max_degree && nb_seg <= self.nb_max_seg && !is_r
            {
                return None;
            }
        }
        if a_surf.is_bezier_surface() {
            let udeg = a_surf.u_degree();
            let vdeg = a_surf.v_degree();
            let is_r = self.rational
                && a_surf
                    .bezier_weights()
                    .map(|(_, ur, vr)| ur || vr)
                    .unwrap_or(false);
            if udeg <= self.max_degree && vdeg <= self.max_degree && !is_r {
                return None;
            }
        }

        let mut cont = self.continuity3d;
        if a_surf.is_offset_surface() {
            cont = Shape::C0;
        }

        let (mut u1, mut u2) = a_surf.u_range();
        let (mut v1, mut v2) = a_surf.v_range();
        let mut shift_u = 0.0;
        let mut shift_v = 0.0;
        if (u1 - uf).abs() > PCONFUSION
            || (u2 - ul).abs() > PCONFUSION
            || (v1 - vf).abs() > PCONFUSION
            || (v2 - vl).abs() > PCONFUSION
        {
            let mut is_trim = false;
            if !a_surf.is_u_periodic() {
                u1 = u1.max(uf);
                u2 = u2.min(ul);
                is_trim = true;
            }
            if !a_surf.is_v_periodic() {
                v1 = v1.max(vf);
                v2 = v2.min(vl);
                is_trim = true;
            }
            if is_trim && u1 != u2 && v1 != v2 {
                if let Ok(tr) =
                    GeomRectangularTrimmedSurface::uv(a_surf.clone(), u1, u2, v1, v2)
                {
                    let (ur1, _, vr1, _) = {
                        let (uu1, uu2) = tr.u_range();
                        let (vv1, vv2) = tr.v_range();
                        (uu1, uu2, vv1, vv2)
                    };
                    shift_u = u1 - ur1;
                    shift_v = v1 - vr1;
                    a_surf = Arc::new(tr);
                }
            }
        }

        let mut a_cu = cont_to_integer(cont)
            .min(cont_to_integer(shape_from_continuity_u8(a_surf.continuity())));
        let mut a_cv = a_cu;
        if a_cu == 0 {
            a_cu = cont_to_integer(cont);
        }
        if a_cv == 0 {
            a_cv = cont_to_integer(cont);
        }

        let mut max_seg = self.nb_max_seg;
        let mut max_deg = self.max_degree;
        let orig_u_periodic = a_surface.is_u_periodic();
        let orig_v_periodic = a_surface.is_v_periodic();

        loop {
            let mut prev_tol = f64::MAX;
            let mut new_tol = 0.0;
            for i in 1..=10 {
                let a_tol3d = self.tol3d * (i as f64) / 2.0;
                let mut cu = a_cu;
                let mut cv = a_cv;
                while cu >= 0 || cv >= 0 {
                    let a_cont_u = integer_to_geom_abs_shape(cu);
                    let a_cont_v = integer_to_geom_abs_shape(cv);
                    let an_approx = GeomConvertApproxSurface::new(
                        a_surf.as_ref(),
                        a_tol3d,
                        a_cont_u,
                        a_cont_v,
                        max_deg,
                        max_deg,
                        max_seg,
                        0,
                    );
                    new_tol = an_approx.max_error();
                    let approx_err = an_approx.max_error();
                    if approx_err <= self.tol3d && an_approx.is_done() {
                        let mut bsc = an_approx.into_surface()?;
                        let nb_of_span = (bsc.uknots().len().saturating_sub(1)
                            * bsc.vknots().len().saturating_sub(1))
                            as i32;
                        if orig_u_periodic {
                            bsc.set_u_periodic();
                        }
                        if orig_v_periodic {
                            bsc.set_v_periodic();
                        }
                        self.convert = true;
                        self.nb_of_span += nb_of_span;
                        self.surface_error = self.surface_error.max(approx_err);
                        if shift_u.abs() > PCONFUSION {
                            let mut uk = bsc.uknots().to_vec();
                            for k in &mut uk {
                                *k += shift_u;
                            }
                            let um = bsc.umults().to_vec();
                            let flat = occt_core::bspl::banded_interp::knot_sequence(
                                &uk,
                                &um,
                                bsc.deg_u() as i32,
                            );
                            bsc.set_uknots(flat);
                        }
                        if shift_v.abs() > PCONFUSION {
                            let mut vk = bsc.vknots().to_vec();
                            for k in &mut vk {
                                *k += shift_v;
                            }
                            let vm = bsc.vmults().to_vec();
                            let flat = occt_core::bspl::banded_interp::knot_sequence(
                                &vk,
                                &vm,
                                bsc.deg_v() as i32,
                            );
                            bsc.set_vknots(flat);
                        }
                        return Some(Arc::new(bsc));
                    }
                    // Approx did not meet tol: decrease continuity like catch arm.
                    if cu == 0 && cv == 0 {
                        break;
                    }
                    if cu > 0 {
                        cu -= 1;
                    }
                    if cv > 0 {
                        cv -= 1;
                    }
                    break;
                }
                if prev_tol <= new_tol {
                    break;
                }
                prev_tol = new_tol;
            }

            if self.priority_degree {
                if max_seg < self.params.g_max_seg {
                    if a_cv != 0 || a_cu != 0 {
                        if a_cv > 0 {
                            a_cv -= 1;
                        }
                        if a_cu > 0 {
                            a_cu -= 1;
                        }
                    } else {
                        max_seg = 2 * max_seg;
                    }
                    if max_seg > self.params.g_max_seg {
                        max_seg = self.params.g_max_seg;
                    } else {
                        continue;
                    }
                }
                return None;
            }
            if max_deg < self.params.g_max_degree {
                max_deg = self.params.g_max_degree;
                continue;
            }
            return None;
        }
    }
}
