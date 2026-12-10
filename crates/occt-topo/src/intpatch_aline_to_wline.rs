//! `IntPatch_ALineToWLine` — sample an analytic line into a walking line.

use occt_core::gp::{GpPnt, GpVec};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::geom_int::surface_parameters;
use crate::geom_int::ALine;
use crate::int_surf_quadric::IntSurfQuadric;
use crate::int_tools_wline::{PatchPoint, PntOn2S, WLine, WLineWay};
use crate::intpatch_line::IntPatchLine;
use crate::intsurf_transition::{IntSurfSituation, IntSurfTypeTrans};

use super::special_points::{
    add_cross_uv_iso_point, add_singular_pole, adjust_point_and_vertex, is_pole_or_seam,
    SpecPntType,
};

#[path = "intpatch_aline_to_wline_walk.rs"]
mod walk;

/// Converter from `IntPatch_ALine` to `IntPatch_WLine`.
pub struct ALineToWLine<'a> {
    s1: &'a dyn Surface,
    s2: &'a dyn Surface,
    nb_points: i32,
    tol_open: f64,
    /// `myTolTransition` (`cxx:151`) = `1.e-8`.
    tol_transition: f64,
    tol3d: f64,
    /// `myQuad1` / `myQuad2` (`hxx`): `SetValue` on the surface type
    /// (`cxx:153-207`). A non-quadric surface keeps the default quadric, whose
    /// `Distance` answers `0.0` (`cxx:205-209`).
    quad1: IntSurfQuadric,
    quad2: IntSurfQuadric,
}

/// `myQuad*.SetValue(...)` dispatch on `Adaptor3d_Surface::GetType()`
/// (`IntPatch_ALineToWLine.cxx:158-205`).
fn quadric_of(s: &dyn Surface) -> IntSurfQuadric {
    if let Some(p) = s.gp_pln() {
        return IntSurfQuadric::from_plane(&p);
    }
    if let Some(c) = s.gp_cylinder() {
        return IntSurfQuadric::from_cylinder(&c);
    }
    if let Some(sp) = s.gp_sphere() {
        return IntSurfQuadric::from_sphere(&sp);
    }
    if let Some(c) = s.gp_cone() {
        return IntSurfQuadric::from_cone(&c);
    }
    if let Some(t) = s.gp_torus() {
        return IntSurfQuadric::from_torus(&t);
    }
    IntSurfQuadric::new()
}

impl<'a> ALineToWLine<'a> {
    pub fn new(s1: &'a dyn Surface, s2: &'a dyn Surface, nb_points: i32) -> Self {
        Self {
            s1,
            s2,
            nb_points: nb_points.max(3),
            tol_open: 1.0e-9,
            tol_transition: 1.0e-8,
            tol3d: CONFUSION,
            quad1: quadric_of(s1),
            quad2: quadric_of(s2),
        }
    }

    /// `IntPatch_ALineToWLine::CheckDeflection`
    /// (`IntPatch_ALineToWLine.cxx:972-993`): `-1` step is too small, `0`
    /// normal, `+1` too big.
    fn check_deflection(&self, mid_pt: &GpPnt, max_deflection: f64) -> i32 {
        let mut dist = self.quad1.distance(mid_pt).abs();
        if dist > max_deflection {
            return 1;
        }
        dist = self.quad2.distance(mid_pt).abs().max(dist);
        if dist > max_deflection {
            return 1;
        }
        if (dist + dist) < max_deflection {
            return -1;
        }
        0
    }

    /// `IntPatch_ALineToWLine::StepComputing`
    /// (`IntPatch_ALineToWLine.cxx:998-1080`): refine the step for the
    /// osculating circle, then bisect it until the mid point of the chord is
    /// within `max_deflection` of both quadrics.
    fn step_computing(
        &self,
        aline: &ALine,
        p_on2s: &PntOn2S,
        last_par_of_aline: f64,
        cur_param: f64,
        tg_magnitude: f64,
        step_min: f64,
        step_max: f64,
        max_deflection: f64,
        step: &mut f64,
    ) -> bool {
        if tg_magnitude < CONFUSION {
            return false;
        }

        let an_eps = self.tol3d;
        // `cxx:1016-1018`.
        let a_nb_iter_max = 50;

        let a_not_filled_range = last_par_of_aline - cur_param;
        let mut a_min_step = step_min;
        let mut a_max_step = step_max.min(a_not_filled_range);
        if a_min_step > a_max_step {
            *step = a_max_step;
            return true;
        }

        let a_r = crate::intpatch::wline_tool::curvature_radius_of_inters_line(
            self.s1, self.s2, p_on2s,
        );
        if a_r < 0.0 {
            return false;
        }
        // `cxx:1043-1044`.
        *step = ((an_eps * (2.0 * a_r + an_eps)).sqrt() / tg_magnitude).min(a_max_step);
        *step = (*step).max(a_min_step);

        // `cxx:1050-1078`: check against the real intersection curve.
        let mut a_nb_iter = 0;
        loop {
            a_nb_iter += 1;
            let a_p1 = p_on2s.value();
            let a_p2 = aline.value(cur_param + *step);
            let a_mid = GpPnt::new(
                0.5 * (a_p1.x() + a_p2.x()),
                0.5 * (a_p1.y() + a_p2.y()),
                0.5 * (a_p1.z() + a_p2.z()),
            );
            let a_status = self.check_deflection(&a_mid, max_deflection);
            if a_status == 0 {
                break;
            }
            if a_status < 0 {
                a_min_step = *step;
            } else {
                a_max_step = *step;
            }
            *step = 0.5 * (a_min_step + a_max_step);
            if !((a_max_step - a_min_step) > PCONFUSION && a_nb_iter <= a_nb_iter_max) {
                break;
            }
        }
        a_nb_iter <= a_nb_iter_max
    }

    /// `MakeWLine` over the full ALine parameter range.
    pub fn make_wline(&self, aline: &ALine) -> Vec<WLine> {
        if aline.nb_vertex() == 0 {
            return Vec::new();
        }
        let mut f = aline.curve.first_parameter();
        let mut l = aline.curve.last_parameter();
        if !f.is_finite() || !l.is_finite() || (l - f).abs() < PCONFUSION {
            if aline.has_first_point && aline.has_last_point {
                f = aline.vertex(aline.first_index).param_on_line;
                l = aline.vertex(aline.last_index).param_on_line;
            } else if aline.nb_vertex() >= 2 {
                f = aline.vertex(1).param_on_line;
                l = aline.vertex(aline.nb_vertex()).param_on_line;
            } else {
                return Vec::new();
            }
        }
        if !aline.has_first_point {
            f += self.tol_open;
        }
        if !aline.has_last_point {
            l -= self.tol_open;
        }
        if l <= f {
            return Vec::new();
        }
        let segments = parameter_segments(f, l, aline);
        let mut out = Vec::new();
        for (sf, sl) in segments {
            if sl <= sf {
                continue;
            }
            out.extend(self.make_wline_range(aline, sf, sl));
        }
        out
    }

    fn make_wline_range(&self, aline: &ALine, f: f64, l: f64) -> Vec<WLine> {
        if walk::needs_vertex_walk(aline, f, l, self.s1, self.s2) {
            return walk::make_wline_range_walk(self, aline, f, l);
        }
        let n = self.nb_points as usize;
        let periods = surface_periods(self.s1, self.s2);
        let mut points = Vec::with_capacity(n);
        let mut prev: Option<PntOn2S> = None;
        for i in 0..n {
            let t = f + (l - f) * (i as f64) / ((n - 1) as f64);
            let p3d = aline.value(t);
            if section_radius(self.s1, self.s2, &p3d) < 5.0e-6 {
                continue;
            }
            let Some((u1, v1)) = surface_parameters(self.s1, &p3d) else {
                continue;
            };
            let Some((u2, v2)) = surface_parameters(self.s2, &p3d) else {
                continue;
            };
            let mut p = PntOn2S {
                p: p3d,
                u1,
                v1,
                u2,
                v2,
            };
            if let Some(ref r) = prev {
                // `AddSingularPole(..., theVertex, ..., true)`: the vertex is
                // the sampled point itself, whose tolerance is the sampling
                // tolerance.
                if let Some(pole) = add_singular_pole(self.s1, self.s2, r, &p, self.tol3d, false)
                    .or_else(|| {
                        add_singular_pole(self.s2, self.s1, r, &p, self.tol3d, true)
                    })
                {
                    p = pole;
                } else if let Some(seam) =
                    add_cross_uv_iso_point(self.s1, self.s2, r, self.tol3d, false).or_else(|| {
                        add_cross_uv_iso_point(self.s2, self.s1, r, self.tol3d, true)
                    })
                {
                    p = seam;
                }
                if p.p.distance(&r.p) <= CONFUSION {
                    continue;
                }
                adjust_point_and_vertex(r, &periods, &mut p, None);
            }
            prev = Some(p);
            points.push(p);
        }
        let mut vtx: Vec<PatchPoint> = Vec::new();
        let n_pts = points.len();
        let span = l - f;
        let prm_tol = (1.0e-4 * span).max(PCONFUSION);
        if n_pts >= 2 {
            for v in &aline.vertices {
                let t_ana = v.param_on_line;
                if t_ana < f - prm_tol || t_ana > l + prm_tol {
                    continue;
                }
                let mut nv = v.clone();
                if n_pts <= 1 {
                    nv.param_on_line = 1.0;
                } else if (t_ana - l).abs() <= PCONFUSION {
                    nv.param_on_line = n_pts as f64;
                } else if (t_ana - f).abs() <= PCONFUSION {
                    nv.param_on_line = 1.0;
                } else if span.abs() > PCONFUSION {
                    let t = 1.0 + (t_ana - f) / span * ((n_pts - 1) as f64);
                    nv.param_on_line = t.round().clamp(1.0, n_pts as f64);
                } else {
                    nv.param_on_line = 1.0;
                }
                vtx.push(nv);
            }
        }
        self.build_wline_from_points(aline, f, l, points, &vtx)
            .into_iter()
            .collect()
    }

    pub(super) fn build_wline_from_points(
        &self,
        aline: &ALine,
        f: f64,
        l: f64,
        points: Vec<PntOn2S>,
        extra_vertices: &[PatchPoint],
    ) -> Option<WLine> {
        if points.len() < 2 {
            return None;
        }
        let periods = surface_periods(self.s1, self.s2);
        let mut points = points;
        apply_vertex_seam_points(
            &mut points,
            aline,
            f,
            l,
            self.s1,
            self.s2,
            &periods,
            self.tol3d,
        );
        let mut wl = WLine::new();
        wl.base = wline_base_for(self, aline, &points);
        wl.set_creating_way(WLineWay::ImpImp);
        for p in points {
            wl.add(p);
        }
        attach_aline_vertices(&mut wl, extra_vertices);
        set_wline_periods(&mut wl, self.s1, self.s2);
        crate::intpatch_vparams::wline::compute_vertex_parameters(&mut wl, self.tol3d);
        wl.enable_purging(false);
        Some(wl)
    }
}

pub(super) fn surface_periods(s1: &dyn Surface, s2: &dyn Surface) -> [f64; 4] {
    [
        if s1.is_u_periodic() {
            s1.u_period()
        } else {
            0.0
        },
        if s1.is_v_periodic() {
            s1.v_period()
        } else {
            0.0
        },
        if s2.is_u_periodic() {
            s2.u_period()
        } else {
            0.0
        },
        if s2.is_v_periodic() {
            s2.v_period()
        } else {
            0.0
        },
    ]
}

/// `MakeWLine`'s WLine construction (`cxx:895-936`): a `Touch` / `Undecided`
/// line inherits that state, otherwise the transitions are recomputed from the
/// normals of the two quadrics at the first point.
fn wline_base_for(this: &ALineToWLine<'_>, aline: &ALine, points: &[PntOn2S]) -> IntPatchLine {
    match aline.base.transition_on_s1() {
        IntSurfTypeTrans::Touch => IntPatchLine::with_situations(
            aline.base.is_tangent(),
            aline.base.situation_s1().unwrap_or(IntSurfSituation::Unknown),
            aline.base.situation_s2().unwrap_or(IntSurfSituation::Unknown),
        ),
        IntSurfTypeTrans::Undecided => IntPatchLine::undecided(aline.base.is_tangent()),
        IntSurfTypeTrans::In | IntSurfTypeTrans::Out => {
            // `cxx:913-919`: `indice1 = max(NbPoints() / 3, 2)`, 1-based.
            let indice1 = ((points.len() as i32) / 3).max(2) as usize;
            let a_pp0 = points[indice1 - 1].p;
            let a_pp1 = points[indice1].p;
            let tgvalid = GpVec::from_pnts(&a_pp0, &a_pp1);
            let a_nq1 = this.quad1.normale(&a_pp0);
            let a_nq2 = this.quad2.normale(&a_pp0);
            let dotcross = tgvalid.dot_cross(&a_nq2, &a_nq1);
            // `cxx:922-933`.
            let (trans1, trans2) = if dotcross > this.tol_transition {
                (IntSurfTypeTrans::Out, IntSurfTypeTrans::In)
            } else if dotcross < -this.tol_transition {
                (IntSurfTypeTrans::In, IntSurfTypeTrans::Out)
            } else {
                (IntSurfTypeTrans::Undecided, IntSurfTypeTrans::Undecided)
            };
            IntPatchLine::with_transitions(aline.base.is_tangent(), trans1, trans2)
        }
    }
}

fn attach_aline_vertices(wl: &mut WLine, extra: &[PatchPoint]) {
    for v in extra {
        wl.vertices.push(v.clone());
    }
    if wl.vertices.is_empty() {
        wl.ensure_end_vertices();
    }
}

fn set_wline_periods(wl: &mut WLine, s1: &dyn Surface, s2: &dyn Surface) {
    let pu1 = if s1.is_u_periodic() {
        s1.u_period()
    } else {
        0.0
    };
    let pv1 = if s1.is_v_periodic() {
        s1.v_period()
    } else {
        0.0
    };
    let pu2 = if s2.is_u_periodic() {
        s2.u_period()
    } else {
        0.0
    };
    let pv2 = if s2.is_v_periodic() {
        s2.v_period()
    } else {
        0.0
    };
    wl.set_period(pu1, pv1, pu2, pv2);
}

/// Apply `IsPoleOrSeam` at segment endpoint vertices (`IntPatch_ALineToWLine.cxx:718+`).
fn apply_vertex_seam_points(
    points: &mut Vec<PntOn2S>,
    aline: &ALine,
    f: f64,
    l: f64,
    s1: &dyn Surface,
    s2: &dyn Surface,
    periods: &[f64; 4],
    tol3d: f64,
) {
    if points.is_empty() {
        return;
    }
    let prm_tol = (1.0e-4 * (l - f)).max(PCONFUSION);
    for vi in 1..=aline.nb_vertex() {
        let vtx = aline.vertex(vi);
        let t = vtx.param_on_line;
        let at_first = (t - f).abs() <= prm_tol;
        let at_last = (t - l).abs() <= prm_tol;
        if !at_first && !at_last {
            continue;
        }
        if at_first {
            let ref_pt = &points[0];
            let (sp, _, seam_p) = is_pole_or_seam(s1, s2, ref_pt, vtx, tol3d);
            if sp != SpecPntType::None {
                if let Some(mut p) = seam_p {
                    adjust_point_and_vertex(ref_pt, periods, &mut p, None);
                    points[0] = p;
                }
            }
        }
        if at_last && points.len() >= 2 {
            let idx = points.len() - 1;
            let ref_pt = &points[idx - 1];
            let (sp, _, seam_p) = is_pole_or_seam(s1, s2, ref_pt, vtx, tol3d);
            if sp != SpecPntType::None {
                if let Some(mut p) = seam_p {
                    adjust_point_and_vertex(ref_pt, periods, &mut p, None);
                    points[idx] = p;
                }
            }
        }
    }
}

/// Split `[f,l]` at interior ALine vertex parameters (`IntPatch_ALineToWLine.cxx:458+`).
fn parameter_segments(f: f64, l: f64, aline: &ALine) -> Vec<(f64, f64)> {
    let prm_tol = (1.0e-4 * (l - f)).max(PCONFUSION);
    let mut cuts = vec![f];
    for i in 1..=aline.nb_vertex() {
        let p = aline.vertex(i).param_on_line;
        if p <= f + prm_tol || p >= l - prm_tol {
            continue;
        }
        if cuts
            .last()
            .is_none_or(|c| (p - *c).abs() > prm_tol)
        {
            cuts.push(p);
        }
    }
    if cuts.last().is_none_or(|c| (l - *c).abs() > prm_tol) {
        cuts.push(l);
    }
    cuts.windows(2)
        .filter_map(|w| {
            if w[1] > w[0] + prm_tol {
                Some((w[0], w[1]))
            } else {
                None
            }
        })
        .collect()
}

/// `IntPatch_ALineToWLine::GetSectionRadius` (`IntPatch_ALineToWLine.cxx:331-366`).
pub(super) fn section_radius(s1: &dyn Surface, s2: &dyn Surface, p: &GpPnt) -> f64 {
    let mut r = f64::INFINITY;
    for s in [s1, s2] {
        match classify_surface(s) {
            SurfaceKind::Cone => {
                if let Some(c) = s.gp_cone() {
                    let apex = c.apex();
                    let rvec = GpVec::from_pnts(&apex, p);
                    let ax = c.axis();
                    let d = ax.direction();
                    let dir = GpVec::new(d.x(), d.y(), d.z());
                    let along = rvec.dot(&dir);
                    r = r.min((along * c.semi_angle().tan()).abs());
                }
            }
            SurfaceKind::Sphere => {
                if let Some(sph) = s.gp_sphere() {
                    let loc = sph.location();
                    let rvec = GpVec::from_pnts(&loc, p);
                    let ax = sph.position().axis();
                    let d = ax.direction();
                    let dir = GpVec::new(d.x(), d.y(), d.z());
                    let d = rvec.dot(&dir);
                    let rad = sph.radius();
                    let delta = rad * rad - d * d;
                    if delta <= 0.0 {
                        return 0.0;
                    }
                    r = r.min(delta.sqrt());
                }
            }
            _ => {}
        }
    }
    r
}
