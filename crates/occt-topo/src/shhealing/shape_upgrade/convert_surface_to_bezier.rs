//! `ShapeUpgrade_ConvertSurfaceToBezierBasis`
//! (`ShapeUpgrade_ConvertSurfaceToBezierBasis.cxx`, ~733 lines).
//!
//! `Compute` (`cxx:57-534`) and `Build` / `GetSegment` (`cxx:538-726`).

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpTrsf};
use occt_core::precision::PCONFUSION;
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::bezier_surface::GeomBezierSurface;
use occt_geom::convert_bspl::bspline_surface_to_bezier_surface;
use occt_geom::{
    Curve, GeomOffsetCurve, GeomOffsetSurface, GeomRectangularTrimmedSurface,
    GeomSurfaceOfRevolution, Surface,
};

use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::CompositeSurface;

use super::convert_curve3d_to_bezier::ConvertCurve3dToBezier;
use super::split_surface::SplitSurface;

/// `ShapeUpgrade_ConvertSurfaceToBezierBasis`.
#[derive(Clone)]
pub struct ConvertSurfaceToBezierBasis {
    split: SplitSurface,
    /// `mySegments` composite of Bezier / converted patches from `Compute`.
    segments: CompositeSurface,
    plane_mode: bool,
    revolution_mode: bool,
    extrusion_mode: bool,
    bspline_mode: bool,
}

impl Default for ConvertSurfaceToBezierBasis {
    fn default() -> Self {
        Self::new()
    }
}

impl ConvertSurfaceToBezierBasis {
    /// `ShapeUpgrade_ConvertSurfaceToBezierBasis()` (`cxx:47-53`).
    pub fn new() -> Self {
        Self {
            split: SplitSurface::new(),
            segments: CompositeSurface::new(),
            plane_mode: true,
            revolution_mode: true,
            extrusion_mode: true,
            bspline_mode: true,
        }
    }

    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.split.init(s);
        self.split.set_status_bits(SHAPEEXTEND_OK);
    }

    pub fn init_bounds(
        &mut self,
        s: Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
    ) {
        self.split.init_bounds(s, u1, u2, v1, v2, 0.0);
        self.split.set_status_bits(SHAPEEXTEND_OK);
    }

    pub fn set_u_split_values(&mut self, values: &[f64]) {
        self.split.set_u_split_values(values);
    }

    pub fn set_v_split_values(&mut self, values: &[f64]) {
        self.split.set_v_split_values(values);
    }

    pub fn set_plane_mode(&mut self, mode: bool) {
        self.plane_mode = mode;
    }
    pub fn set_revolution_mode(&mut self, mode: bool) {
        self.revolution_mode = mode;
    }
    pub fn set_extrusion_mode(&mut self, mode: bool) {
        self.extrusion_mode = mode;
    }
    pub fn set_bspline_mode(&mut self, mode: bool) {
        self.bspline_mode = mode;
    }

    pub fn as_split_surface_mut(&mut self) -> &mut SplitSurface {
        &mut self.split
    }

    pub fn split_surface(&self) -> &SplitSurface {
        &self.split
    }

    /// `Compute` (`cxx:57-534`).
    pub fn compute(&mut self, segment: bool) {
        let Some(surface) = self.split.surface().cloned() else {
            return;
        };

        if !segment {
            let (uf, ul) = surface.u_range();
            let (vf, vl) = surface.v_range();
            let u_vals = self.split.u_split_values_mut();
            if !uf.is_infinite() && !u_vals.is_empty() {
                u_vals[0] = uf;
            }
            if !ul.is_infinite() && !u_vals.is_empty() {
                let n = u_vals.len();
                u_vals[n - 1] = ul;
            }
            let v_vals = self.split.v_split_values_mut();
            if !vf.is_infinite() && !v_vals.is_empty() {
                v_vals[0] = vf;
            }
            if !vl.is_infinite() && !v_vals.is_empty() {
                let n = v_vals.len();
                v_vals[n - 1] = vl;
            }
        }

        let mut u_first = self.split.u_split_values()[0];
        let u_last = *self.split.u_split_values().last().unwrap();
        let mut v_first = self.split.v_split_values()[0];
        let v_last = *self.split.v_split_values().last().unwrap();
        let precision = PCONFUSION;

        // Rectangular trimmed (`cxx:87-102`).
        if let Some(basis) = surface.rectangular_trimmed_basis() {
            let mut converter = self.child_converter();
            converter.init_bounds(basis, u_first, u_last, v_first, v_last);
            converter.set_u_split_values(self.split.u_split_values());
            converter.set_v_split_values(self.split.v_split_values());
            converter.compute(true);
            *self.split.u_split_values_mut() = converter.split.u_split_values().to_vec();
            *self.split.v_split_values_mut() = converter.split.v_split_values().to_vec();
            self.split.or_status_bits(converter.split.status_bits());
            self.segments = converter.segments;
            return;
        }

        // Offset (`cxx:103-117`).
        if surface.is_offset_surface() {
            if let Some(basis) = surface.offset_basis_surface() {
                let mut converter = self.child_converter();
                converter.init_bounds(basis, u_first, u_last, v_first, v_last);
                converter.set_u_split_values(self.split.u_split_values());
                converter.set_v_split_values(self.split.v_split_values());
                converter.compute(true);
                *self.split.u_split_values_mut() = converter.split.u_split_values().to_vec();
                *self.split.v_split_values_mut() = converter.split.v_split_values().to_vec();
                self.split.or_status_bits(converter.split.status_bits());
                self.segments = converter.segments;
                return;
            }
        }

        // Plane (`cxx:118-140`).
        if surface.gp_pln().is_some() && self.plane_mode {
            let poles = vec![
                surface.value(u_first, v_first),
                surface.value(u_first, v_last),
                surface.value(u_last, v_first),
                surface.value(u_last, v_last),
            ];
            // GeomBezierSurface poles[i*n_v+j]: (0,0)=(u1,v1), (0,1)=(u1,v2),
            // (1,0)=(u2,v1), (1,1)=(u2,v2) — matches OCCT Array2(1..2,1..2).
            let bezier = GeomBezierSurface::new(poles, 2, 2)
                .unwrap_or_else(|_| panic!("ConvertSurfaceToBezierBasis plane bezier"));
            let _ = self.segments.init_joints(
                vec![vec![Arc::new(bezier) as Arc<dyn Surface>]],
                &[u_first, u_last],
                &[v_first, v_last],
            );
            self.split.set_status_bits(SHAPEEXTEND_DONE1);
            return;
        }

        // Bezier (`cxx:141-176`).
        if let Some(mut bezier) = clone_bezier_surface(&surface) {
            let patch: Arc<dyn Surface> = if u_first < precision
                && u_last > 1.0 - precision
                && v_first < precision
                && v_last > 1.0 - precision
            {
                self.split.set_status_bits(SHAPEEXTEND_OK);
                Arc::new(bezier)
            } else {
                bezier.segment(u_first, u_last, v_first, v_last);
                self.split.set_status_bits(SHAPEEXTEND_DONE2);
                Arc::new(bezier)
            };
            let _ = self.segments.init_joints(
                vec![vec![patch]],
                &[u_first, u_last],
                &[v_first, v_last],
            );
            return;
        }

        // BSpline (`cxx:177-316`).
        if surface.is_bspline_surface() && self.bspline_mode {
            if let Some(bs) = surface.osculating_bspline() {
                let patches_bz = bspline_surface_to_bezier_surface(&bs);
                if patches_bz.is_empty() {
                    self.fallback_keep(&surface, u_first, u_last, v_first, v_last, precision);
                    return;
                }
                let mut u_joints: Vec<f64> = Vec::new();
                let mut v_joints: Vec<f64> = Vec::new();
                for p in &patches_bz {
                    push_unique(&mut u_joints, p.u0, precision);
                    push_unique(&mut v_joints, p.v0, precision);
                }
                for p in &patches_bz {
                    push_unique(&mut u_joints, p.u1, precision);
                    push_unique(&mut v_joints, p.v1, precision);
                }
                u_joints.sort_by(|a, b| a.partial_cmp(b).unwrap());
                v_joints.sort_by(|a, b| a.partial_cmp(b).unwrap());

                let (u_filtered, u_reject) = filter_thin_joints(&u_joints, precision);
                let (v_filtered, v_reject) = filter_thin_joints(&v_joints, precision);
                let nb_u = u_joints.len().saturating_sub(1);
                let nb_v = v_joints.len().saturating_sub(1);
                let mut grid: Vec<Vec<Option<Arc<dyn Surface>>>> =
                    vec![vec![None; nb_v]; nb_u];

                for p in &patches_bz {
                    let iu = u_joints.windows(2).position(|w| {
                        (w[0] - p.u0).abs() <= precision && (w[1] - p.u1).abs() <= precision
                    });
                    let iv = v_joints.windows(2).position(|w| {
                        (w[0] - p.v0).abs() <= precision && (w[1] - p.v1).abs() <= precision
                    });
                    let (Some(iu), Some(iv)) = (iu, iv) else {
                        continue;
                    };
                    if u_reject.get(iu).copied().unwrap_or(false)
                        || v_reject.get(iv).copied().unwrap_or(false)
                    {
                        continue;
                    }
                    let n_u = p.poles.len();
                    let n_v = p.poles.first().map(|r| r.len()).unwrap_or(0);
                    let flat: Vec<GpPnt> = p.poles.iter().flatten().copied().collect();
                    let bez: Arc<dyn Surface> = match &p.weights {
                        Some(w) => {
                            let wf: Vec<f64> = w.iter().flatten().copied().collect();
                            Arc::new(
                                GeomBezierSurface::with_weights(flat.clone(), n_u, n_v, wf)
                                    .unwrap_or_else(|_| {
                                        GeomBezierSurface::new(flat, n_u, n_v).unwrap()
                                    }),
                            )
                        }
                        None => Arc::new(GeomBezierSurface::new(flat, n_u, n_v).unwrap()),
                    };
                    let fi = u_reject[..iu].iter().filter(|&&r| r).count();
                    let fj = v_reject[..iv].iter().filter(|&&r| r).count();
                    let gi = iu - fi;
                    let gj = iv - fj;
                    if gi < grid.len() && gj < grid[gi].len() {
                        grid[gi][gj] = Some(bez);
                    }
                }

                let mut patches: Vec<Vec<Arc<dyn Surface>>> = Vec::new();
                for row in grid {
                    let out_row: Vec<_> = row.into_iter().flatten().collect();
                    if !out_row.is_empty() {
                        patches.push(out_row);
                    }
                }
                let _ = self
                    .segments
                    .init_joints(patches, &u_filtered, &v_filtered);

                insert_knot_breaks(
                    self.split.u_split_values_mut(),
                    &u_joints,
                    &mut u_first,
                    precision,
                );
                insert_knot_breaks(
                    self.split.v_split_values_mut(),
                    &v_joints,
                    &mut v_first,
                    precision,
                );
                self.split.set_status_bits(SHAPEEXTEND_DONE1);
                return;
            }
        }

        // Revolution (`cxx:317-431`).
        if surface.is_surface_of_revolution() && self.revolution_mode {
            if let (Some(basis), Some(axis)) =
                (surface.revolution_basis_curve(), surface.revolution_axis())
            {
                let mut basis = basis;
                if let Some((bas, _, _)) = basis.untrimmed_basis() {
                    basis = bas;
                }
                let (curves, v_par, v_sval, status) =
                    convert_basis_curves(basis, v_first, v_last);
                self.split.set_status_bits(status);
                let nb = curves.len();
                if nb == 0 {
                    self.fallback_keep(&surface, u_first, u_last, v_first, v_last, precision);
                    return;
                }
                let (umin, umax) = surface.u_range();
                let mut row = Vec::with_capacity(nb);
                for c in &curves {
                    let rev =
                        Arc::new(GeomSurfaceOfRevolution::new(c.clone(), axis)) as Arc<dyn Surface>;
                    if u_first - umin < PCONFUSION && umax - u_last < PCONFUSION {
                        row.push(rev);
                    } else {
                        let trimmed =
                            GeomRectangularTrimmedSurface::one_param(rev, u_first, u_last, true)
                                .unwrap_or_else(|_| {
                                    panic!("ConvertSurfaceToBezierBasis revol trim")
                                });
                        row.push(Arc::new(trimmed) as Arc<dyn Surface>);
                    }
                }
                let _ = self
                    .segments
                    .init_joints(vec![row], &[u_first, u_last], &v_par);
                insert_knot_breaks(
                    self.split.v_split_values_mut(),
                    &v_sval,
                    &mut v_first,
                    precision,
                );
                return;
            }
        }

        // Linear extrusion (`cxx:432-504`).
        if surface.is_surface_of_linear_extrusion() && self.extrusion_mode {
            if let Some(basis) = surface.extrusion_basis_curve() {
                let mut converter = ConvertCurve3dToBezier::new();
                converter.init(basis, u_first, u_last);
                converter.perform(true);
                let u_par = converter.split_params().to_vec();
                let u_sval = converter.split_values().to_vec();
                let curves = converter.segments().to_vec();
                if curves.is_empty() {
                    self.fallback_keep(&surface, u_first, u_last, v_first, v_last, precision);
                    return;
                }
                let mut shift_f = GpTrsf::identity();
                let mut shift_l = GpTrsf::identity();
                shift_f.set_translation_pnts(
                    &surface.value(u_first, 0.0),
                    &surface.value(u_first, v_first),
                );
                shift_l.set_translation_pnts(
                    &surface.value(u_first, 0.0),
                    &surface.value(u_first, v_last),
                );
                let mut patches = Vec::with_capacity(curves.len());
                for c in &curves {
                    let Some(poles) = c.bezier_poles() else {
                        continue;
                    };
                    let nb_poles = poles.len();
                    // OCCT Array2(1..nbPoles, 1..2): (j,1)=shiftF, (j,2)=shiftL.
                    // GeomBezierSurface: poles[i*n_v+j] with n_u=nbPoles, n_v=2.
                    let mut flat = Vec::with_capacity(nb_poles * 2);
                    for p in poles {
                        flat.push(p.transformed(&shift_f));
                        flat.push(p.transformed(&shift_l));
                    }
                    let bezier = GeomBezierSurface::new(flat, nb_poles, 2)
                        .unwrap_or_else(|_| panic!("extrusion bezier"));
                    patches.push(vec![Arc::new(bezier) as Arc<dyn Surface>]);
                }
                let _ = self
                    .segments
                    .init_joints(patches, &u_par, &[v_first, v_last]);
                // Extrusion insert uses `valknot + UFirst <= precision` (`cxx:490`).
                insert_knot_breaks_extrusion(
                    self.split.u_split_values_mut(),
                    &u_sval,
                    &mut u_first,
                    precision,
                );
                self.split.set_status_bits(SHAPEEXTEND_DONE1);
                return;
            }
        }

        self.fallback_keep(&surface, u_first, u_last, v_first, v_last, precision);
    }

    fn child_converter(&self) -> ConvertSurfaceToBezierBasis {
        let mut c = ConvertSurfaceToBezierBasis::new();
        c.plane_mode = self.plane_mode;
        c.revolution_mode = self.revolution_mode;
        c.extrusion_mode = self.extrusion_mode;
        c.bspline_mode = self.bspline_mode;
        c
    }

    /// Else arm (`cxx:505-533`).
    fn fallback_keep(
        &mut self,
        surface: &Arc<dyn Surface>,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        precision: f64,
    ) {
        let (u1, u2) = surface.u_range();
        let (_v1, v2) = surface.v_range();
        // Predicate as written in OCCT (`cxx:518-519`):
        // U1-UFirst < prec && ULast-U2 < prec && V2-VFirst < prec && VLast-V2 < prec
        let keep: Arc<dyn Surface> = if u1 - u_first < precision
            && u_last - u2 < precision
            && v2 - v_first < precision
            && v_last - v2 < precision
        {
            surface.clone()
        } else {
            Arc::new(
                GeomRectangularTrimmedSurface::uv(
                    surface.clone(),
                    u_first,
                    u_last,
                    v_first,
                    v_last,
                )
                .unwrap_or_else(|_| panic!("ConvertSurfaceToBezierBasis fallback trim")),
            )
        };
        let _ = self.segments.init_joints(
            vec![vec![keep]],
            &[u_first, u_last],
            &[v_first, v_last],
        );
        self.split.set_status_bits(SHAPEEXTEND_OK);
    }

    /// `Build` (`cxx:630-726`).
    pub fn build(&mut self, _segment: bool) {
        let Some(my_surface) = self.split.surface().cloned() else {
            return;
        };
        let mut is_offset = false;
        let mut offset_value = 0.0;
        let s = my_surface
            .rectangular_trimmed_basis()
            .unwrap_or_else(|| my_surface.clone());
        if s.is_offset_surface() {
            if let Some(off) = s.offset_distance() {
                is_offset = true;
                offset_value = off;
            }
        }

        let prec = PCONFUSION;
        let u_split_params = self.segments.u_joint_values().to_vec();
        let v_split_params = self.segments.v_joint_values().to_vec();
        if u_split_params.len() < 2 || v_split_params.len() < 2 {
            self.split.set_res_surfaces(self.segments.clone());
            return;
        }
        let nb_u = self.split.u_split_values().len();
        let nb_v = self.split.v_split_values().len();
        if nb_u < 2 || nb_v < 2 {
            return;
        }
        let placeholder = self
            .segments
            .patch(1, 1)
            .cloned()
            .unwrap_or_else(|| my_surface.clone());
        let mut res_rows: Vec<Vec<Arc<dyn Surface>>> =
            vec![vec![placeholder; nb_v - 1]; nb_u - 1];

        let mut j1 = 2usize;
        for i1 in 2..=nb_u {
            let par_u = self.split.u_split_values()[i1 - 1];
            while j1 <= u_split_params.len() {
                let param = u_split_params[j1 - 1];
                if par_u - param < prec {
                    break;
                }
                j1 += 1;
            }
            let mut j2 = 2usize;
            for i2 in 2..=nb_v {
                let par_v = self.split.v_split_values()[i2 - 1];
                while j2 <= v_split_params.len() {
                    if par_v - v_split_params[j2 - 1] < prec {
                        break;
                    }
                    j2 += 1;
                }
                let Some(patch) = self.segments.patch(j1 - 1, j2 - 1).cloned() else {
                    continue;
                };
                let (u1, u2) = patch.u_range();
                let (v1, v2) = patch.v_range();
                let u_first = u_split_params[j1 - 2];
                let u_last = u_split_params[j1 - 1];
                let v_first = v_split_params[j2 - 2];
                let v_last = v_split_params[j2 - 1];
                let u_fact = (u2 - u1) / (u_last - u_first);
                let v_fact = (v2 - v1) / (v_last - v_first);
                let pp_u = self.split.u_split_values()[i1 - 2];
                let pp_v = self.split.v_split_values()[i2 - 2];
                let u_l1 = u1 + (pp_u - u_first) * u_fact;
                let u_l2 = u1 + (par_u - u_first) * u_fact;
                let v_l1 = v1 + (pp_v - v_first) * v_fact;
                let v_l2 = v1 + (par_v - v_first) * v_fact;
                let mut res = get_segment(&patch, u_l1, u_l2, v_l1, v_l2);
                if is_offset {
                    res = Arc::new(GeomOffsetSurface::new(res, offset_value));
                }
                res_rows[i1 - 2][i2 - 2] = res;
            }
        }

        let u_joints = self.split.u_split_values().to_vec();
        let v_joints = self.split.v_split_values().to_vec();
        let mut res = CompositeSurface::new();
        let _ = res.init_joints(res_rows, &u_joints, &v_joints);
        self.split.set_res_surfaces(res);
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute(segment);
        self.build(segment);
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.split.status_bits(), status)
    }

    pub fn segments(&self) -> &CompositeSurface {
        &self.segments
    }

    pub fn res_surfaces(&self) -> &CompositeSurface {
        self.split.res_surfaces()
    }
}

/// `GetSegment` (`cxx:538-626`).
fn get_segment(
    surf: &Arc<dyn Surface>,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Arc<dyn Surface> {
    let prec = PCONFUSION;
    if let Some(mut bezier) = clone_bezier_surface(surf) {
        if u1 < prec && u2 > 1.0 - prec && v1 < prec && v2 > 1.0 - prec {
            return Arc::new(bezier);
        }
        bezier.segment(u1, u2, v1, v2);
        return Arc::new(bezier);
    }

    let s = surf
        .rectangular_trimmed_basis()
        .unwrap_or_else(|| surf.clone());

    if s.is_surface_of_revolution() {
        if let (Some(basis), Some(axis)) = (s.revolution_basis_curve(), s.revolution_axis()) {
            let mut basis = basis;
            if let Some((b, _)) = basis.offset_curve() {
                basis = b;
            }
            let revol: Arc<dyn Surface> = if let Some(poles) = basis.bezier_poles() {
                let mut bez = match basis.bezier_weights() {
                    Some(w) => GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                        .unwrap_or_else(|_| GeomBezierCurve::new(poles.to_vec()).unwrap()),
                    None => GeomBezierCurve::new(poles.to_vec()).unwrap(),
                };
                bez.segment(v1, v2);
                Arc::new(GeomSurfaceOfRevolution::new(Arc::new(bez), axis))
            } else {
                Arc::new(GeomSurfaceOfRevolution::new(basis, axis))
            };
            let (umin, umax) = revol.u_range();
            if (u1 - umin).abs() < PCONFUSION && (u2 - umax).abs() < PCONFUSION {
                return revol;
            }
            return Arc::new(
                GeomRectangularTrimmedSurface::one_param(revol, u1, u2, true)
                    .unwrap_or_else(|_| panic!("GetSegment revol trim")),
            );
        }
    }

    let (umin, umax) = surf.u_range();
    let (vmin, vmax) = surf.v_range();
    if u1 - umin < PCONFUSION
        && umax - u2 < PCONFUSION
        && v1 - vmin < PCONFUSION
        && vmax - v2 < PCONFUSION
    {
        return surf.clone();
    }
    Arc::new(
        GeomRectangularTrimmedSurface::uv(surf.clone(), u1, u2, v1, v2)
            .unwrap_or_else(|_| panic!("GetSegment trim")),
    )
}

fn clone_bezier_surface(surf: &Arc<dyn Surface>) -> Option<GeomBezierSurface> {
    let (poles, n_u, n_v) = surf.bezier_control_grid()?;
    match surf.bezier_weights() {
        Some((w, _, _)) => GeomBezierSurface::with_weights(poles.clone(), n_u, n_v, w)
            .or_else(|_| GeomBezierSurface::new(poles, n_u, n_v))
            .ok(),
        None => GeomBezierSurface::new(poles, n_u, n_v).ok(),
    }
}

fn filter_thin_joints(joints: &[f64], precision: f64) -> (Vec<f64>, Vec<bool>) {
    if joints.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let n_patches = joints.len() - 1;
    let mut reject = vec![false; n_patches.max(0)];
    let mut filtered = vec![joints[0]];
    for i in 1..joints.len() {
        if joints[i] - joints[i - 1] < precision {
            reject[i - 1] = true;
        } else {
            filtered.push(joints[i]);
        }
    }
    (filtered, reject)
}

fn push_unique(vals: &mut Vec<f64>, v: f64, precision: f64) {
    if vals.iter().all(|&x| (x - v).abs() > precision) {
        vals.push(v);
    }
}

fn insert_knot_breaks(split: &mut Vec<f64>, knots: &[f64], first: &mut f64, precision: f64) {
    let mut j = 1usize;
    while j < split.len() {
        let last = split[j];
        for ii in 1..knots.len() {
            let valknot = knots[ii];
            if valknot - *first <= precision {
                continue;
            }
            if last - valknot <= precision {
                break;
            }
            split.insert(j, valknot);
            j += 1;
        }
        *first = last;
        j += 1;
    }
}

/// Extrusion arm insert (`cxx:484-501`): `valknot + UFirst <= precision`.
fn insert_knot_breaks_extrusion(
    split: &mut Vec<f64>,
    knots: &[f64],
    first: &mut f64,
    precision: f64,
) {
    let mut j = 1usize;
    while j < split.len() {
        let last = split[j];
        for ii in 1..knots.len() {
            let valknot = knots[ii];
            if valknot + *first <= precision {
                continue;
            }
            if last - valknot <= precision {
                break;
            }
            split.insert(j, valknot);
            j += 1;
        }
        *first = last;
        j += 1;
    }
}

fn convert_basis_curves(
    basis: Arc<dyn Curve>,
    v_first: f64,
    v_last: f64,
) -> (Vec<Arc<dyn Curve>>, Vec<f64>, Vec<f64>, i32) {
    if let Some((bas, value)) = basis.offset_curve() {
        let direction = basis
            .offset_curve_direction()
            .unwrap_or_else(|| occt_core::gp::GpDir::new(0.0, 0.0, 1.0).unwrap());
        let mut converter = ConvertCurve3dToBezier::new();
        converter.init(bas, v_first, v_last);
        converter.perform(true);
        let status = if converter.status(SHAPEEXTEND_DONE) {
            SHAPEEXTEND_DONE1
        } else {
            SHAPEEXTEND_OK
        };
        let v_par = converter.split_params().to_vec();
        let v_sval = converter.split_values().to_vec();
        let curves: Vec<Arc<dyn Curve>> = converter
            .segments()
            .iter()
            // `ShapeUpgrade_ConvertSurfaceToBezierBasis.cxx:356` re-wraps each
            // segment through `SetBasisCurve`, so the C0 test applies; each
            // segment descends from the wrapped curve, which already passed it.
            .filter_map(|c| {
                GeomOffsetCurve::try_new(c.clone(), value, direction, false)
                    .ok()
                    .map(|o| Arc::new(o) as Arc<dyn Curve>)
            })
            .collect();
        (curves, v_par, v_sval, status)
    } else {
        let mut converter = ConvertCurve3dToBezier::new();
        converter.init(basis, v_first, v_last);
        converter.perform(true);
        let status = if converter.status(SHAPEEXTEND_DONE) {
            SHAPEEXTEND_DONE1
        } else {
            SHAPEEXTEND_OK
        };
        (
            converter.segments().to_vec(),
            converter.split_params().to_vec(),
            converter.split_values().to_vec(),
            status,
        )
    }
}
