//! `ShapeUpgrade_SplitSurface` (`ShapeUpgrade_SplitSurface.cxx:51-678`).

use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom::bezier_surface::GeomBezierSurface;
use occt_geom::{
    GeomOffsetSurface, GeomRectangularTrimmedSurface, GeomSurfaceOfLinearExtrusion,
    GeomSurfaceOfRevolution, Surface,
};

use crate::brep_gprop_full::edge_linear_properties;
use crate::brep_lib_make_edge;
use crate::builder::TopoBuilder;
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{CompositeSurface, Parametrisation};

use super::split_curve3d::SplitCurve3d;

/// `ShapeUpgrade_SplitSurface`.
#[derive(Clone)]
pub struct SplitSurface {
    u_split_values: Vec<f64>,
    v_split_values: Vec<f64>,
    nb_resulting_row: i32,
    nb_resulting_col: i32,
    surface: Option<Arc<dyn Surface>>,
    status: i32,
    res_surfaces: CompositeSurface,
    area: f64,
    usize: f64,
    vsize: f64,
}

impl Default for SplitSurface {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurface {
    /// `ShapeUpgrade_SplitSurface()` (`cxx:51-56`).
    pub fn new() -> Self {
        Self {
            u_split_values: Vec::new(),
            v_split_values: Vec::new(),
            nb_resulting_row: 0,
            nb_resulting_col: 0,
            surface: None,
            status: 0,
            res_surfaces: CompositeSurface::new(),
            area: 0.0,
            usize: 0.0,
            vsize: 0.0,
        }
    }

    /// `Init(S)` (`cxx:60-78`).
    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.status = SHAPEEXTEND_OK;
        self.u_split_values.clear();
        self.v_split_values.clear();
        self.surface = Some(s.clone());
        self.res_surfaces = CompositeSurface::new();
        self.nb_resulting_row = 1;
        self.nb_resulting_col = 1;
        let (u1, u2) = s.u_range();
        let (v1, v2) = s.v_range();
        self.u_split_values.push(u1);
        self.u_split_values.push(u2);
        self.v_split_values.push(v1);
        self.v_split_values.push(v2);
    }

    /// `Init(S, UFirst, ULast, VFirst, VLast, theArea)` (`cxx:82-171`).
    pub fn init_bounds(
        &mut self,
        s: Arc<dyn Surface>,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        the_area: f64,
    ) {
        self.status = SHAPEEXTEND_OK;
        self.surface = Some(s.clone());
        self.res_surfaces = CompositeSurface::new();
        self.u_split_values.clear();
        self.v_split_values.clear();
        self.nb_resulting_row = 1;
        self.nb_resulting_col = 1;
        self.area = the_area;

        let (mut u1, mut u2) = s.u_range();
        let (mut v1, mut v2) = s.v_range();
        let precision = PCONFUSION;
        if s.is_u_periodic() && u_last - u_first <= u2 - u1 + precision {
            u1 = u_first;
            u2 = u1 + s.u_period();
        }
        if s.is_v_periodic() && v_last - v_first <= v2 - v1 + precision {
            v1 = v_first;
            v2 = v1 + s.v_period();
        }
        let (uf, ul) = if u_first > u2 - precision || u_last < u1 - precision {
            (u1, u2)
        } else {
            (u1.max(u_first), u2.min(u_last))
        };
        let (vf, vl) = if v_first > v2 - precision || v_last < v1 - precision {
            (v1, v2)
        } else {
            (v1.max(v_first), v2.min(v_last))
        };

        // `cxx:136-152`: when `myArea != 0`, size mid U/V isos with
        // `BRepGProp::LinearProperties`.
        if the_area != 0.0 {
            let umid = (uf + ul) / 2.0;
            let vmid = (vf + vl) / 2.0;
            if let Ok(tr) = GeomRectangularTrimmedSurface::uv(s.clone(), uf, ul, vf, vl) {
                let tr: Arc<dyn Surface> = Arc::new(tr);
                if let (Some(an_uiso), Some(a_viso)) =
                    (tr.u_iso_curve(umid), tr.v_iso_curve(vmid))
                {
                    // `BRepLib_MakeEdge(anUiso)` / `BRepLib_MakeEdge(aViso)` then
                    // `BRepGProp::LinearProperties` (`cxx:145-151`).
                    if let Some(edge_viso) = make_edge_over_curve(&a_viso) {
                        if let Ok(g1) = edge_linear_properties(&edge_viso) {
                            self.usize = g1.mass();
                        }
                    }
                    if let Some(edge_uiso) = make_edge_over_curve(&an_uiso) {
                        if let Ok(g2) = edge_linear_properties(&edge_uiso) {
                            self.vsize = g2.mass();
                        }
                    }
                }
            }
        }

        let (mut uf, mut ul, mut vf, mut vl) = (uf, ul, vf, vl);
        if ul - uf < precision {
            let p2 = precision / 2.0;
            uf -= p2;
            ul += p2;
        }
        if vl - vf < precision {
            let p2 = precision / 2.0;
            vf -= p2;
            vl += p2;
        }
        self.u_split_values.push(uf);
        self.u_split_values.push(ul);
        self.v_split_values.push(vf);
        self.v_split_values.push(vl);
    }

    /// `SetUSplitValues` (`cxx:175-204`).
    pub fn set_u_split_values(&mut self, values: &[f64]) {
        insert_split_values(&mut self.u_split_values, values);
    }

    /// `SetVSplitValues` (`cxx:208-236`).
    pub fn set_v_split_values(&mut self, values: &[f64]) {
        insert_split_values(&mut self.v_split_values, values);
    }

    /// `Compute` (`cxx:641-648` approx): default leaves split values as Init set.
    pub fn compute(&mut self, _segment: bool) {
        // Subclasses override; base is a no-op beyond status OK.
    }

    /// `Perform` (`cxx:652-657`).
    pub fn perform(&mut self, segment: bool) {
        self.compute(segment);
        self.build(segment);
    }

    /// `Build(Segment)` (`cxx:240-635`).
    pub fn build(&mut self, segment: bool) {
        let Some(surface) = self.surface.clone() else {
            return;
        };
        let u_first = self.u_split_values[0];
        let u_last = *self.u_split_values.last().unwrap();
        let v_first = self.v_split_values[0];
        let v_last = *self.v_split_values.last().unwrap();

        if self.u_split_values.len() > 2 || self.v_split_values.len() > 2 {
            self.status = SHAPEEXTEND_DONE1;
        }

        // Revolution (`cxx:255-331`).
        if surface.is_surface_of_revolution() {
            if let (Some(bas), Some(axis)) =
                (surface.revolution_basis_curve(), surface.revolution_axis())
            {
                let mut spc = SplitCurve3d::new();
                spc.init(bas, v_first, v_last);
                spc.set_split_values(&self.v_split_values);
                spc.build(segment);
                self.nb_resulting_col = spc.get_curves().len() as i32;
                let mut patches: Vec<Vec<Arc<dyn Surface>>> = Vec::new();
                if self.u_split_values.len() > 2 {
                    self.nb_resulting_row = (self.u_split_values.len() - 1) as i32;
                    for nc1 in 0..self.nb_resulting_row as usize {
                        let mut row = Vec::new();
                        for nc in 0..self.nb_resulting_col as usize {
                            let rev = Arc::new(GeomSurfaceOfRevolution::new(
                                spc.get_curves()[nc].clone(),
                                axis,
                            )) as Arc<dyn Surface>;
                            let (u1p, u2p, v1p, v2p) = {
                                let (a, b) = rev.u_range();
                                let (c, d) = rev.v_range();
                                (a, b, c, d)
                            };
                            let _ = (u1p, u2p);
                            let trimmed = GeomRectangularTrimmedSurface::uv(
                                rev,
                                self.u_split_values[nc1],
                                self.u_split_values[nc1 + 1],
                                v1p,
                                v2p,
                            )
                            .unwrap_or_else(|_| {
                                panic!("SplitSurface revolution trim")
                            });
                            row.push(Arc::new(trimmed) as Arc<dyn Surface>);
                        }
                        patches.push(row);
                    }
                } else {
                    let mut row = Vec::new();
                    for nc in 0..spc.get_curves().len() {
                        let rev = Arc::new(GeomSurfaceOfRevolution::new(
                            spc.get_curves()[nc].clone(),
                            axis,
                        )) as Arc<dyn Surface>;
                        let (u1, u2) = rev.u_range();
                        let (v1, v2) = rev.v_range();
                        if u_first == u1 && u_last == u2 {
                            row.push(rev);
                        } else {
                            let trimmed = GeomRectangularTrimmedSurface::uv(
                                rev, u_first, u_last, v1, v2,
                            )
                            .unwrap_or_else(|_| panic!("SplitSurface revolution trim"));
                            row.push(Arc::new(trimmed) as Arc<dyn Surface>);
                        }
                    }
                    patches.push(row);
                }
                self.res_surfaces
                    .init(patches, Parametrisation::Natural);
                self.res_surfaces
                    .set_u_first_value(self.u_split_values[0]);
                self.res_surfaces
                    .set_v_first_value(self.v_split_values[0]);
                if spc.status(SHAPEEXTEND_DONE1) {
                    self.status |= SHAPEEXTEND_DONE1;
                }
                if spc.status(SHAPEEXTEND_DONE2) {
                    self.status |= SHAPEEXTEND_DONE2;
                }
                if spc.status(SHAPEEXTEND_DONE3) {
                    self.status |= SHAPEEXTEND_DONE3;
                }
                return;
            }
        }

        // Extrusion (`cxx:334-410`).
        if surface.is_surface_of_linear_extrusion() {
            if let (Some(bas), Some(dir)) =
                (surface.extrusion_basis_curve(), surface.extrusion_direction())
            {
                let mut spc = SplitCurve3d::new();
                spc.init(bas, u_first, u_last);
                spc.set_split_values(&self.u_split_values);
                spc.build(segment);
                self.nb_resulting_row = spc.get_curves().len() as i32;
                let mut patches: Vec<Vec<Arc<dyn Surface>>> = Vec::new();
                if self.v_split_values.len() > 2 {
                    self.nb_resulting_col = (self.v_split_values.len() - 1) as i32;
                    for nc1 in 0..self.nb_resulting_row as usize {
                        let mut row = Vec::new();
                        let ex = Arc::new(GeomSurfaceOfLinearExtrusion::new(
                            spc.get_curves()[nc1].clone(),
                            dir,
                        )) as Arc<dyn Surface>;
                        let (u1p, u2p) = ex.u_range();
                        for nc2 in 0..self.nb_resulting_col as usize {
                            let trimmed = GeomRectangularTrimmedSurface::uv(
                                ex.clone(),
                                u1p,
                                u2p,
                                self.v_split_values[nc2],
                                self.v_split_values[nc2 + 1],
                            )
                            .unwrap_or_else(|_| panic!("SplitSurface extrusion trim"));
                            row.push(Arc::new(trimmed) as Arc<dyn Surface>);
                        }
                        patches.push(row);
                    }
                } else {
                    for nc1 in 0..self.nb_resulting_row as usize {
                        let ex = Arc::new(GeomSurfaceOfLinearExtrusion::new(
                            spc.get_curves()[nc1].clone(),
                            dir,
                        )) as Arc<dyn Surface>;
                        let (u1, u2) = ex.u_range();
                        let (v1, v2) = ex.v_range();
                        let patch = if v_first == v1 && v_last == v2 {
                            ex
                        } else {
                            Arc::new(
                                GeomRectangularTrimmedSurface::uv(
                                    ex,
                                    u1.max(u_first),
                                    u_last.min(u2),
                                    v_first.max(v1),
                                    v_last.min(v2),
                                )
                                .unwrap_or_else(|_| panic!("SplitSurface extrusion trim")),
                            ) as Arc<dyn Surface>
                        };
                        patches.push(vec![patch]);
                    }
                }
                self.res_surfaces
                    .init(patches, Parametrisation::Natural);
                self.res_surfaces
                    .set_u_first_value(self.u_split_values[0]);
                self.res_surfaces
                    .set_v_first_value(self.v_split_values[0]);
                if spc.status(SHAPEEXTEND_DONE1) {
                    self.status |= SHAPEEXTEND_DONE1;
                }
                if spc.status(SHAPEEXTEND_DONE2) {
                    self.status |= SHAPEEXTEND_DONE2;
                }
                if spc.status(SHAPEEXTEND_DONE3) {
                    self.status |= SHAPEEXTEND_DONE3;
                }
                return;
            }
        }

        // Rectangular trimmed (`cxx:413-427`).
        if let Some(basis) = surface.rectangular_trimmed_basis() {
            let mut sps = SplitSurface::new();
            sps.init_bounds(basis, u_first, u_last, v_first, v_last, 0.0);
            sps.set_u_split_values(&self.u_split_values);
            sps.set_v_split_values(&self.v_split_values);
            sps.status = self.status;
            sps.build(segment);
            self.status |= sps.status;
            self.res_surfaces = sps.res_surfaces;
            return;
        }

        // Offset (`cxx:428-457`).
        if surface.is_offset_surface() {
            if let (Some(basis), Some(offset)) =
                (surface.offset_basis_surface(), surface.offset_distance())
            {
                let mut sps = SplitSurface::new();
                sps.init_bounds(basis, u_first, u_last, v_first, v_last, 0.0);
                sps.set_u_split_values(&self.u_split_values);
                sps.set_v_split_values(&self.v_split_values);
                sps.status = self.status;
                sps.build(segment);
                let nu = sps.res_surfaces.nb_u_patches();
                let nv = sps.res_surfaces.nb_v_patches();
                let mut patches = Vec::with_capacity(nu);
                for i1 in 1..=nu {
                    let mut row = Vec::with_capacity(nv);
                    for j1 in 1..=nv {
                        let p = sps.res_surfaces.patch(i1, j1).unwrap().clone();
                        row.push(Arc::new(GeomOffsetSurface::new(p, offset)) as Arc<dyn Surface>);
                    }
                    patches.push(row);
                }
                self.res_surfaces
                    .init(patches, Parametrisation::Natural);
                self.res_surfaces
                    .set_u_first_value(self.u_split_values[0]);
                self.res_surfaces
                    .set_v_first_value(self.v_split_values[0]);
                self.status |= sps.status;
                return;
            }
        }

        // General grid (`cxx:459-634`).
        self.nb_resulting_row = (self.u_split_values.len() - 1) as i32;
        self.nb_resulting_col = (self.v_split_values.len() - 1) as i32;
        let is_bspline = surface.bspline_surface_poles().is_some();
        let is_bezier = surface.bezier_control_grid().is_some();

        if self.nb_resulting_row == 1 && self.nb_resulting_col == 1 {
            let (u1, u2) = surface.u_range();
            let (v1, v2) = surface.v_range();
            let mut filled = true;
            let mut patches = vec![vec![surface.clone()]];
            if (u1 - u_first).abs() < PCONFUSION
                && (u2 - u_last).abs() < PCONFUSION
                && (v1 - v_first).abs() < PCONFUSION
                && (v2 - v_last).abs() < PCONFUSION
            {
                // keep surface
            } else if !segment || !is_bspline || !decode_status(self.status, SHAPEEXTEND_DONE2) {
                let trimmed = GeomRectangularTrimmedSurface::uv(
                    surface.clone(),
                    u_first,
                    u_last,
                    v_first,
                    v_last,
                )
                .unwrap_or_else(|_| panic!("SplitSurface single trim"));
                patches = vec![vec![Arc::new(trimmed) as Arc<dyn Surface>]];
            } else {
                filled = false;
            }
            if filled {
                self.res_surfaces
                    .init(patches, Parametrisation::Natural);
                self.res_surfaces
                    .set_u_first_value(self.u_split_values[0]);
                self.res_surfaces
                    .set_v_first_value(self.v_split_values[0]);
                return;
            }
        }

        if is_bspline {
            if let Some(uk) = surface.bspline_surface_uknots() {
                snap_surface_knots(uk, &mut self.u_split_values);
            }
            if let Some(vk) = surface.bspline_surface_vknots() {
                snap_surface_knots(vk, &mut self.v_split_values);
            }
        }

        let mut patches: Vec<Vec<Arc<dyn Surface>>> = Vec::new();
        let mut u1 = self.u_split_values[0];
        for irow in 1..self.u_split_values.len() {
            let u2 = self.u_split_values[irow];
            let mut v1 = self.v_split_values[0];
            let mut row = Vec::new();
            for icol in 1..self.v_split_values.len() {
                let v2 = self.v_split_values[icol];
                let patch = if is_bspline || is_bezier {
                    segment_or_trim(&surface, u1, u2, v1, v2, &mut self.status)
                } else {
                    Arc::new(
                        GeomRectangularTrimmedSurface::uv(surface.clone(), u1, u2, v1, v2)
                            .unwrap_or_else(|_| panic!("SplitSurface trim")),
                    ) as Arc<dyn Surface>
                };
                row.push(patch);
                v1 = v2;
            }
            patches.push(row);
            u1 = u2;
        }
        let _ = self.res_surfaces.init_joints(
            patches,
            &self.u_split_values,
            &self.v_split_values,
        );
    }

    pub fn u_split_values(&self) -> &[f64] {
        &self.u_split_values
    }

    pub fn v_split_values(&self) -> &[f64] {
        &self.v_split_values
    }

    /// Mutable U split values for subclasses that override `Compute`.
    pub fn u_split_values_mut(&mut self) -> &mut Vec<f64> {
        &mut self.u_split_values
    }

    /// Mutable V split values for subclasses that override `Compute`.
    pub fn v_split_values_mut(&mut self) -> &mut Vec<f64> {
        &mut self.v_split_values
    }

    /// `mySurface` handle.
    pub fn surface(&self) -> Option<&Arc<dyn Surface>> {
        self.surface.as_ref()
    }

    /// Raw status bitfield (`myStatus`).
    pub fn status_bits(&self) -> i32 {
        self.status
    }

    /// Replace `myStatus`.
    pub fn set_status_bits(&mut self, status: i32) {
        self.status = status;
    }

    /// `myStatus |= bits`.
    pub fn or_status_bits(&mut self, bits: i32) {
        self.status |= bits;
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    pub fn res_surfaces(&self) -> &CompositeSurface {
        &self.res_surfaces
    }

    /// Replace `myResSurfaces` (subclass `Build` paths).
    pub fn set_res_surfaces(&mut self, res: CompositeSurface) {
        self.res_surfaces = res;
    }

    /// Replace `mySurface` after knot correction (`SplitSurfaceContinuity`).
    pub fn set_surface(&mut self, s: Arc<dyn Surface>) {
        self.surface = Some(s);
    }

    /// `myNbResultingRow++`.
    pub fn inc_resulting_row(&mut self) {
        self.nb_resulting_row += 1;
    }

    /// `myNbResultingCol++`.
    pub fn inc_resulting_col(&mut self) {
        self.nb_resulting_col += 1;
    }

    /// `myArea` (`SplitSurfaceArea` / Init bounds).
    pub fn area(&self) -> f64 {
        self.area
    }

    /// `myUsize`.
    pub fn usize(&self) -> f64 {
        self.usize
    }

    /// `myVsize`.
    pub fn vsize(&self) -> f64 {
        self.vsize
    }
}

/// `BRepLib_MakeEdge(const Handle(Geom_Curve)& C)` for mid-iso length probes
/// (`ShapeUpgrade_SplitSurface.cxx:145-146`).
fn make_edge_over_curve(curve: &Arc<dyn occt_geom::Curve>) -> Option<crate::shape::Edge> {
    let first = curve.first_parameter();
    let last = curve.last_parameter();
    let build = brep_lib_make_edge::init_3d(curve, first, last)?;
    let b = TopoBuilder::new();
    let mut e = b.make_edge(curve.clone(), first, last);
    brep_lib_make_edge::add_endpoint_vertices(&b, &mut e, &build);
    if build.closed {
        e.0.set_closed(true);
    }
    Some(e)
}

fn insert_split_values(dest: &mut Vec<f64>, values: &[f64]) {
    if values.is_empty() || dest.len() < 2 {
        return;
    }
    let precision = PCONFUSION;
    let mut first = dest[0];
    let mut i = 0usize;
    let len = values.len();
    let mut k = 1usize;
    while k < dest.len() {
        let last = dest[k];
        while i < len {
            if (first + precision) >= values[i] {
                i += 1;
                continue;
            }
            if (last - precision) <= values[i] {
                break;
            }
            dest.insert(k, values[i]);
            k += 1;
            i += 1;
        }
        first = last;
        k += 1;
    }
}

fn snap_surface_knots(knots: &[f64], split: &mut [f64]) {
    // Distinct knots only; approximate First/LastUKnotIndex as full range.
    let mut j = 0usize;
    for ii in 0..split.len() {
        let spval = split[ii];
        while j < knots.len() {
            let knot = knots[j];
            if spval > knot + PCONFUSION {
                j += 1;
                continue;
            }
            if spval < knot - PCONFUSION {
                break;
            }
            split[ii] = knot;
            break;
        }
        if j + 1 >= knots.len() {
            break;
        }
    }
}

/// `ShapeUpgrade_SplitSurface::Build` BSpline/Bezier arm (`cxx:567-604`):
/// `Copy` then `Segment`; on failure, rectangular-trim the copy.
fn segment_or_trim(
    surface: &Arc<dyn Surface>,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    status: &mut i32,
) -> Arc<dyn Surface> {
    // BSpline: `down_cast<Geom_BSplineSurface>(theNew)->Segment(U1,U2,V1,V2)`
    // (`cxx:573-576`); default tolerances are `Precision::PConfusion`.
    if surface.bspline_surface_poles().is_some() {
        if let Some(mut bs) = surface.osculating_bspline() {
            match bs.segment_uv(u1, u2, v1, v2, PCONFUSION, PCONFUSION) {
                Ok(()) => {
                    *status |= SHAPEEXTEND_DONE3;
                    return Arc::new(bs);
                }
                Err(_) => {
                    // catch (`cxx:593-602`): trim `theNew` (post-Segment handle).
                    let the_new: Arc<dyn Surface> = Arc::new(bs);
                    return Arc::new(
                        GeomRectangularTrimmedSurface::uv(the_new, u1, u2, v1, v2)
                            .unwrap_or_else(|_| panic!("SplitSurface BSpline Segment catch")),
                    ) as Arc<dyn Surface>;
                }
            }
        }
    }

    // Bezier: `down_cast<Geom_BezierSurface>(theNew)->Segment(u1,u2,v1,v2)`
    // (`cxx:577-590`); parameters used directly (rln C30).
    if let Some(mut bezier) = clone_bezier_surface(surface) {
        bezier.segment(u1, u2, v1, v2);
        *status |= SHAPEEXTEND_DONE3;
        return Arc::new(bezier);
    }

    // Should not reach for isBSpline||isBezier callers; keep rectangular trim.
    Arc::new(
        GeomRectangularTrimmedSurface::uv(surface.clone(), u1, u2, v1, v2)
            .unwrap_or_else(|_| panic!("SplitSurface segment fallback")),
    ) as Arc<dyn Surface>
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
