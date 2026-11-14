//! `GeomHash_SurfaceHasher` + typed surface hashers (`GeomHash_SurfaceHasher.cxx`,
//! `GeomHash_*SurfaceHasher.pxx`).

use std::sync::Arc;

use occt_core::gp::{GpCone, GpCylinder, GpPln, GpSphere, GpTorus};
use occt_core::precision::{ANGULAR, CONFUSION};

use crate::curve::Curve;
use crate::surface::Surface;

use super::curve_hasher::CurveHasher;
use super::hash_utils::{occt_hash_i32, occt_hash_i64, occt_hash_words, quantized_hash};
use super::primitives::{AxisPlacementHasher, DirectionHasher, PointHasher};

/// `GeomHash_SurfaceHasher` (`GeomHash_SurfaceHasher.hxx:25-40`, `.cxx:44-214`).
#[derive(Debug, Clone, Copy)]
pub struct SurfaceHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for SurfaceHasher {
    fn default() -> Self {
        Self::new(ANGULAR, CONFUSION)
    }
}

impl SurfaceHasher {
    /// `GeomHash_SurfaceHasher(theCompTolerance, theHashTolerance)` (`cxx:44-48`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(Handle(Geom_Surface))` hash (`cxx:52-120`).
    pub fn hash(&self, surf: &Arc<dyn Surface>) -> u64 {
        // Exact-class checks before elementary unwraps that RectangularTrimmed
        // / Offset forward (`cxx:107-116` after elementary in OCCT RTTI; here
        // trait queries answer for the basis so trimmed/offset come first).
        if let Some(basis) = surf.rectangular_trimmed_basis() {
            let (u1, u2) = surf.u_range();
            let (v1, v2) = surf.v_range();
            return self.hash_rect_trimmed(&basis, u1, u2, v1, v2);
        }
        if surf.is_offset_surface() {
            if let (Some(basis), Some(off)) =
                (surf.offset_basis_surface(), surf.offset_distance())
            {
                return self.hash_offset(&basis, off);
            }
        }
        if let Some(pln) = surf.gp_pln() {
            return self.hash_plane(&pln);
        }
        if let Some(cyl) = surf.gp_cylinder() {
            return self.hash_cylinder(&cyl);
        }
        if let Some(cone) = surf.gp_cone() {
            return self.hash_cone(&cone);
        }
        if let Some(sp) = surf.gp_sphere() {
            return self.hash_sphere(&sp);
        }
        if let Some(tor) = surf.gp_torus() {
            return self.hash_torus(&tor);
        }
        if surf.is_surface_of_revolution() {
            if let (Some(basis), Some(axis)) =
                (surf.revolution_basis_curve(), surf.revolution_axis())
            {
                return self.hash_revolution(&basis, axis.location(), axis.direction());
            }
        }
        if surf.is_surface_of_linear_extrusion() {
            if let (Some(basis), Some(dir)) =
                (surf.extrusion_basis_curve(), surf.extrusion_direction())
            {
                return self.hash_extrusion(&basis, &dir);
            }
        }
        if surf.is_bezier_surface() {
            return self.hash_bezier(surf.as_ref());
        }
        if surf.is_bspline_surface() {
            return self.hash_bspline(surf.as_ref());
        }
        // UNPORTED: `Standard_CStringHasher{}(aType->Name())` (`cxx:118-119`).
        // Fail-closed: Arc pointer identity.
        arc_ptr_hash(surf)
    }

    /// `operator()(Handle, Handle)` equal (`cxx:124-214`).
    pub fn eq(&self, a: &Arc<dyn Surface>, b: &Arc<dyn Surface>) -> bool {
        if Arc::ptr_eq(a, b) {
            return true;
        }
        let ka = surface_kind(a.as_ref());
        let kb = surface_kind(b.as_ref());
        if ka != kb {
            return false;
        }
        match ka {
            SurfaceKind::RectTrimmed => {
                let ba = a.rectangular_trimmed_basis().unwrap();
                let bb = b.rectangular_trimmed_basis().unwrap();
                let (u1a, u2a) = a.u_range();
                let (v1a, v2a) = a.v_range();
                let (u1b, u2b) = b.u_range();
                let (v1b, v2b) = b.v_range();
                self.eq_rect_trimmed(&ba, u1a, u2a, v1a, v2a, &bb, u1b, u2b, v1b, v2b)
            }
            SurfaceKind::Offset => {
                let ba = a.offset_basis_surface().unwrap();
                let bb = b.offset_basis_surface().unwrap();
                let oa = a.offset_distance().unwrap();
                let ob = b.offset_distance().unwrap();
                self.eq_offset(&ba, oa, &bb, ob)
            }
            SurfaceKind::Plane => self.eq_plane(&a.gp_pln().unwrap(), &b.gp_pln().unwrap()),
            SurfaceKind::Cylinder => {
                self.eq_cylinder(&a.gp_cylinder().unwrap(), &b.gp_cylinder().unwrap())
            }
            SurfaceKind::Cone => self.eq_cone(&a.gp_cone().unwrap(), &b.gp_cone().unwrap()),
            SurfaceKind::Sphere => self.eq_sphere(&a.gp_sphere().unwrap(), &b.gp_sphere().unwrap()),
            SurfaceKind::Torus => self.eq_torus(&a.gp_torus().unwrap(), &b.gp_torus().unwrap()),
            SurfaceKind::Revolution => {
                let ba = a.revolution_basis_curve().unwrap();
                let bb = b.revolution_basis_curve().unwrap();
                let aa = a.revolution_axis().unwrap();
                let ab = b.revolution_axis().unwrap();
                self.eq_revolution(&ba, &aa, &bb, &ab)
            }
            SurfaceKind::Extrusion => {
                let ba = a.extrusion_basis_curve().unwrap();
                let bb = b.extrusion_basis_curve().unwrap();
                let da = a.extrusion_direction().unwrap();
                let db = b.extrusion_direction().unwrap();
                self.eq_extrusion(&ba, &da, &bb, &db)
            }
            SurfaceKind::Bezier => self.eq_bezier(a.as_ref(), b.as_ref()),
            SurfaceKind::BSpline => self.eq_bspline(a.as_ref(), b.as_ref()),
            SurfaceKind::Unknown => Arc::ptr_eq(a, b),
        }
    }

    /// `GeomHash_PlaneHasher` (`GeomHash_PlaneHasher.pxx:1154-1166`).
    fn hash_plane(&self, pln: &GpPln) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.hash(&pln.position().ax2())
    }

    fn eq_plane(&self, a: &GpPln, b: &GpPln) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position().ax2(), &b.position().ax2())
    }

    /// `GeomHash_CylindricalSurfaceHasher` (`pxx:660-678`).
    fn hash_cylinder(&self, c: &GpCylinder) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(&c.position().ax2()),
            quantized_hash(c.radius(), self.hash_tolerance),
        ])
    }

    fn eq_cylinder(&self, a: &GpCylinder, b: &GpCylinder) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position().ax2(), &b.position().ax2())
            && (a.radius() - b.radius()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_ConicalSurfaceHasher` (`pxx:598-618`).
    fn hash_cone(&self, c: &GpCone) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(&c.position().ax2()),
            quantized_hash(c.radius(), self.hash_tolerance),
            quantized_hash(c.semi_angle(), self.hash_tolerance),
        ])
    }

    fn eq_cone(&self, a: &GpCone, b: &GpCone) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position().ax2(), &b.position().ax2())
            && (a.radius() - b.radius()).abs() <= self.comp_tolerance
            && (a.semi_angle() - b.semi_angle()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_SphericalSurfaceHasher` (`pxx:1348-1366`).
    fn hash_sphere(&self, s: &GpSphere) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(&s.position().ax2()),
            quantized_hash(s.radius(), self.hash_tolerance),
        ])
    }

    fn eq_sphere(&self, a: &GpSphere, b: &GpSphere) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position().ax2(), &b.position().ax2())
            && (a.radius() - b.radius()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_ToroidalSurfaceHasher` (`pxx:1539-1559`).
    fn hash_torus(&self, t: &GpTorus) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(&t.position().ax2()),
            quantized_hash(t.major_radius(), self.hash_tolerance),
            quantized_hash(t.minor_radius(), self.hash_tolerance),
        ])
    }

    fn eq_torus(&self, a: &GpTorus, b: &GpTorus) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position().ax2(), &b.position().ax2())
            && (a.major_radius() - b.major_radius()).abs() <= self.comp_tolerance
            && (a.minor_radius() - b.minor_radius()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_SurfaceOfRevolutionHasher` (`pxx:1470-1497`).
    fn hash_revolution(
        &self,
        basis: &Arc<dyn Curve>,
        loc: &occt_core::gp::GpPnt,
        dir: &occt_core::gp::GpDir,
    ) -> u64 {
        let ch = CurveHasher::new(self.comp_tolerance, self.hash_tolerance);
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[ch.hash(basis), ph.hash(loc), dh.hash(dir)])
    }

    fn eq_revolution(
        &self,
        ba: &Arc<dyn Curve>,
        aa: &occt_core::gp::GpAx1,
        bb: &Arc<dyn Curve>,
        ab: &occt_core::gp::GpAx1,
    ) -> bool {
        let ch = CurveHasher::new(self.comp_tolerance, self.hash_tolerance);
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        ch.eq(ba, bb)
            && ph.eq(aa.location(), ab.location())
            && dh.eq(aa.direction(), ab.direction())
    }

    /// `GeomHash_SurfaceOfLinearExtrusionHasher` (`pxx:1408-1427`).
    fn hash_extrusion(&self, basis: &Arc<dyn Curve>, dir: &occt_core::gp::GpDir) -> u64 {
        let ch = CurveHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[ch.hash(basis), dh.hash(dir)])
    }

    fn eq_extrusion(
        &self,
        ba: &Arc<dyn Curve>,
        da: &occt_core::gp::GpDir,
        bb: &Arc<dyn Curve>,
        db: &occt_core::gp::GpDir,
    ) -> bool {
        let ch = CurveHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        ch.eq(ba, bb) && dh.eq(da, db)
    }

    /// `GeomHash_BezierSurfaceHasher` (`pxx:195-255`).
    fn hash_bezier(&self, s: &dyn Surface) -> u64 {
        let (ur, vr) = s
            .bezier_weights()
            .map(|(_, u, v)| (u, v))
            .unwrap_or((false, false));
        let flags = (ur as i32) | ((vr as i32) << 1);
        occt_hash_words(&[
            occt_hash_i32(s.u_degree()),
            occt_hash_i32(s.v_degree()),
            occt_hash_i32(s.nb_u_poles()),
            occt_hash_i32(s.nb_v_poles()),
            occt_hash_i32(flags),
        ])
    }

    fn eq_bezier(&self, a: &dyn Surface, b: &dyn Surface) -> bool {
        if a.u_degree() != b.u_degree() || a.v_degree() != b.v_degree() {
            return false;
        }
        let wa = a.bezier_weights();
        let wb = b.bezier_weights();
        let (ura, vra) = wa.as_ref().map(|(_, u, v)| (*u, *v)).unwrap_or((false, false));
        let (urb, vrb) = wb.as_ref().map(|(_, u, v)| (*u, *v)).unwrap_or((false, false));
        if ura != urb || vra != vrb {
            return false;
        }
        let Some((pa, nu_a, nv_a)) = a.bezier_control_grid() else {
            return false;
        };
        let Some((pb, nu_b, nv_b)) = b.bezier_control_grid() else {
            return false;
        };
        if nu_a != nu_b || nv_a != nv_b || pa.len() != pb.len() {
            return false;
        }
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        for i in 0..nu_a {
            for j in 0..nv_a {
                let idx = i * nv_a + j;
                if !ph.eq(&pa[idx], &pb[idx]) {
                    return false;
                }
            }
        }
        if ura || vra {
            let Some((wa, _, _)) = wa else {
                return false;
            };
            let Some((wb, _, _)) = wb else {
                return false;
            };
            if wa.len() != wb.len() {
                return false;
            }
            for (x, y) in wa.iter().zip(wb.iter()) {
                if (x - y).abs() > self.comp_tolerance {
                    return false;
                }
            }
        }
        true
    }

    /// `GeomHash_BSplineSurfaceHasher` (`pxx:406-495`).
    fn hash_bspline(&self, s: &dyn Surface) -> u64 {
        let Some(bs) = s.osculating_bspline() else {
            return 0;
        };
        let (uk, _) = bs.distinct_knots_and_mults_u();
        let (vk, _) = bs.distinct_knots_and_mults_v();
        let ur = bs.is_u_rational();
        let vr = bs.is_v_rational();
        let flags = (ur as i32) | ((vr as i32) << 1);
        occt_hash_words(&[
            occt_hash_i32(bs.deg_u() as i32),
            occt_hash_i32(bs.deg_v() as i32),
            occt_hash_i32(bs.nb_poles_u() as i32),
            occt_hash_i32(bs.nb_poles_v() as i32),
            occt_hash_i32(uk.len() as i32),
            occt_hash_i32(vk.len() as i32),
            occt_hash_i32(flags),
        ])
    }

    fn eq_bspline(&self, a: &dyn Surface, b: &dyn Surface) -> bool {
        let Some(sa) = a.osculating_bspline() else {
            return false;
        };
        let Some(sb) = b.osculating_bspline() else {
            return false;
        };
        if sa.deg_u() != sb.deg_u() || sa.deg_v() != sb.deg_v() {
            return false;
        }
        let (uka, uma) = sa.distinct_knots_and_mults_u();
        let (ukb, umb) = sb.distinct_knots_and_mults_u();
        let (vka, vma) = sa.distinct_knots_and_mults_v();
        let (vkb, vmb) = sb.distinct_knots_and_mults_v();
        if uka.len() != ukb.len() || vka.len() != vkb.len() {
            return false;
        }
        for i in 0..uka.len() {
            if (uka[i] - ukb[i]).abs() > self.comp_tolerance || uma[i] != umb[i] {
                return false;
            }
        }
        for i in 0..vka.len() {
            if (vka[i] - vkb[i]).abs() > self.comp_tolerance || vma[i] != vmb[i] {
                return false;
            }
        }
        if sa.is_u_rational() != sb.is_u_rational() || sa.is_v_rational() != sb.is_v_rational() {
            return false;
        }
        if sa.nb_poles_u() != sb.nb_poles_u() || sa.nb_poles_v() != sb.nb_poles_v() {
            return false;
        }
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        for i in 0..sa.nb_poles_u() {
            for j in 0..sa.nb_poles_v() {
                if !ph.eq(&sa.poles[i][j], &sb.poles[i][j]) {
                    return false;
                }
            }
        }
        if sa.is_u_rational() || sa.is_v_rational() {
            let wa = sa.weights.as_ref();
            let wb = sb.weights.as_ref();
            match (wa, wb) {
                (Some(wa), Some(wb)) => {
                    for i in 0..sa.nb_poles_u() {
                        for j in 0..sa.nb_poles_v() {
                            if (wa[i][j] - wb[i][j]).abs() > self.comp_tolerance {
                                return false;
                            }
                        }
                    }
                }
                _ => return false,
            }
        }
        true
    }

    /// `GeomHash_RectangularTrimmedSurfaceHasher` (`pxx:1267-1306`).
    fn hash_rect_trimmed(
        &self,
        basis: &Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
    ) -> u64 {
        occt_hash_words(&[
            self.hash(basis),
            quantized_hash(u1, self.hash_tolerance),
            quantized_hash(u2, self.hash_tolerance),
            quantized_hash(v1, self.hash_tolerance),
            quantized_hash(v2, self.hash_tolerance),
        ])
    }

    #[allow(clippy::too_many_arguments)]
    fn eq_rect_trimmed(
        &self,
        ba: &Arc<dyn Surface>,
        u1a: f64,
        u2a: f64,
        v1a: f64,
        v2a: f64,
        bb: &Arc<dyn Surface>,
        u1b: f64,
        u2b: f64,
        v1b: f64,
        v2b: f64,
    ) -> bool {
        self.eq(ba, bb)
            && (u1a - u1b).abs() <= self.comp_tolerance
            && (u2a - u2b).abs() <= self.comp_tolerance
            && (v1a - v1b).abs() <= self.comp_tolerance
            && (v2a - v2b).abs() <= self.comp_tolerance
    }

    /// `GeomHash_OffsetSurfaceHasher` (`pxx:1033-1052`).
    fn hash_offset(&self, basis: &Arc<dyn Surface>, offset: f64) -> u64 {
        occt_hash_words(&[self.hash(basis), quantized_hash(offset, self.hash_tolerance)])
    }

    fn eq_offset(
        &self,
        ba: &Arc<dyn Surface>,
        oa: f64,
        bb: &Arc<dyn Surface>,
        ob: f64,
    ) -> bool {
        self.eq(ba, bb) && (oa - ob).abs() <= self.comp_tolerance
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SurfaceKind {
    Plane,
    Cylinder,
    Cone,
    Sphere,
    Torus,
    Revolution,
    Extrusion,
    Bezier,
    BSpline,
    RectTrimmed,
    Offset,
    Unknown,
}

fn surface_kind(s: &dyn Surface) -> SurfaceKind {
    if s.rectangular_trimmed_basis().is_some() {
        return SurfaceKind::RectTrimmed;
    }
    if s.is_offset_surface() {
        return SurfaceKind::Offset;
    }
    if s.gp_pln().is_some() {
        return SurfaceKind::Plane;
    }
    if s.gp_cylinder().is_some() {
        return SurfaceKind::Cylinder;
    }
    if s.gp_cone().is_some() {
        return SurfaceKind::Cone;
    }
    if s.gp_sphere().is_some() {
        return SurfaceKind::Sphere;
    }
    if s.gp_torus().is_some() {
        return SurfaceKind::Torus;
    }
    if s.is_surface_of_revolution() {
        return SurfaceKind::Revolution;
    }
    if s.is_surface_of_linear_extrusion() {
        return SurfaceKind::Extrusion;
    }
    if s.is_bezier_surface() {
        return SurfaceKind::Bezier;
    }
    if s.is_bspline_surface() {
        return SurfaceKind::BSpline;
    }
    SurfaceKind::Unknown
}

fn arc_ptr_hash(surf: &Arc<dyn Surface>) -> u64 {
    occt_hash_i64(Arc::as_ptr(surf) as *const () as usize as i64)
}
