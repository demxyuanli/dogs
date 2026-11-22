//! `BinTools_SurfaceSet` — binary surface table.
//! Source: `BinTools_SurfaceSet.cxx` (tags PLANE=1 .. OFFSET=11, OCCT 8.0.1).

use std::sync::Arc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::gp::{
    GpAx1, GpAx3, GpCone, GpCylinder, GpDir, GpPln, GpPnt, GpSphere, GpTorus,
};
use occt_geom::bezier_surface::GeomBezierSurface;
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::cone::GeomCone;
use occt_geom::cylinder::GeomCylinder;
use occt_geom::offset_surface::GeomOffsetSurface;
use occt_geom::plane::GeomPlane;
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::sphere::GeomSphere;
use occt_geom::surface::Surface;
use occt_geom::surface_of_linear_extrusion::GeomSurfaceOfLinearExtrusion;
use occt_geom::surface_of_revolution::GeomSurfaceOfRevolution;
use occt_geom::torus::GeomTorus;

use super::curve_set::{read_curve, write_curve};
use super::istream::{BinIStream, BinStreamError};
use super::ostream::BinOStream;

const PLANE: u8 = 1;
const CYLINDER: u8 = 2;
const CONE: u8 = 3;
const SPHERE: u8 = 4;
const TORUS: u8 = 5;
const LINEAREXTRUSION: u8 = 6;
const REVOLUTION: u8 = 7;
const BEZIER: u8 = 8;
const BSPLINE: u8 = 9;
const RECTANGULAR: u8 = 10;
const OFFSET: u8 = 11;

/// Indexed set of surfaces (`BinTools_SurfaceSet`).
#[derive(Default, Clone)]
pub struct BinSurfaceSet {
    surfaces: Vec<Arc<dyn Surface>>,
}

impl BinSurfaceSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.surfaces.clear();
    }

    pub fn add(&mut self, s: Arc<dyn Surface>) -> usize {
        if let Some(i) = self.index(&s) {
            return i;
        }
        self.surfaces.push(s);
        self.surfaces.len()
    }

    pub fn surface(&self, i: usize) -> Option<Arc<dyn Surface>> {
        if i == 0 {
            return None;
        }
        self.surfaces.get(i - 1).cloned()
    }

    pub fn index(&self, s: &Arc<dyn Surface>) -> Option<usize> {
        self.surfaces
            .iter()
            .position(|x| Arc::ptr_eq(x, s))
            .map(|p| p + 1)
    }

    pub fn extent(&self) -> usize {
        self.surfaces.len()
    }

    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("Surfaces {}\n", self.surfaces.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for s in &self.surfaces {
            write_surface(s.as_ref(), out);
        }
    }

    pub fn read(&mut self, data: &[u8]) -> Result<(), BinSurfaceError> {
        let mut is = BinIStream::new(data);
        self.read_stream(&mut is)
    }

    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinSurfaceError> {
        self.clear();
        let nb = super::ascii_header::read_named_count(is, "Surfaces")
            .map_err(|_| BinSurfaceError::NotASurfaceTable)?;
        for _ in 0..nb {
            let s = read_surface(is)?;
            self.surfaces.push(s);
        }
        Ok(())
    }
}

/// Errors from `BinSurfaceSet::Read`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinSurfaceError {
    NotASurfaceTable,
    Eof,
    UnknownType(u8),
    BadGeometry,
}

impl std::fmt::Display for BinSurfaceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotASurfaceTable => {
                write!(f, "BinTools_SurfaceSet::Read: Not a surface table")
            }
            Self::Eof => write!(f, "BinTools_SurfaceSet::Read: unexpected EOF"),
            Self::UnknownType(t) => write!(f, "UNKNOWN SURFACE TYPE {t}"),
            Self::BadGeometry => write!(f, "BinTools_SurfaceSet: bad geometry"),
        }
    }
}

impl std::error::Error for BinSurfaceError {}

impl From<BinStreamError> for BinSurfaceError {
    fn from(e: BinStreamError) -> Self {
        match e {
            BinStreamError::Eof => Self::Eof,
            _ => Self::BadGeometry,
        }
    }
}

impl From<super::curve_set::BinCurveError> for BinSurfaceError {
    fn from(_: super::curve_set::BinCurveError) -> Self {
        Self::BadGeometry
    }
}

/// `BinTools_SurfaceSet::WriteSurface`.
pub fn write_surface(s: &dyn Surface, out: &mut BinOStream) {
    if s.rectangular_trimmed_basis().is_some() {
        write_rectangular(s, out);
        return;
    }
    if s.is_offset_surface() {
        write_offset(s, out);
        return;
    }
    if s.is_surface_of_linear_extrusion() {
        write_extrusion(s, out);
        return;
    }
    if s.is_surface_of_revolution() {
        write_revolution(s, out);
        return;
    }
    if let Some(pl) = s.gp_pln() {
        write_plane(&pl, out);
        return;
    }
    if let Some(cy) = s.gp_cylinder() {
        write_cylinder(&cy, out);
        return;
    }
    if let Some(co) = s.gp_cone() {
        write_cone(&co, out);
        return;
    }
    if let Some(sp) = s.gp_sphere() {
        write_sphere(&sp, out);
        return;
    }
    if let Some(to) = s.gp_torus() {
        write_torus(&to, out);
        return;
    }
    if s.is_bezier_surface() {
        write_bezier(s, out);
        return;
    }
    if let Some(b) = s.osculating_bspline() {
        write_bspline(&b, out);
        return;
    }
    // UndefinedTypeHandler → type 0
    out.write_byte(0);
}

/// `BinTools_SurfaceSet::ReadSurface`.
pub fn read_surface(is: &mut BinIStream<'_>) -> Result<Arc<dyn Surface>, BinSurfaceError> {
    let stype = is.read_byte()?;
    match stype {
        PLANE => Ok(Arc::new(GeomPlane::new(GpPln::new(read_ax3(is)?)))),
        CYLINDER => {
            let a = read_ax3(is)?;
            let r = is.read_real()?;
            let c = GpCylinder::new(a, r).map_err(|_| BinSurfaceError::BadGeometry)?;
            Ok(Arc::new(GeomCylinder::new(c)))
        }
        CONE => {
            let a = read_ax3(is)?;
            let r = is.read_real()?;
            let ang = is.read_real()?;
            // OCCT: Geom_ConicalSurface(A, Ang, R); port GpCone::new(pos, radius, ang).
            let c = GpCone::new(a, r, ang).map_err(|_| BinSurfaceError::BadGeometry)?;
            Ok(Arc::new(GeomCone::new(c)))
        }
        SPHERE => {
            let a = read_ax3(is)?;
            let r = is.read_real()?;
            let s = GpSphere::new(a, r).map_err(|_| BinSurfaceError::BadGeometry)?;
            Ok(Arc::new(GeomSphere::new(s)))
        }
        TORUS => {
            let a = read_ax3(is)?;
            let r1 = is.read_real()?;
            let r2 = is.read_real()?;
            let t = GpTorus::new(a, r1, r2).map_err(|_| BinSurfaceError::BadGeometry)?;
            Ok(Arc::new(GeomTorus::new(t)))
        }
        LINEAREXTRUSION => {
            let d = read_dir(is)?;
            let c = read_curve(is)?;
            Ok(Arc::new(GeomSurfaceOfLinearExtrusion::new(c, d)))
        }
        REVOLUTION => {
            let p = is.read_pnt()?;
            let d = read_dir(is)?;
            let c = read_curve(is)?;
            Ok(Arc::new(GeomSurfaceOfRevolution::new(c, GpAx1::new(p, d))))
        }
        RECTANGULAR => {
            let u1 = is.read_real()?;
            let u2 = is.read_real()?;
            let v1 = is.read_real()?;
            let v2 = is.read_real()?;
            let basis = read_surface(is)?;
            let s = GeomRectangularTrimmedSurface::uv(basis, u1, u2, v1, v2)
                .map_err(|_| BinSurfaceError::BadGeometry)?;
            Ok(Arc::new(s))
        }
        OFFSET => {
            let o = is.read_real()?;
            let basis = read_surface(is)?;
            Ok(Arc::new(GeomOffsetSurface::new(basis, o)))
        }
        BEZIER => Ok(Arc::new(read_bezier(is)?)),
        BSPLINE => Ok(Arc::new(read_bspline(is)?)),
        t => Err(BinSurfaceError::UnknownType(t)),
    }
}

fn write_bezier(s: &dyn Surface, out: &mut BinOStream) {
    let Some((poles, n_u, n_v)) = s.bezier_control_grid() else {
        out.write_byte(0);
        return;
    };
    let (weights, urational, vrational) = match s.bezier_weights() {
        Some((w, ur, vr)) => (Some(w), ur, vr),
        None => (None, false, false),
    };
    out.write_byte(BEZIER);
    out.write_bool(urational);
    out.write_bool(vrational);
    out.write_ext_char((n_u.saturating_sub(1)) as i16);
    out.write_ext_char((n_v.saturating_sub(1)) as i16);
    for i in 0..n_u {
        for j in 0..n_v {
            let idx = i * n_v + j;
            out.write_pnt(&poles[idx]);
            if urational || vrational {
                out.write_real(weights.as_ref().map(|w| w[idx]).unwrap_or(1.0));
            }
        }
    }
}

fn write_bspline(b: &GeomBSplineSurface, out: &mut BinOStream) {
    let urational = b.is_u_rational();
    let vrational = b.is_v_rational();
    out.write_byte(BSPLINE);
    out.write_bool(urational);
    out.write_bool(vrational);
    out.write_bool(b.u_periodic());
    out.write_bool(b.v_periodic());
    out.write_ext_char(b.deg_u() as i16);
    out.write_ext_char(b.deg_v() as i16);
    let nu = b.nb_poles_u();
    let nv = b.nb_poles_v();
    out.write_integer(nu as i32);
    out.write_integer(nv as i32);
    let (uk, um) = b.distinct_knots_and_mults_u();
    let (vk, vm) = b.distinct_knots_and_mults_v();
    out.write_integer(uk.len() as i32);
    out.write_integer(vk.len() as i32);
    for i in 0..nu {
        for j in 0..nv {
            out.write_pnt(&b.pole(i, j));
            if urational || vrational {
                out.write_real(b.weight(i, j));
            }
        }
    }
    for i in 0..uk.len() {
        out.write_real(uk[i]);
        out.write_integer(um[i]);
    }
    for i in 0..vk.len() {
        out.write_real(vk[i]);
        out.write_integer(vm[i]);
    }
}

fn read_bezier(is: &mut BinIStream<'_>) -> Result<GeomBezierSurface, BinSurfaceError> {
    let urational = is.read_bool()?;
    let vrational = is.read_bool()?;
    let udegree = is.read_ext_char()? as usize;
    let vdegree = is.read_ext_char()? as usize;
    let n_u = udegree + 1;
    let n_v = vdegree + 1;
    let mut poles = Vec::with_capacity(n_u * n_v);
    let mut weights = if urational || vrational {
        Some(Vec::with_capacity(n_u * n_v))
    } else {
        None
    };
    for _ in 0..n_u {
        for _ in 0..n_v {
            poles.push(is.read_pnt()?);
            if let Some(w) = weights.as_mut() {
                w.push(is.read_real()?);
            }
        }
    }
    if let Some(w) = weights {
        GeomBezierSurface::with_weights(poles, n_u, n_v, w).map_err(|_| BinSurfaceError::BadGeometry)
    } else {
        GeomBezierSurface::new(poles, n_u, n_v).map_err(|_| BinSurfaceError::BadGeometry)
    }
}

fn read_bspline(is: &mut BinIStream<'_>) -> Result<GeomBSplineSurface, BinSurfaceError> {
    let urational = is.read_bool()?;
    let vrational = is.read_bool()?;
    let uperiodic = is.read_bool()?;
    let vperiodic = is.read_bool()?;
    let udegree = is.read_ext_char()? as usize;
    let vdegree = is.read_ext_char()? as usize;
    let nbupoles = is.read_integer()? as usize;
    let nbvpoles = is.read_integer()? as usize;
    let nbuknots = is.read_integer()? as usize;
    let nbvknots = is.read_integer()? as usize;
    let mut poles = vec![vec![GpPnt::zero(); nbvpoles]; nbupoles];
    let mut weights = if urational || vrational {
        Some(vec![vec![1.0; nbvpoles]; nbupoles])
    } else {
        None
    };
    for i in 0..nbupoles {
        for j in 0..nbvpoles {
            poles[i][j] = is.read_pnt()?;
            if let Some(w) = weights.as_mut() {
                w[i][j] = is.read_real()?;
            }
        }
    }
    let mut uknots = Vec::with_capacity(nbuknots);
    let mut umults = Vec::with_capacity(nbuknots);
    for _ in 0..nbuknots {
        uknots.push(is.read_real()?);
        umults.push(is.read_integer()?);
    }
    let mut vknots = Vec::with_capacity(nbvknots);
    let mut vmults = Vec::with_capacity(nbvknots);
    for _ in 0..nbvknots {
        vknots.push(is.read_real()?);
        vmults.push(is.read_integer()?);
    }
    let flat_u = knot_sequence(&uknots, &umults, udegree as i32);
    let flat_v = knot_sequence(&vknots, &vmults, vdegree as i32);
    Ok(GeomBSplineSurface::from_parts(
        poles,
        weights,
        flat_u,
        flat_v,
        udegree,
        vdegree,
        uperiodic,
        vperiodic,
    ))
}

fn write_ax3_frame(origin: &GpPnt, axis: &GpDir, x: &GpDir, y: &GpDir, out: &mut BinOStream) {
    out.write_pnt(origin);
    out.write_dir(axis);
    out.write_dir(x);
    out.write_dir(y);
}

fn write_plane(pl: &GpPln, out: &mut BinOStream) {
    out.write_byte(PLANE);
    let a = pl.axis();
    let xa = pl.x_axis();
    let ya = pl.y_axis();
    write_ax3_frame(&pl.location(), a.direction(), xa.direction(), ya.direction(), out);
}

fn write_cylinder(c: &GpCylinder, out: &mut BinOStream) {
    out.write_byte(CYLINDER);
    let a = c.axis();
    let xa = c.x_axis();
    let ya = c.y_axis();
    write_ax3_frame(&c.location(), a.direction(), xa.direction(), ya.direction(), out);
    out.write_real(c.radius());
}

fn write_cone(c: &GpCone, out: &mut BinOStream) {
    out.write_byte(CONE);
    let a = c.axis();
    let xa = c.x_axis();
    let ya = c.y_axis();
    write_ax3_frame(&c.location(), a.direction(), xa.direction(), ya.direction(), out);
    out.write_real(c.radius());
    out.write_real(c.semi_angle());
}

fn write_sphere(s: &GpSphere, out: &mut BinOStream) {
    out.write_byte(SPHERE);
    let pos = s.position();
    let a = pos.axis();
    let xa = s.x_axis();
    let ya = s.y_axis();
    write_ax3_frame(&s.location(), a.direction(), xa.direction(), ya.direction(), out);
    out.write_real(s.radius());
}

fn write_torus(t: &GpTorus, out: &mut BinOStream) {
    out.write_byte(TORUS);
    let a = t.axis();
    let xa = t.x_axis();
    let ya = t.y_axis();
    write_ax3_frame(&t.location(), a.direction(), xa.direction(), ya.direction(), out);
    out.write_real(t.major_radius());
    out.write_real(t.minor_radius());
}

fn write_extrusion(s: &dyn Surface, out: &mut BinOStream) {
    let Some(dir) = s.extrusion_direction() else {
        out.write_byte(0);
        return;
    };
    let Some(basis) = s.extrusion_basis_curve() else {
        out.write_byte(0);
        return;
    };
    out.write_byte(LINEAREXTRUSION);
    out.write_dir(&dir);
    write_curve(basis.as_ref(), out);
}

fn write_revolution(s: &dyn Surface, out: &mut BinOStream) {
    let Some(axis) = s.revolution_axis() else {
        out.write_byte(0);
        return;
    };
    let Some(basis) = s.revolution_basis_curve() else {
        out.write_byte(0);
        return;
    };
    out.write_byte(REVOLUTION);
    out.write_pnt(axis.location());
    out.write_dir(axis.direction());
    write_curve(basis.as_ref(), out);
}

fn write_rectangular(s: &dyn Surface, out: &mut BinOStream) {
    let Some((u1, u2, v1, v2, _, _)) = s.rectangular_trimmed_spec() else {
        out.write_byte(0);
        return;
    };
    let Some(basis) = s.rectangular_trimmed_basis() else {
        out.write_byte(0);
        return;
    };
    out.write_byte(RECTANGULAR);
    out.write_real(u1);
    out.write_real(u2);
    out.write_real(v1);
    out.write_real(v2);
    write_surface(basis.as_ref(), out);
}

fn write_offset(s: &dyn Surface, out: &mut BinOStream) {
    let Some(o) = s.offset_distance() else {
        out.write_byte(0);
        return;
    };
    let Some(basis) = s.offset_basis_surface() else {
        out.write_byte(0);
        return;
    };
    out.write_byte(OFFSET);
    out.write_real(o);
    write_surface(basis.as_ref(), out);
}

fn read_dir(is: &mut BinIStream<'_>) -> Result<GpDir, BinSurfaceError> {
    let x = is.read_real()?;
    let y = is.read_real()?;
    let z = is.read_real()?;
    Ok(GpDir::new(x, y, z).unwrap_or_else(|_| GpDir::new(1.0, 0.0, 0.0).unwrap()))
}

fn read_ax3(is: &mut BinIStream<'_>) -> Result<GpAx3, BinSurfaceError> {
    let p = is.read_pnt()?;
    let a = read_dir(is)?;
    let ax = read_dir(is)?;
    let ay = read_dir(is)?;
    let mut ax3 = GpAx3::new(p, a, &ax).unwrap_or_else(|_| {
        GpAx3::from_point_dir(p, a).unwrap_or_else(|_| {
            GpAx3::new(
                GpPnt::zero(),
                GpDir::new(0.0, 0.0, 1.0).expect("Z"),
                &GpDir::new(1.0, 0.0, 0.0).expect("X"),
            )
            .expect("std Ax3")
        })
    });
    if ay.dot_cross(&a, &ax) < 0.0 {
        ax3.y_reverse();
    }
    Ok(ax3)
}
