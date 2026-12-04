//! `GeomTools_SurfaceSet` — compact Print/Read of surfaces for `.brep`.
//!
//! Source: `GeomTools_SurfaceSet.cxx` (tags PLANE=1 .. OFFSET=11, OCCT 8.0.1).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::bspl::knots::knot_sequence_periodic;
use occt_core::gp::{
    GpAx1, GpAx3, GpCone, GpCylinder, GpDir, GpPln, GpPnt, GpSphere, GpTorus,
};

use crate::bezier_surface::GeomBezierSurface;
use crate::bspline_surface::GeomBSplineSurface;
use crate::cone::GeomCone;
use crate::cylinder::GeomCylinder;
use crate::offset_surface::GeomOffsetSurface;
use crate::plane::GeomPlane;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::surface_of_linear_extrusion::GeomSurfaceOfLinearExtrusion;
use crate::surface_of_revolution::GeomSurfaceOfRevolution;
use crate::torus::GeomTorus;

use super::curve_set::{print_curve, read_curve};
use super::get_real::{get_real, read_dir, read_pnt, tokenize, write_dir, write_pnt, write_real};

const PLANE: i32 = 1;
const CYLINDER: i32 = 2;
const CONE: i32 = 3;
const SPHERE: i32 = 4;
const TORUS: i32 = 5;
const LINEAREXTRUSION: i32 = 6;
const REVOLUTION: i32 = 7;
const BEZIER: i32 = 8;
const BSPLINE: i32 = 9;
const RECTANGULAR: i32 = 10;
const OFFSET: i32 = 11;

/// Indexed set of surfaces (`GeomTools_SurfaceSet`).
///
/// Null slots preserve 1-based indices after a failed `ReadSurface`
/// (`GeomTools_SurfaceSet.cxx` unconditional `myMap.Add`).
#[derive(Default, Clone)]
pub struct SurfaceSet {
    surfaces: Vec<Option<Arc<dyn Surface>>>,
    /// `myMap` (`GeomTools_SurfaceSet.cxx`): handle identity -> 1-based index,
    /// the same pointer key the `Arc::ptr_eq` scan answered.
    by_ptr: HashMap<usize, usize>,
}

/// Handle identity key: the pointee address of an `Arc<dyn _>`.
fn ptr_key<T: ?Sized>(c: &Arc<T>) -> usize {
    Arc::as_ptr(c) as *const () as usize
}

impl SurfaceSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.surfaces.clear();
        self.by_ptr.clear();
    }

    /// Rebuild [`Self::by_ptr`] after slots were pushed without going through
    /// [`Self::add`] (the `Read` path preserves null slots verbatim).
    fn reindex(&mut self) {
        self.by_ptr.clear();
        for (i, slot) in self.surfaces.iter().enumerate() {
            if let Some(s) = slot {
                self.by_ptr.insert(ptr_key(s), i + 1);
            }
        }
    }

    pub fn add(&mut self, s: Arc<dyn Surface>) -> usize {
        let key = ptr_key(&s);
        if let Some(&i) = self.by_ptr.get(&key) {
            return i;
        }
        self.surfaces.push(Some(s));
        let i = self.surfaces.len();
        self.by_ptr.insert(key, i);
        i
    }

    pub fn add_null(&mut self) -> usize {
        self.surfaces.push(None);
        self.surfaces.len()
    }

    pub fn surface(&self, i: usize) -> Option<Arc<dyn Surface>> {
        if i == 0 {
            return None;
        }
        self.surfaces.get(i - 1).and_then(|s| s.clone())
    }

    pub fn index(&self, s: &Arc<dyn Surface>) -> Option<usize> {
        self.by_ptr.get(&ptr_key(s)).copied()
    }

    pub fn extent(&self) -> usize {
        self.surfaces.len()
    }

    /// Compact write (`GeomTools_SurfaceSet::Write`).
    pub fn write(&self, out: &mut String) {
        out.push_str("Surfaces ");
        out.push_str(&self.surfaces.len().to_string());
        out.push('\n');
        for s in &self.surfaces {
            match s {
                Some(s) => print_surface(s.as_ref(), out, true),
                None => out.push_str("0\n"),
            }
        }
    }

    /// Compact read (`GeomTools_SurfaceSet::Read`).
    pub fn read(&mut self, input: &str) {
        self.clear();
        let mut tokens = tokenize(input).peekable();
        let Some(hdr) = tokens.next() else {
            return;
        };
        if hdr != "Surfaces" {
            return;
        }
        let nb = get_real(&mut tokens) as i32;
        for _ in 0..nb {
            match read_surface(&mut tokens) {
                Some(s) => self.surfaces.push(Some(s)),
                None => self.surfaces.push(None),
            }
        }
        self.reindex();
    }
}

/// `GeomTools_SurfaceSet::PrintSurface` (`cxx:545-603`).
pub fn print_surface(s: &dyn Surface, out: &mut String, compact: bool) {
    if s.rectangular_trimmed_basis().is_some() {
        print_rectangular(s, out, compact);
        return;
    }
    if s.is_offset_surface() {
        print_offset(s, out, compact);
        return;
    }
    if s.is_surface_of_linear_extrusion() {
        print_extrusion(s, out, compact);
        return;
    }
    if s.is_surface_of_revolution() {
        print_revolution(s, out, compact);
        return;
    }
    if let Some(pl) = s.gp_pln() {
        print_plane(&pl, out, compact);
        return;
    }
    if let Some(cy) = s.gp_cylinder() {
        print_cylinder(&cy, out, compact);
        return;
    }
    if let Some(co) = s.gp_cone() {
        print_cone(&co, out, compact);
        return;
    }
    if let Some(sp) = s.gp_sphere() {
        print_sphere(&sp, out, compact);
        return;
    }
    if let Some(to) = s.gp_torus() {
        print_torus(&to, out, compact);
        return;
    }
    if s.is_bezier_surface() {
        print_bezier(s, out, compact);
        return;
    }
    if let Some(b) = s.osculating_bspline() {
        print_bspline(&b, out, compact);
        return;
    }
    super::get_undefined_type_handler().print_surface(s, out, compact);
}

/// `GeomTools_SurfaceSet::ReadSurface` (`cxx:915-1010`).
pub fn read_surface(tokens: &mut dyn Iterator<Item = String>) -> Option<Arc<dyn Surface>> {
    let stype = get_real(tokens) as i32;
    match stype {
        PLANE => Some(Arc::new(GeomPlane::new(GpPln::new(read_ax3(tokens)?)))),
        CYLINDER => {
            let a = read_ax3(tokens)?;
            let r = get_real(tokens);
            GpCylinder::new(a, r)
                .ok()
                .map(|c| Arc::new(GeomCylinder::new(c)) as Arc<dyn Surface>)
        }
        CONE => {
            let a = read_ax3(tokens)?;
            let r = get_real(tokens);
            let ang = get_real(tokens);
            GpCone::new(a, r, ang)
                .ok()
                .map(|c| Arc::new(GeomCone::new(c)) as Arc<dyn Surface>)
        }
        SPHERE => {
            let a = read_ax3(tokens)?;
            let r = get_real(tokens);
            GpSphere::new(a, r)
                .ok()
                .map(|s| Arc::new(GeomSphere::new(s)) as Arc<dyn Surface>)
        }
        TORUS => {
            let a = read_ax3(tokens)?;
            let r1 = get_real(tokens);
            let r2 = get_real(tokens);
            GpTorus::new(a, r1, r2)
                .ok()
                .map(|t| Arc::new(GeomTorus::new(t)) as Arc<dyn Surface>)
        }
        LINEAREXTRUSION => {
            let d = read_dir(tokens)?;
            let c = read_curve(tokens)?;
            Some(Arc::new(GeomSurfaceOfLinearExtrusion::new(c, d)))
        }
        REVOLUTION => {
            let p = read_pnt(tokens);
            let d = read_dir(tokens)?;
            let c = read_curve(tokens)?;
            Some(Arc::new(GeomSurfaceOfRevolution::new(
                c,
                GpAx1::new(p, d),
            )))
        }
        RECTANGULAR => {
            let u1 = get_real(tokens);
            let u2 = get_real(tokens);
            let v1 = get_real(tokens);
            let v2 = get_real(tokens);
            let basis = read_surface(tokens)?;
            GeomRectangularTrimmedSurface::uv(basis, u1, u2, v1, v2)
                .ok()
                .map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        OFFSET => {
            let o = get_real(tokens);
            let basis = read_surface(tokens)?;
            Some(Arc::new(GeomOffsetSurface::new(basis, o)))
        }
        BEZIER => read_bezier(tokens).map(|s| Arc::new(s) as Arc<dyn Surface>),
        BSPLINE => read_bspline(tokens).map(|s| Arc::new(s) as Arc<dyn Surface>),
        _ => super::get_undefined_type_handler().read_surface(stype, tokens),
    }
}

fn read_ax3(tokens: &mut dyn Iterator<Item = String>) -> Option<GpAx3> {
    // `operator>>(gp_Ax3)` (`cxx:664-673`) — ConstructionError → null surface.
    let p = read_pnt(tokens);
    let a = read_dir(tokens)?;
    let ax = read_dir(tokens)?;
    let ay = read_dir(tokens)?;
    let mut ax3 = GpAx3::new(p, a, &ax).ok()?;
    if ay.dot_cross(&a, &ax) < 0.0 {
        ax3.y_reverse();
    }
    Some(ax3)
}

fn print_ax3_frame(
    origin: &occt_core::gp::GpPnt,
    axis: &GpDir,
    x: &GpDir,
    y: &GpDir,
    out: &mut String,
    compact: bool,
    origin_label: &str,
) {
    if !compact {
        out.push_str(origin_label);
    }
    write_pnt(origin, out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(axis, out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir(x, out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir(y, out);
}

fn print_plane(pl: &GpPln, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", PLANE));
    } else {
        out.push_str("Plane");
    }
    print_ax3_frame(
        &pl.location(),
        pl.axis().direction(),
        pl.x_axis().direction(),
        pl.y_axis().direction(),
        out,
        compact,
        "\n  Origin :",
    );
    out.push('\n');
}

fn print_cylinder(c: &GpCylinder, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", CYLINDER));
    } else {
        out.push_str("CylindricalSurface");
    }
    print_ax3_frame(
        &c.location(),
        c.axis().direction(),
        c.x_axis().direction(),
        c.y_axis().direction(),
        out,
        compact,
        "\n  Origin :",
    );
    if !compact {
        out.push_str("\n  Radius :");
    }
    write_real(c.radius(), out);
    out.push('\n');
}

fn print_cone(c: &GpCone, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", CONE));
    } else {
        out.push_str("ConicalSurface");
    }
    print_ax3_frame(
        &c.location(),
        c.axis().direction(),
        c.x_axis().direction(),
        c.y_axis().direction(),
        out,
        compact,
        "\n  Origin :",
    );
    if !compact {
        out.push_str("\n  Radius :");
    }
    write_real(c.radius(), out);
    out.push('\n');
    if !compact {
        out.push_str("\n  Angle :");
    }
    write_real(c.semi_angle(), out);
    out.push('\n');
}

fn print_sphere(s: &GpSphere, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", SPHERE));
    } else {
        out.push_str("SphericalSurface");
    }
    print_ax3_frame(
        &s.location(),
        s.position().axis().direction(),
        s.x_axis().direction(),
        s.y_axis().direction(),
        out,
        compact,
        "\n  Center :",
    );
    if !compact {
        out.push_str("\n  Radius :");
    }
    write_real(s.radius(), out);
    out.push('\n');
}

fn print_torus(t: &GpTorus, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", TORUS));
    } else {
        out.push_str("ToroidalSurface");
    }
    print_ax3_frame(
        &t.location(),
        t.axis().direction(),
        t.x_axis().direction(),
        t.y_axis().direction(),
        out,
        compact,
        "\n  Origin :",
    );
    if !compact {
        out.push_str("\n  Radii  :");
    }
    write_real(t.major_radius(), out);
    out.push(' ');
    write_real(t.minor_radius(), out);
    out.push('\n');
}

fn print_extrusion(s: &dyn Surface, out: &mut String, compact: bool) {
    let Some(dir) = s.extrusion_direction() else {
        return;
    };
    let Some(basis) = s.extrusion_basis_curve() else {
        return;
    };
    if compact {
        out.push_str(&format!("{} ", LINEAREXTRUSION));
    } else {
        out.push_str("SurfaceOfLinearExtrusion");
        out.push_str("\n  Direction :");
    }
    write_dir(&dir, out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve(basis.as_ref(), out, compact);
}

fn print_revolution(s: &dyn Surface, out: &mut String, compact: bool) {
    let Some(axis) = s.revolution_axis() else {
        return;
    };
    let Some(basis) = s.revolution_basis_curve() else {
        return;
    };
    if compact {
        out.push_str(&format!("{} ", REVOLUTION));
    } else {
        out.push_str("SurfaceOfRevolution");
        out.push_str("\n  Origin :");
    }
    write_pnt(axis.location(), out);
    if !compact {
        out.push_str("\n  Direction :");
    }
    write_dir(axis.direction(), out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve(basis.as_ref(), out, compact);
}

fn print_rectangular(s: &dyn Surface, out: &mut String, compact: bool) {
    let Some((u1, u2, v1, v2, _, _)) = s.rectangular_trimmed_spec() else {
        return;
    };
    let Some(basis) = s.rectangular_trimmed_basis() else {
        return;
    };
    if compact {
        out.push_str(&format!("{} ", RECTANGULAR));
    } else {
        out.push_str("RectangularTrimmedSurface");
        out.push_str("\nParameters : ");
    }
    write_real(u1, out);
    out.push(' ');
    write_real(u2, out);
    out.push(' ');
    write_real(v1, out);
    out.push(' ');
    write_real(v2, out);
    out.push('\n');
    if !compact {
        out.push_str("BasisSurface :\n");
    }
    print_surface(basis.as_ref(), out, compact);
}

fn print_offset(s: &dyn Surface, out: &mut String, compact: bool) {
    let Some(o) = s.offset_distance() else {
        return;
    };
    let Some(basis) = s.offset_basis_surface() else {
        return;
    };
    if compact {
        out.push_str(&format!("{} ", OFFSET));
    } else {
        out.push_str("OffsetSurface");
        out.push_str("\nOffset : ");
    }
    write_real(o, out);
    out.push('\n');
    if !compact {
        out.push_str("BasisSurface :\n");
    }
    print_surface(basis.as_ref(), out, compact);
}

fn print_bezier(s: &dyn Surface, out: &mut String, compact: bool) {
    let Some((poles, n_u, n_v)) = s.bezier_control_grid() else {
        return;
    };
    let (weights, urational, vrational) = match s.bezier_weights() {
        Some((w, ur, vr)) => (Some(w), ur, vr),
        None => (None, false, false),
    };
    if compact {
        out.push_str(&format!("{} ", BEZIER));
        out.push_str(if urational { "1 " } else { "0 " });
        out.push_str(if vrational { "1 " } else { "0 " });
    } else {
        out.push_str("BezierSurface");
        if urational {
            out.push_str(" urational");
        }
        if vrational {
            out.push_str(" vrational");
        }
        if s.is_u_closed() {
            out.push_str(" uclosed");
        }
        if s.is_v_closed() {
            out.push_str(" vclosed");
        }
        out.push_str("\n  Degrees :");
    }
    let udegree = n_u.saturating_sub(1);
    let vdegree = n_v.saturating_sub(1);
    out.push_str(&format!("{} {} ", udegree, vdegree));
    for i in 0..n_u {
        for j in 0..n_v {
            let idx = i * n_v + j;
            if !compact {
                out.push_str(&format!("\n  {:2}, {:2} : ", i + 1, j + 1));
            }
            write_pnt(&poles[idx], out);
            if urational || vrational {
                out.push(' ');
                write_real(weights.as_ref().map(|w| w[idx]).unwrap_or(1.0), out);
            }
            if compact {
                out.push(' ');
            }
        }
        out.push('\n');
    }
    out.push('\n');
    if !compact {
        out.push('\n');
    }
}

fn print_bspline(b: &GeomBSplineSurface, out: &mut String, compact: bool) {
    let urational = b.is_u_rational();
    let vrational = b.is_v_rational();
    if compact {
        out.push_str(&format!("{} ", BSPLINE));
        out.push_str(if urational { "1 " } else { "0 " });
        out.push_str(if vrational { "1 " } else { "0 " });
        out.push_str(if b.u_periodic() { "1 " } else { "0 " });
        out.push_str(if b.v_periodic() { "1 " } else { "0 " });
    } else {
        out.push_str("BSplineSurface");
        if urational {
            out.push_str(" urational");
        }
        if vrational {
            out.push_str(" vrational");
        }
        if b.u_periodic() {
            out.push_str(" uperiodic");
        }
        if b.v_periodic() {
            out.push_str(" vperiodic");
        }
        if b.is_u_closed() {
            out.push_str(" uclosed");
        }
        if b.is_v_closed() {
            out.push_str(" vclosed");
        }
        out.push_str("\n  Degrees :");
    }
    let nu = b.nb_poles_u();
    let nv = b.nb_poles_v();
    let (uk, um) = b.distinct_knots_and_mults_u();
    let (vk, vm) = b.distinct_knots_and_mults_v();
    out.push_str(&format!("{} {} ", b.deg_u(), b.deg_v()));
    if !compact {
        out.push_str("\n  NbPoles :");
    }
    out.push_str(&format!("{} {} ", nu, nv));
    if !compact {
        out.push_str("\n  NbKnots :");
    }
    out.push_str(&format!("{} {} ", uk.len(), vk.len()));
    if !compact {
        out.push_str("\n Poles :\n");
    }
    for i in 0..nu {
        for j in 0..nv {
            if !compact {
                out.push_str(&format!("\n  {:2}, {:2} : ", i + 1, j + 1));
            }
            write_pnt(&b.pole(i, j), out);
            if urational || vrational {
                out.push(' ');
                write_real(b.weight(i, j), out);
            }
            if compact {
                out.push(' ');
            }
        }
        out.push('\n');
    }
    out.push('\n');
    if !compact {
        out.push_str("\n UKnots :\n");
    }
    for i in 0..uk.len() {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i + 1));
        }
        write_real(uk[i], out);
        out.push(' ');
        out.push_str(&um[i].to_string());
        out.push('\n');
    }
    out.push('\n');
    if !compact {
        out.push_str("\n VKnots :\n");
    }
    for i in 0..vk.len() {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i + 1));
        }
        write_real(vk[i], out);
        out.push(' ');
        out.push_str(&vm[i].to_string());
        out.push('\n');
    }
    out.push('\n');
    if !compact {
        out.push('\n');
    }
}

fn read_bezier(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomBezierSurface> {
    let urational = get_real(tokens) as i32 != 0;
    let vrational = get_real(tokens) as i32 != 0;
    let udegree = get_real(tokens) as usize;
    let vdegree = get_real(tokens) as usize;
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
            poles.push(read_pnt(tokens));
            if let Some(w) = weights.as_mut() {
                w.push(get_real(tokens));
            }
        }
    }
    if let Some(w) = weights {
        GeomBezierSurface::with_weights(poles, n_u, n_v, w).ok()
    } else {
        GeomBezierSurface::new(poles, n_u, n_v).ok()
    }
}

fn read_bspline(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomBSplineSurface> {
    let urational = get_real(tokens) as i32 != 0;
    let vrational = get_real(tokens) as i32 != 0;
    let uperiodic = get_real(tokens) as i32 != 0;
    let vperiodic = get_real(tokens) as i32 != 0;
    let udegree = get_real(tokens) as usize;
    let vdegree = get_real(tokens) as usize;
    let nbupoles = get_real(tokens) as usize;
    let nbvpoles = get_real(tokens) as usize;
    let nbuknots = get_real(tokens) as usize;
    let nbvknots = get_real(tokens) as usize;
    let mut poles = vec![vec![GpPnt::zero(); nbvpoles]; nbupoles];
    let mut weights = if urational || vrational {
        Some(vec![vec![1.0; nbvpoles]; nbupoles])
    } else {
        None
    };
    for i in 0..nbupoles {
        for j in 0..nbvpoles {
            poles[i][j] = read_pnt(tokens);
            if let Some(w) = weights.as_mut() {
                w[i][j] = get_real(tokens);
            }
        }
    }
    let mut uknots = Vec::with_capacity(nbuknots);
    let mut umults = Vec::with_capacity(nbuknots);
    for _ in 0..nbuknots {
        uknots.push(get_real(tokens));
        umults.push(get_real(tokens) as i32);
    }
    let mut vknots = Vec::with_capacity(nbvknots);
    let mut vmults = Vec::with_capacity(nbvknots);
    for _ in 0..nbvknots {
        vknots.push(get_real(tokens));
        vmults.push(get_real(tokens) as i32);
    }
    // OCCT `Geom_BSplineSurface(Poles, Knots, Mults, ..., Periodic)` expands
    // via `updateUKnots` / `updateVKnots` (`GeomTools_SurfaceSet.cxx:1042-1065`).
    // Periodic directions must use `BSplCLib::KnotSequence` periodic form.
    let flat_u = if uperiodic {
        knot_sequence_periodic(&uknots, &umults, udegree as i32)
    } else {
        knot_sequence(&uknots, &umults, udegree as i32)
    };
    let flat_v = if vperiodic {
        knot_sequence_periodic(&vknots, &vmults, vdegree as i32)
    } else {
        knot_sequence(&vknots, &vmults, vdegree as i32)
    };
    Some(GeomBSplineSurface::from_parts(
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
