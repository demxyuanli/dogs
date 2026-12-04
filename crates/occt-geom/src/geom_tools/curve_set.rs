//! `GeomTools_CurveSet` — compact Print/Read of 3D curves for `.brep`.
//!
//! Source: `GeomTools_CurveSet.cxx` (tags LINE=1 .. OFFSET=9).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::bspl::banded_interp;
use occt_core::bspl::knots as bspl_knots;
use occt_core::gp::{GpAx2, GpCirc, GpDir, GpElips, GpHypr, GpLin, GpParab, GpPnt};

use crate::bezier_curve::GeomBezierCurve;
use crate::bspline_curve::GeomBSplineCurve;
use crate::circle::GeomCircle;
use crate::curve::Curve;
use crate::ellipse::GeomEllipse;
use crate::hyperbola::GeomHyperbola;
use crate::line::GeomLine;
use crate::offset::GeomOffsetCurve;
use crate::parabola::GeomParabola;
use crate::trimmed::GeomTrimmedCurve;

use super::get_real::{
    get_real, read_dir, read_pnt, tokenize, write_dir, write_pnt, write_real,
};

const LINE: i32 = 1;
const CIRCLE: i32 = 2;
const ELLIPSE: i32 = 3;
const PARABOLA: i32 = 4;
const HYPERBOLA: i32 = 5;
const BEZIER: i32 = 6;
const BSPLINE: i32 = 7;
const TRIMMED: i32 = 8;
const OFFSET: i32 = 9;

/// Indexed set of 3D curves (`GeomTools_CurveSet`).
///
/// Slots are `Option` so a failed/null `ReadCurve` still occupies a 1-based
/// index (`GeomTools_CurveSet.cxx:974-975` unconditional `myMap.Add`).
#[derive(Default, Clone)]
pub struct CurveSet {
    curves: Vec<Option<Arc<dyn Curve>>>,
    /// `myMap` (`GeomTools_CurveSet.cxx`): handle identity -> 1-based index,
    /// the same pointer key the `Arc::ptr_eq` scan answered.
    by_ptr: HashMap<usize, usize>,
}

/// Handle identity key: the pointee address of an `Arc<dyn _>`.
fn ptr_key<T: ?Sized>(c: &Arc<T>) -> usize {
    Arc::as_ptr(c) as *const () as usize
}

impl CurveSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.curves.clear();
        self.by_ptr.clear();
    }

    /// Rebuild [`Self::by_ptr`] after slots were pushed without going through
    /// [`Self::add`] (the `Read` path preserves null slots verbatim).
    fn reindex(&mut self) {
        self.by_ptr.clear();
        for (i, slot) in self.curves.iter().enumerate() {
            if let Some(c) = slot {
                self.by_ptr.insert(ptr_key(c), i + 1);
            }
        }
    }

    /// `GeomTools_CurveSet::Add` — 1-based index; identity by `Arc` pointer.
    pub fn add(&mut self, c: Arc<dyn Curve>) -> usize {
        let key = ptr_key(&c);
        if let Some(&i) = self.by_ptr.get(&key) {
            return i;
        }
        self.curves.push(Some(c));
        let i = self.curves.len();
        self.by_ptr.insert(key, i);
        i
    }

    /// Occupy the next 1-based slot with a null curve (`myMap.Add` of a null
    /// handle after `ReadCurve` failed).
    pub fn add_null(&mut self) -> usize {
        self.curves.push(None);
        self.curves.len()
    }

    pub fn curve(&self, i: usize) -> Option<Arc<dyn Curve>> {
        if i == 0 {
            return None;
        }
        self.curves.get(i - 1).and_then(|c| c.clone())
    }

    pub fn index(&self, c: &Arc<dyn Curve>) -> Option<usize> {
        self.by_ptr.get(&ptr_key(c)).copied()
    }

    pub fn extent(&self) -> usize {
        self.curves.len()
    }

    /// Compact write (`GeomTools_CurveSet::Write`, `cxx:507-519`).
    pub fn write(&self, out: &mut String) {
        out.push_str("Curves ");
        out.push_str(&self.curves.len().to_string());
        out.push('\n');
        for c in &self.curves {
            match c {
                Some(c) => print_curve(c.as_ref(), out, true),
                // Null slot: type tag 0 → `ReadCurve` default → null again.
                None => out.push_str("0\n"),
            }
        }
    }

    /// Compact read (`GeomTools_CurveSet::Read`, `cxx:800-818`).
    pub fn read(&mut self, input: &str) {
        self.clear();
        let mut tokens = tokenize(input).peekable();
        let Some(hdr) = tokens.next() else {
            return;
        };
        if hdr != "Curves" {
            return;
        }
        let nb = get_real(&mut tokens) as i32;
        for _ in 0..nb {
            // Unconditional Add (`cxx:974-975`), including null handles.
            match read_curve(&mut tokens) {
                Some(c) => {
                    self.curves.push(Some(c));
                }
                None => {
                    self.curves.push(None);
                }
            }
        }
        self.reindex();
    }
}

/// `GeomTools_CurveSet::PrintCurve` (`cxx:437-487`), compact when `compact`.
pub fn print_curve(c: &dyn Curve, out: &mut String, compact: bool) {
    // DynamicType order: exact class. Check wrappers before analytic peel.
    if c.is_geom_trimmed() {
        print_trimmed(c, out, compact);
        return;
    }
    if let (Some((basis, offset)), Some(dir)) = (c.offset_curve(), c.offset_curve_direction()) {
        print_offset(basis.as_ref(), offset, &dir, out, compact);
        return;
    }
    if let Some(lin) = c.gp_line() {
        print_line(&lin, out, compact);
        return;
    }
    if let Some(circ) = c.gp_circ() {
        print_circle(&circ, out, compact);
        return;
    }
    if let Some(el) = c.gp_ellipse() {
        print_ellipse(&el, out, compact);
        return;
    }
    if let Some(pr) = c.gp_parabola() {
        print_parabola(&pr, out, compact);
        return;
    }
    if let Some(hy) = c.gp_hyperbola() {
        print_hyperbola(&hy, out, compact);
        return;
    }
    if let Some(poles) = c.bezier_poles() {
        print_bezier(poles, c.bezier_weights(), out, compact);
        return;
    }
    if let Some(bs) = c.as_bspline_curve() {
        print_bspline(bs, out, compact);
        return;
    }
    super::get_undefined_type_handler().print_curve(c, out, compact);
}

/// `GeomTools_CurveSet::ReadCurve` (`cxx:705-796`).
pub fn read_curve(tokens: &mut dyn Iterator<Item = String>) -> Option<Arc<dyn Curve>> {
    let ctype = get_real(tokens) as i32;
    match ctype {
        LINE => Some(Arc::new(read_line(tokens)?)),
        CIRCLE => Some(Arc::new(read_circle(tokens)?)),
        ELLIPSE => Some(Arc::new(read_ellipse(tokens)?)),
        PARABOLA => Some(Arc::new(read_parabola(tokens)?)),
        HYPERBOLA => Some(Arc::new(read_hyperbola(tokens)?)),
        BEZIER => read_bezier(tokens).map(|b| Arc::new(b) as Arc<dyn Curve>),
        BSPLINE => read_bspline(tokens).map(|b| Arc::new(b) as Arc<dyn Curve>),
        TRIMMED => {
            let p1 = get_real(tokens);
            let p2 = get_real(tokens);
            let basis = read_curve(tokens)?;
            Some(Arc::new(GeomTrimmedCurve::new(basis, p1, p2)))
        }
        OFFSET => {
            let offset = get_real(tokens);
            let dir = read_dir(tokens)?;
            let basis = read_curve(tokens)?;
            // `GeomTools_CurveSet::ReadCurve` (`cxx:855-859`) constructs the
            // offset through `SetBasisCurve`, so the C0 test applies; a
            // rejection leaves the curve unreadable, as OCCT's throw would.
            Some(Arc::new(
                GeomOffsetCurve::try_new(basis, offset, dir, false).ok()?,
            ))
        }
        // `GeomTools::GetUndefinedTypeHandler()->ReadCurve` (`cxx:939-942`).
        _ => super::get_undefined_type_handler().read_curve(ctype, tokens),
    }
}

fn print_line(lin: &GpLin, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", LINE));
    } else {
        out.push_str("Line");
        out.push_str("\n  Origin :");
    }
    write_pnt(&lin.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(&lin.direction(), out);
    out.push('\n');
}

fn print_circle(c: &GpCirc, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", CIRCLE));
    } else {
        out.push_str("Circle");
        out.push_str("\n  Center :");
    }
    write_pnt(&c.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(&c.axis().direction(), out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir(c.x_axis().direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir(c.y_axis().direction(), out);
    if !compact {
        out.push_str("\n  Radius :");
    }
    write_real(c.radius(), out);
    out.push('\n');
}

fn print_ellipse(e: &GpElips, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", ELLIPSE));
    } else {
        out.push_str("Ellipse");
        out.push_str("\n  Center :");
    }
    write_pnt(&e.pos.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(&e.pos.direction(), out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir(e.pos.x_direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir(e.pos.y_direction(), out);
    if !compact {
        out.push_str("\n  Radii  :");
    }
    write_real(e.major_radius, out);
    if !compact {
        out.push(',');
    }
    out.push(' ');
    write_real(e.minor_radius, out);
    out.push('\n');
}

fn print_parabola(p: &GpParab, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", PARABOLA));
    } else {
        out.push_str("Parabola");
        out.push_str("\n  Center :");
    }
    write_pnt(&p.pos.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(&p.pos.direction(), out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir(p.pos.x_direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir(p.pos.y_direction(), out);
    if !compact {
        out.push_str("\n  Focal  :");
    }
    write_real(p.focal, out);
    out.push('\n');
}

fn print_hyperbola(h: &GpHypr, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", HYPERBOLA));
    } else {
        out.push_str("Hyperbola");
        out.push_str("\n  Center :");
    }
    write_pnt(&h.pos.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir(&h.pos.direction(), out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir(h.pos.x_direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir(h.pos.y_direction(), out);
    if !compact {
        out.push_str("\n  Radii  :");
    }
    write_real(h.major_radius, out);
    if !compact {
        out.push(',');
    }
    out.push(' ');
    write_real(h.minor_radius, out);
    out.push('\n');
}

fn print_bezier(poles: &[GpPnt], weights: Option<&[f64]>, out: &mut String, compact: bool) {
    let rational = weights.is_some();
    if compact {
        out.push_str(&format!("{} ", BEZIER));
        out.push_str(if rational { "1 " } else { "0 " });
    } else {
        out.push_str("BezierCurve");
        if rational {
            out.push_str(" rational");
        }
    }
    let degree = poles.len().saturating_sub(1);
    if !compact {
        out.push_str("\n  Degree :");
    }
    out.push_str(&degree.to_string());
    out.push(' ');
    for (i, p) in poles.iter().enumerate() {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i + 1));
        }
        write_pnt(p, out);
        if let Some(w) = weights {
            out.push(' ');
            write_real(w[i], out);
        }
        if compact {
            out.push(' ');
        }
    }
    out.push('\n');
}

fn print_bspline(b: &GeomBSplineCurve, out: &mut String, compact: bool) {
    let rational = b.is_rational();
    if compact {
        out.push_str(&format!("{} ", BSPLINE));
        out.push_str(if rational { "1 " } else { "0 " });
        out.push_str(if b.periodic() { "1 " } else { "0 " });
    } else {
        out.push_str("BSplineCurve");
        if rational {
            out.push_str(" rational");
        }
        if b.periodic() {
            out.push_str(" periodic");
        }
    }
    let degree = b.degree();
    let nbpoles = b.nb_poles();
    let (dknots, dmults) = b.distinct_knots_and_mults();
    let nbknots = dknots.len();
    if !compact {
        out.push_str("\n  Degree ");
    } else {
        out.push(' ');
    }
    out.push_str(&degree.to_string());
    if !compact {
        out.push(',');
    }
    out.push(' ');
    out.push_str(&nbpoles.to_string());
    if !compact {
        out.push_str(" Poles,");
    }
    out.push(' ');
    out.push_str(&nbknots.to_string());
    out.push(' ');
    if !compact {
        out.push_str(" Knots\nPoles :\n");
    }
    for i in 0..nbpoles {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i + 1));
        } else {
            out.push(' ');
        }
        write_pnt(b.pole(i), out);
        if rational {
            out.push(' ');
            write_real(b.weight((i as i32) + 1), out);
        }
    }
    out.push('\n');
    if !compact {
        out.push_str("Knots :\n");
    }
    for i in 0..nbknots {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i + 1));
        }
        out.push(' ');
        write_real(dknots[i], out);
        out.push(' ');
        out.push_str(&dmults[i].to_string());
    }
    out.push('\n');
}

fn print_trimmed(c: &dyn Curve, out: &mut String, compact: bool) {
    let Some((basis, p1, p2)) = c.geom_trimmed_immediate() else {
        return;
    };
    if compact {
        out.push_str(&format!("{} ", TRIMMED));
    } else {
        out.push_str("Trimmed curve\nParameters : ");
    }
    write_real(p1, out);
    out.push(' ');
    write_real(p2, out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve(basis.as_ref(), out, compact);
}

fn print_offset(basis: &dyn Curve, offset: f64, dir: &GpDir, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", OFFSET));
    } else {
        out.push_str("OffsetCurve");
        out.push_str("Offset : ");
    }
    write_real(offset, out);
    out.push('\n');
    if !compact {
        out.push_str("Direction : ");
    }
    write_dir(dir, out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve(basis, out, compact);
}

fn read_line(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomLine> {
    let p = read_pnt(tokens);
    let ax = read_dir(tokens)?;
    Some(GeomLine::from_pnt_dir(p, ax))
}

/// `operator>>(gp_Ax2)` — ConstructionError on parallel/zero dirs → null curve.
fn read_ax2(tokens: &mut dyn Iterator<Item = String>) -> Option<GpAx2> {
    let p = read_pnt(tokens);
    let a = read_dir(tokens)?;
    let ax = read_dir(tokens)?;
    let _ay = read_dir(tokens)?;
    GpAx2::new(p, a, ax).ok()
}

fn read_circle(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomCircle> {
    let pos = read_ax2(tokens)?;
    let r = get_real(tokens);
    Some(GeomCircle::new(GpCirc::new(pos, r)))
}

fn read_ellipse(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomEllipse> {
    let pos = read_ax2(tokens)?;
    let r1 = get_real(tokens);
    let r2 = get_real(tokens);
    Some(GeomEllipse::new(GpElips::new(pos, r1, r2)))
}

fn read_parabola(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomParabola> {
    let pos = read_ax2(tokens)?;
    let f = get_real(tokens);
    Some(GeomParabola::new(GpParab::new(pos, f)))
}

fn read_hyperbola(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomHyperbola> {
    let pos = read_ax2(tokens)?;
    let r1 = get_real(tokens);
    let r2 = get_real(tokens);
    Some(GeomHyperbola::new(GpHypr::new(pos, r1, r2)))
}

fn read_bezier(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomBezierCurve> {
    let rational = get_real(tokens) as i32 != 0;
    let degree = get_real(tokens) as usize;
    let mut poles = Vec::with_capacity(degree + 1);
    let mut weights = Vec::with_capacity(degree + 1);
    for _ in 0..=degree {
        poles.push(read_pnt(tokens));
        if rational {
            weights.push(get_real(tokens));
        }
    }
    if rational {
        GeomBezierCurve::with_weights(poles, weights).ok()
    } else {
        GeomBezierCurve::new(poles).ok()
    }
}

fn read_bspline(tokens: &mut dyn Iterator<Item = String>) -> Option<GeomBSplineCurve> {
    let rational = get_real(tokens) as i32 != 0;
    let periodic = get_real(tokens) as i32 != 0;
    let degree = get_real(tokens) as usize;
    let nbpoles = get_real(tokens) as usize;
    let nbknots = get_real(tokens) as usize;
    let mut poles = Vec::with_capacity(nbpoles);
    let mut weights = Vec::with_capacity(nbpoles);
    for _ in 0..nbpoles {
        poles.push(read_pnt(tokens));
        if rational {
            weights.push(get_real(tokens));
        }
    }
    let mut knots = Vec::with_capacity(nbknots);
    let mut mults = Vec::with_capacity(nbknots);
    for _ in 0..nbknots {
        knots.push(get_real(tokens));
        mults.push(get_real(tokens) as i32);
    }
    let flat = if periodic {
        bspl_knots::knot_sequence_periodic(&knots, &mults, degree as i32)
    } else {
        banded_interp::knot_sequence(&knots, &mults, degree as i32)
    };
    let w = if rational { Some(weights) } else { None };
    Some(GeomBSplineCurve::from_parts(poles, w, flat, degree, periodic))
}
