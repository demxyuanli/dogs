//! `GeomTools_Curve2dSet` — compact Print/Read of 2D curves for `.brep` pcurves.
//!
//! Source: `GeomTools_Curve2dSet.cxx` (tags LINE=1 .. OFFSET=9).
//! `PrintCurve2d` DynamicType order: Circle before Line (`cxx:423-427`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::bspl::banded_interp;
use occt_core::bspl::knots as bspl_knots;
use occt_core::gp::{
    GpAx22d, GpCirc2d, GpDir2d, GpElips2d, GpHypr2d, GpLin2d, GpParab2d, GpPnt2d,
};
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::circle::Geom2dCircle;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::ellipse::Geom2dEllipse;
use occt_geom2d::hyperbola::Geom2dHyperbola;
use occt_geom2d::line::Geom2dLine;
use occt_geom2d::offset::Geom2dOffsetCurve;
use occt_geom2d::parabola::Geom2dParabola;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use super::get_real::{
    get_real, read_dir2d, read_pnt2d, tokenize, write_dir2d, write_pnt2d, write_real,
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

/// Indexed set of 2D curves (`GeomTools_Curve2dSet`).
///
/// Null slots preserve 1-based indices after a failed `ReadCurve2d`
/// (`GeomTools_Curve2dSet.cxx` unconditional `myMap.Add`).
#[derive(Default, Clone)]
pub struct Curve2dSet {
    curves: Vec<Option<Arc<dyn Curve2d>>>,
    /// `myMap` (`GeomTools_Curve2dSet.cxx`): handle identity -> 1-based index.
    /// OCCT keys its index map on the handle pointer, so the same pointer key
    /// answers the linear `Arc::ptr_eq` scan the port used to do, without the
    /// O(n) cost per lookup.
    by_ptr: HashMap<usize, usize>,
}

/// Handle identity key: the pointee address of an `Arc<dyn _>`.
fn ptr_key<T: ?Sized>(c: &Arc<T>) -> usize {
    Arc::as_ptr(c) as *const () as usize
}

impl Curve2dSet {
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

    pub fn add(&mut self, c: Arc<dyn Curve2d>) -> usize {
        let key = ptr_key(&c);
        if let Some(&i) = self.by_ptr.get(&key) {
            return i;
        }
        self.curves.push(Some(c));
        let i = self.curves.len();
        self.by_ptr.insert(key, i);
        i
    }

    pub fn add_null(&mut self) -> usize {
        self.curves.push(None);
        self.curves.len()
    }

    pub fn curve2d(&self, i: usize) -> Option<Arc<dyn Curve2d>> {
        if i == 0 {
            return None;
        }
        self.curves.get(i - 1).and_then(|c| c.clone())
    }

    pub fn index(&self, c: &Arc<dyn Curve2d>) -> Option<usize> {
        self.by_ptr.get(&ptr_key(c)).copied()
    }

    pub fn extent(&self) -> usize {
        self.curves.len()
    }

    /// Compact write (`GeomTools_Curve2dSet::Write`).
    pub fn write(&self, out: &mut String) {
        out.push_str("Curve2ds ");
        out.push_str(&self.curves.len().to_string());
        out.push('\n');
        for c in &self.curves {
            match c {
                Some(c) => print_curve2d(c.as_ref(), out, true),
                None => out.push_str("0\n"),
            }
        }
    }

    /// Compact read (`GeomTools_Curve2dSet::Read`).
    pub fn read(&mut self, input: &str) {
        self.clear();
        let mut tokens = tokenize(input).peekable();
        let Some(hdr) = tokens.next() else {
            return;
        };
        // Header is "Curve2ds" in OCCT Write (`cxx:493` area — verify).
        if hdr != "Curve2ds" {
            return;
        }
        let nb = get_real(&mut tokens) as i32;
        for _ in 0..nb {
            match read_curve2d(&mut tokens) {
                Some(c) => self.curves.push(Some(c)),
                None => self.curves.push(None),
            }
        }
        self.reindex();
    }
}

/// `GeomTools_Curve2dSet::PrintCurve2d` (`cxx:417-462`).
pub fn print_curve2d(c: &dyn Curve2d, out: &mut String, compact: bool) {
    if let Some(t) = c.trimmed_copy2d() {
        print_trimmed(&t, out, compact);
        return;
    }
    if let (Some(basis), Some(off)) = (c.offset_basis(), c.offset_value()) {
        print_offset(basis, off, out, compact);
        return;
    }
    // DynamicType: Circle before Line (`cxx:423-427`).
    if let Some(circ) = c.gp_circ2d() {
        print_circle(&circ, out, compact);
        return;
    }
    if let Some(lin) = c.gp_lin2d() {
        print_line(&lin, out, compact);
        return;
    }
    if let Some(el) = c.gp_elips2d() {
        print_ellipse(&el, out, compact);
        return;
    }
    if let Some(pr) = c.gp_parab2d() {
        print_parabola(&pr, out, compact);
        return;
    }
    if let Some(hy) = c.gp_hypr2d() {
        print_hyperbola(&hy, out, compact);
        return;
    }
    if let Some(n) = c.bezier_nb_poles() {
        if let Some(poles) = c.poles2d() {
            print_bezier(&poles[..n.min(poles.len())], c.bezier_weights2d(), out, compact);
            return;
        }
    }
    if let Some(bs) = c.bspline_copy2d() {
        print_bspline(&bs, out, compact);
        return;
    }
    super::get_undefined_type_handler().print_curve2d(c, out, compact);
}

/// `GeomTools_Curve2dSet::ReadCurve2d` (`cxx:681-...`).
pub fn read_curve2d(tokens: &mut dyn Iterator<Item = String>) -> Option<Arc<dyn Curve2d>> {
    let ctype = get_real(tokens) as i32;
    match ctype {
        LINE => Some(Arc::new(read_line(tokens)?)),
        CIRCLE => Some(Arc::new(read_circle(tokens)?)),
        ELLIPSE => Some(Arc::new(read_ellipse(tokens)?)),
        PARABOLA => Some(Arc::new(read_parabola(tokens)?)),
        HYPERBOLA => Some(Arc::new(read_hyperbola(tokens)?)),
        BEZIER => read_bezier(tokens).map(|b| Arc::new(b) as Arc<dyn Curve2d>),
        BSPLINE => read_bspline(tokens).map(|b| Arc::new(b) as Arc<dyn Curve2d>),
        TRIMMED => {
            let p1 = get_real(tokens);
            let p2 = get_real(tokens);
            let basis = read_curve2d(tokens)?;
            Some(Arc::new(Geom2dTrimmedCurve::new(basis, p1, p2)))
        }
        OFFSET => {
            let offset = get_real(tokens);
            let basis = read_curve2d(tokens)?;
            Some(Arc::new(Geom2dOffsetCurve::new(basis, offset)))
        }
        _ => super::get_undefined_type_handler().read_curve2d(ctype, tokens),
    }
}

fn print_line(lin: &GpLin2d, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", LINE));
    } else {
        out.push_str("Line");
        out.push_str("\n  Origin :");
    }
    write_pnt2d(&lin.location(), out);
    if !compact {
        out.push_str("\n  Axis   :");
    }
    write_dir2d(lin.direction(), out);
    out.push('\n');
}

fn print_circle(c: &GpCirc2d, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", CIRCLE));
    } else {
        out.push_str("Circle");
        out.push_str("\n  Center :");
    }
    write_pnt2d(&c.location(), out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir2d(c.x_axis().direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir2d(c.y_axis().direction(), out);
    if !compact {
        out.push_str("\n  Radius :");
    }
    write_real(c.radius(), out);
    out.push('\n');
}

fn print_ellipse(e: &GpElips2d, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", ELLIPSE));
    } else {
        out.push_str("Ellipse");
        out.push_str("\n  Center :");
    }
    write_pnt2d(&e.pos.point, out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir2d(e.x_axis().direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir2d(e.y_axis().direction(), out);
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

fn print_parabola(p: &GpParab2d, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", PARABOLA));
    } else {
        out.push_str("Parabola");
        out.push_str("\n  Center :");
    }
    write_pnt2d(&p.pos.point, out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir2d(p.axis().x_direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir2d(p.axis().y_direction(), out);
    if !compact {
        out.push_str("\n  Focal  :");
    }
    write_real(p.focal, out);
    out.push('\n');
}

fn print_hyperbola(h: &GpHypr2d, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", HYPERBOLA));
    } else {
        out.push_str("Hyperbola");
        out.push_str("\n  Center :");
    }
    write_pnt2d(&h.pos.point, out);
    if !compact {
        out.push_str("\n  XAxis  :");
    }
    write_dir2d(h.x_axis().direction(), out);
    if !compact {
        out.push_str("\n  YAxis  :");
    }
    write_dir2d(h.y_axis().direction(), out);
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

fn print_bezier(poles: &[GpPnt2d], weights: Option<&[f64]>, out: &mut String, compact: bool) {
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
        write_pnt2d(p, out);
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

fn print_bspline(b: &Geom2dBSplineCurve, out: &mut String, compact: bool) {
    let rational = b.is_rational();
    if compact {
        out.push_str(&format!("{} ", BSPLINE));
        out.push_str(if rational { "1 " } else { "0 " });
        out.push_str(if b.periodic { "1 " } else { "0 " });
    } else {
        out.push_str("BSplineCurve");
        if rational {
            out.push_str(" rational");
        }
        if b.periodic {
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
        out.push_str(" Knots\n");
    }
    // `Geom2d_BSplineCurve::Pole` / `Weight` are 1-based (cxx Print loop i=1..NbPoles).
    for i in 1..=nbpoles {
        if !compact {
            out.push_str(&format!("\n  {:2} : ", i));
        } else {
            out.push(' ');
        }
        if let Some(p) = b.pole(i) {
            write_pnt2d(&p, out);
        }
        if rational {
            out.push(' ');
            write_real(b.weight(i), out);
        }
    }
    out.push('\n');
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

fn print_trimmed(t: &Geom2dTrimmedCurve, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", TRIMMED));
    } else {
        out.push_str("Trimmed curve\nParameters : ");
    }
    write_real(t.first_parameter(), out);
    out.push(' ');
    write_real(t.last_parameter(), out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve2d(t.basis_curve().as_ref(), out, compact);
}

fn print_offset(basis: &dyn Curve2d, offset: f64, out: &mut String, compact: bool) {
    if compact {
        out.push_str(&format!("{} ", OFFSET));
    } else {
        out.push_str("OffsetCurve");
        out.push_str("Offset : ");
    }
    write_real(offset, out);
    out.push('\n');
    if !compact {
        out.push_str("Basis curve :\n");
    }
    print_curve2d(basis, out, compact);
}

fn read_line(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dLine> {
    let p = read_pnt2d(tokens);
    let ax = read_dir2d(tokens)?;
    Some(Geom2dLine::from_pnt_dir(p, ax))
}

fn read_ax22d(tokens: &mut dyn Iterator<Item = String>) -> Option<GpAx22d> {
    let p = read_pnt2d(tokens);
    let ax = read_dir2d(tokens)?;
    let ay = read_dir2d(tokens)?;
    GpAx22d::new(p, ax, ay).ok()
}

fn read_circle(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dCircle> {
    let pos = read_ax22d(tokens)?;
    let r = get_real(tokens);
    Some(Geom2dCircle::new(GpCirc2d::new(pos, r)))
}

fn read_ellipse(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dEllipse> {
    let pos = read_ax22d(tokens)?;
    let r1 = get_real(tokens);
    let r2 = get_real(tokens);
    Some(Geom2dEllipse::new(GpElips2d::new(pos, r1, r2)))
}

fn read_parabola(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dParabola> {
    let pos = read_ax22d(tokens)?;
    let f = get_real(tokens);
    Some(Geom2dParabola::new(GpParab2d::new(pos, f)))
}

fn read_hyperbola(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dHyperbola> {
    let pos = read_ax22d(tokens)?;
    let r1 = get_real(tokens);
    let r2 = get_real(tokens);
    Some(Geom2dHyperbola::new(GpHypr2d::new(pos, r1, r2)))
}

fn read_bezier(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dBezierCurve> {
    let rational = get_real(tokens) as i32 != 0;
    let degree = get_real(tokens) as usize;
    let mut poles = Vec::with_capacity(degree + 1);
    let mut weights = Vec::with_capacity(degree + 1);
    for _ in 0..=degree {
        poles.push(read_pnt2d(tokens));
        if rational {
            weights.push(get_real(tokens));
        }
    }
    if rational {
        Geom2dBezierCurve::rational(poles, weights).ok()
    } else {
        Geom2dBezierCurve::new(poles).ok()
    }
}

fn read_bspline(tokens: &mut dyn Iterator<Item = String>) -> Option<Geom2dBSplineCurve> {
    let rational = get_real(tokens) as i32 != 0;
    let periodic = get_real(tokens) as i32 != 0;
    let degree = get_real(tokens) as usize;
    let nbpoles = get_real(tokens) as usize;
    let nbknots = get_real(tokens) as usize;
    let mut xs = Vec::with_capacity(nbpoles);
    let mut ys = Vec::with_capacity(nbpoles);
    let mut weights = Vec::with_capacity(nbpoles);
    for _ in 0..nbpoles {
        let p = read_pnt2d(tokens);
        xs.push(p.x());
        ys.push(p.y());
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
    Geom2dBSplineCurve::from_flat(xs, ys, w, flat, degree, periodic).ok()
}
