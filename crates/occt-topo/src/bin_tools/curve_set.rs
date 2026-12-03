//! `BinTools_CurveSet` — binary 3D curve table.
//! Source: `BinTools_CurveSet.cxx` (tags LINE=1 .. OFFSET=9).
//!
//! Header is ASCII (`"Curves N\n"`); body is native-endian via [`BinOStream`].

use std::sync::Arc;

use occt_core::bspl::banded_interp;
use occt_core::bspl::knots as bspl_knots;
use occt_core::gp::{GpAx2, GpCirc, GpDir, GpElips, GpHypr, GpLin, GpParab, GpPnt};
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::circle::GeomCircle;
use occt_geom::curve::Curve;
use occt_geom::ellipse::GeomEllipse;
use occt_geom::hyperbola::GeomHyperbola;
use occt_geom::line::GeomLine;
use occt_geom::offset::GeomOffsetCurve;
use occt_geom::parabola::GeomParabola;
use occt_geom::trimmed::GeomTrimmedCurve;

use super::istream::{BinIStream, BinStreamError};
use super::ostream::BinOStream;

const LINE: u8 = 1;
const CIRCLE: u8 = 2;
const ELLIPSE: u8 = 3;
const PARABOLA: u8 = 4;
const HYPERBOLA: u8 = 5;
const BEZIER: u8 = 6;
const BSPLINE: u8 = 7;
const TRIMMED: u8 = 8;
const OFFSET: u8 = 9;

/// Indexed set of 3D curves (`BinTools_CurveSet`).
#[derive(Default, Clone)]
pub struct BinCurveSet {
    curves: Vec<Arc<dyn Curve>>,
}

impl BinCurveSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.curves.clear();
    }

    /// Null / absent → 0; otherwise 1-based index by `Arc` pointer.
    pub fn add(&mut self, c: Option<Arc<dyn Curve>>) -> usize {
        let Some(c) = c else {
            return 0;
        };
        if let Some(i) = self.index(&c) {
            return i;
        }
        self.curves.push(c);
        self.curves.len()
    }

    pub fn curve(&self, i: usize) -> Option<Arc<dyn Curve>> {
        if i == 0 {
            return None;
        }
        self.curves.get(i - 1).cloned()
    }

    pub fn index(&self, c: &Arc<dyn Curve>) -> Option<usize> {
        self.curves
            .iter()
            .position(|x| Arc::ptr_eq(x, c))
            .map(|p| p + 1)
    }

    pub fn extent(&self) -> usize {
        self.curves.len()
    }

    /// `Write` — ASCII header + binary curves.
    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("Curves {}\n", self.curves.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for c in &self.curves {
            write_curve(c.as_ref(), out);
        }
    }

    /// `Read` — parse ASCII header then binary curves.
    pub fn read(&mut self, data: &[u8]) -> Result<(), BinCurveError> {
        let mut is = BinIStream::new(data);
        self.read_stream(&mut is)
    }

    /// `Read` advancing `is`.
    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinCurveError> {
        self.clear();
        let nb = super::ascii_header::read_named_count(is, "Curves")
            .map_err(|_| BinCurveError::NotACurveTable)?;
        for _ in 0..nb {
            let c = read_curve(is)?;
            self.curves.push(c);
        }
        Ok(())
    }
}

/// Errors from `BinCurveSet::Read`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinCurveError {
    NotACurveTable,
    Eof,
    UnknownType(u8),
    BadGeometry,
}

impl std::fmt::Display for BinCurveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotACurveTable => write!(f, "BinTools_CurveSet::Read: Not a Curve table"),
            Self::Eof => write!(f, "BinTools_CurveSet::Read: unexpected EOF"),
            Self::UnknownType(t) => write!(f, "UNKNOWN CURVE TYPE {t}"),
            Self::BadGeometry => write!(f, "BinTools_CurveSet: bad geometry"),
        }
    }
}

impl std::error::Error for BinCurveError {}

impl From<BinStreamError> for BinCurveError {
    fn from(e: BinStreamError) -> Self {
        match e {
            BinStreamError::Eof => Self::Eof,
            _ => Self::BadGeometry,
        }
    }
}

/// `BinTools_CurveSet::WriteCurve`.
pub fn write_curve(c: &dyn Curve, out: &mut BinOStream) {
    if c.is_geom_trimmed() {
        write_trimmed(c, out);
        return;
    }
    if let (Some((basis, offset)), Some(dir)) = (c.offset_curve(), c.offset_curve_direction()) {
        write_offset(basis.as_ref(), offset, &dir, out);
        return;
    }
    if let Some(lin) = c.gp_line() {
        write_line(&lin, out);
        return;
    }
    if let Some(circ) = c.gp_circ() {
        write_circle(&circ, out);
        return;
    }
    if let Some(el) = c.gp_ellipse() {
        write_ellipse(&el, out);
        return;
    }
    if let Some(pr) = c.gp_parabola() {
        write_parabola(&pr, out);
        return;
    }
    if let Some(hy) = c.gp_hyperbola() {
        write_hyperbola(&hy, out);
        return;
    }
    if let Some(poles) = c.bezier_poles() {
        write_bezier(poles, c.bezier_weights(), out);
        return;
    }
    if let Some(bs) = c.as_bspline_curve() {
        write_bspline(bs, out);
        return;
    }
    // `BinTools_CurveSet.cxx:307-309`: `throw Standard_Failure("UNKNOWN CURVE TYPE")`.
    // Never emit tag 0 — that would let Read treat the record as an empty curve.
    let _ = out;
    panic!("UNKNOWN CURVE TYPE");
}

/// `BinTools_CurveSet::ReadCurve`.
pub fn read_curve(is: &mut BinIStream<'_>) -> Result<Arc<dyn Curve>, BinCurveError> {
    let ctype = is.read_byte()?;
    match ctype {
        LINE => Ok(Arc::new(read_line(is)?)),
        CIRCLE => Ok(Arc::new(read_circle(is)?)),
        ELLIPSE => Ok(Arc::new(read_ellipse(is)?)),
        PARABOLA => Ok(Arc::new(read_parabola(is)?)),
        HYPERBOLA => Ok(Arc::new(read_hyperbola(is)?)),
        BEZIER => Ok(Arc::new(read_bezier(is)?)),
        BSPLINE => Ok(Arc::new(read_bspline(is)?)),
        TRIMMED => {
            let p1 = is.read_real()?;
            let p2 = is.read_real()?;
            let basis = read_curve(is)?;
            Ok(Arc::new(GeomTrimmedCurve::new(basis, p1, p2)))
        }
        OFFSET => {
            let offset = is.read_real()?;
            let dir = read_dir(is)?;
            let basis = read_curve(is)?;
            // `BinTools_CurveSet::ReadCurve` (`cxx:536-539`) constructs through
            // `SetBasisCurve`; a C0 rejection is reported as bad geometry.
            Ok(Arc::new(
                GeomOffsetCurve::try_new(basis, offset, dir, false)
                    .map_err(|_| BinCurveError::BadGeometry)?,
            ))
        }
        t => Err(BinCurveError::UnknownType(t)),
    }
}

fn write_line(lin: &GpLin, out: &mut BinOStream) {
    out.write_byte(LINE);
    out.write_pnt(&lin.location());
    out.write_dir(&lin.direction());
}

fn write_circle(c: &GpCirc, out: &mut BinOStream) {
    out.write_byte(CIRCLE);
    out.write_pnt(&c.location());
    let a = c.axis();
    let xa = c.x_axis();
    let ya = c.y_axis();
    out.write_dir(a.direction());
    out.write_dir(xa.direction());
    out.write_dir(ya.direction());
    out.write_real(c.radius());
}

fn write_ellipse(e: &GpElips, out: &mut BinOStream) {
    out.write_byte(ELLIPSE);
    out.write_pnt(&e.location());
    let a = e.axis();
    let xa = e.x_axis();
    let ya = e.y_axis();
    out.write_dir(a.direction());
    out.write_dir(xa.direction());
    out.write_dir(ya.direction());
    out.write_real(e.major_radius());
    out.write_real(e.minor_radius());
}

fn write_parabola(p: &GpParab, out: &mut BinOStream) {
    out.write_byte(PARABOLA);
    out.write_pnt(&p.location());
    let a = p.axis();
    let xa = p.x_axis();
    let ya = p.y_axis();
    out.write_dir(a.direction());
    out.write_dir(xa.direction());
    out.write_dir(ya.direction());
    out.write_real(p.focal);
}

fn write_hyperbola(h: &GpHypr, out: &mut BinOStream) {
    out.write_byte(HYPERBOLA);
    out.write_pnt(&h.location());
    let a = h.axis();
    let xa = h.x_axis();
    let ya = h.y_axis();
    out.write_dir(a.direction());
    out.write_dir(xa.direction());
    out.write_dir(ya.direction());
    out.write_real(h.major_radius);
    out.write_real(h.minor_radius);
}

fn write_bezier(poles: &[GpPnt], weights: Option<&[f64]>, out: &mut BinOStream) {
    out.write_byte(BEZIER);
    let rational = weights.is_some();
    out.write_bool(rational);
    let degree = poles.len().saturating_sub(1) as i16;
    out.write_ext_char(degree);
    for (i, p) in poles.iter().enumerate() {
        out.write_pnt(p);
        if let Some(w) = weights {
            out.write_real(w[i]);
        }
    }
}

fn write_bspline(b: &GeomBSplineCurve, out: &mut BinOStream) {
    out.write_byte(BSPLINE);
    out.write_bool(b.is_rational());
    out.write_bool(b.periodic());
    out.write_ext_char(b.degree() as i16);
    out.write_integer(b.nb_poles() as i32);
    let (dknots, dmults) = b.distinct_knots_and_mults();
    out.write_integer(dknots.len() as i32);
    for i in 0..b.nb_poles() {
        out.write_pnt(b.pole(i));
        if b.is_rational() {
            out.write_real(b.weight((i as i32) + 1));
        }
    }
    for i in 0..dknots.len() {
        out.write_real(dknots[i]);
        out.write_integer(dmults[i]);
    }
}

fn write_trimmed(c: &dyn Curve, out: &mut BinOStream) {
    let Some((basis, p1, p2)) = c.geom_trimmed_immediate() else {
        out.write_byte(0);
        return;
    };
    out.write_byte(TRIMMED);
    out.write_real(p1);
    out.write_real(p2);
    write_curve(basis.as_ref(), out);
}

fn write_offset(basis: &dyn Curve, offset: f64, dir: &GpDir, out: &mut BinOStream) {
    out.write_byte(OFFSET);
    out.write_real(offset);
    out.write_dir(dir);
    write_curve(basis, out);
}

fn read_dir(is: &mut BinIStream<'_>) -> Result<GpDir, BinCurveError> {
    let x = is.read_real()?;
    let y = is.read_real()?;
    let z = is.read_real()?;
    GpDir::new(x, y, z).map_err(|_| BinCurveError::BadGeometry)
}

fn read_line(is: &mut BinIStream<'_>) -> Result<GeomLine, BinCurveError> {
    let p = is.read_pnt()?;
    let ax = read_dir(is)?;
    Ok(GeomLine::from_pnt_dir(p, ax))
}

fn read_ax2(is: &mut BinIStream<'_>) -> Result<GpAx2, BinCurveError> {
    let p = is.read_pnt()?;
    let a = read_dir(is)?;
    let ax = read_dir(is)?;
    let _ay = read_dir(is)?;
    GpAx2::new(p, a, ax).map_err(|_| BinCurveError::BadGeometry)
}

fn read_circle(is: &mut BinIStream<'_>) -> Result<GeomCircle, BinCurveError> {
    let pos = read_ax2(is)?;
    let r = is.read_real()?;
    Ok(GeomCircle::new(GpCirc::new(pos, r)))
}

fn read_ellipse(is: &mut BinIStream<'_>) -> Result<GeomEllipse, BinCurveError> {
    let pos = read_ax2(is)?;
    let r1 = is.read_real()?;
    let r2 = is.read_real()?;
    Ok(GeomEllipse::new(GpElips::new(pos, r1, r2)))
}

fn read_parabola(is: &mut BinIStream<'_>) -> Result<GeomParabola, BinCurveError> {
    let pos = read_ax2(is)?;
    let f = is.read_real()?;
    Ok(GeomParabola::new(GpParab::new(pos, f)))
}

fn read_hyperbola(is: &mut BinIStream<'_>) -> Result<GeomHyperbola, BinCurveError> {
    let pos = read_ax2(is)?;
    let r1 = is.read_real()?;
    let r2 = is.read_real()?;
    Ok(GeomHyperbola::new(GpHypr::new(pos, r1, r2)))
}

fn read_bezier(is: &mut BinIStream<'_>) -> Result<GeomBezierCurve, BinCurveError> {
    let rational = is.read_bool()?;
    let degree = is.read_ext_char()? as usize;
    let mut poles = Vec::with_capacity(degree + 1);
    let mut weights = Vec::with_capacity(degree + 1);
    for _ in 0..=degree {
        poles.push(is.read_pnt()?);
        if rational {
            weights.push(is.read_real()?);
        }
    }
    if rational {
        GeomBezierCurve::with_weights(poles, weights).map_err(|_| BinCurveError::BadGeometry)
    } else {
        GeomBezierCurve::new(poles).map_err(|_| BinCurveError::BadGeometry)
    }
}

fn read_bspline(is: &mut BinIStream<'_>) -> Result<GeomBSplineCurve, BinCurveError> {
    let rational = is.read_bool()?;
    let periodic = is.read_bool()?;
    let degree = is.read_ext_char()? as usize;
    let nbpoles = is.read_integer()? as usize;
    let nbknots = is.read_integer()? as usize;
    let mut poles = Vec::with_capacity(nbpoles);
    let mut weights = Vec::with_capacity(nbpoles);
    for _ in 0..nbpoles {
        poles.push(is.read_pnt()?);
        if rational {
            weights.push(is.read_real()?);
        }
    }
    let mut knots = Vec::with_capacity(nbknots);
    let mut mults = Vec::with_capacity(nbknots);
    for _ in 0..nbknots {
        knots.push(is.read_real()?);
        mults.push(is.read_integer()?);
    }
    let flat = if periodic {
        bspl_knots::knot_sequence_periodic(&knots, &mults, degree as i32)
    } else {
        banded_interp::knot_sequence(&knots, &mults, degree as i32)
    };
    let w = if rational { Some(weights) } else { None };
    Ok(GeomBSplineCurve::from_parts(poles, w, flat, degree, periodic))
}
