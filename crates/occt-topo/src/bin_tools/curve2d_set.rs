//! `BinTools_Curve2dSet` — binary 2D curve table.
//! Source: `BinTools_Curve2dSet.cxx` (tags LINE=1 .. OFFSET=9).
//! WriteCurve2d DynamicType: Circle before Line (`cxx:257-264`).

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

/// Indexed set of 2D curves (`BinTools_Curve2dSet`).
#[derive(Default, Clone)]
pub struct BinCurve2dSet {
    curves: Vec<Arc<dyn Curve2d>>,
}

impl BinCurve2dSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.curves.clear();
    }

    pub fn add(&mut self, c: Arc<dyn Curve2d>) -> usize {
        if let Some(i) = self.index(&c) {
            return i;
        }
        self.curves.push(c);
        self.curves.len()
    }

    pub fn curve2d(&self, i: usize) -> Option<Arc<dyn Curve2d>> {
        if i == 0 {
            return None;
        }
        self.curves.get(i - 1).cloned()
    }

    pub fn index(&self, c: &Arc<dyn Curve2d>) -> Option<usize> {
        self.curves
            .iter()
            .position(|x| Arc::ptr_eq(x, c))
            .map(|p| p + 1)
    }

    pub fn extent(&self) -> usize {
        self.curves.len()
    }

    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("Curve2ds {}\n", self.curves.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for c in &self.curves {
            write_curve2d(c.as_ref(), out);
        }
    }

    pub fn read(&mut self, data: &[u8]) -> Result<(), BinCurve2dError> {
        let mut is = BinIStream::new(data);
        self.read_stream(&mut is)
    }

    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinCurve2dError> {
        self.clear();
        let nb = super::ascii_header::read_named_count(is, "Curve2ds")
            .map_err(|_| BinCurve2dError::NotACurve2dTable)?;
        for _ in 0..nb {
            let c = read_curve2d(is)?;
            self.curves.push(c);
        }
        Ok(())
    }
}

/// Errors from `BinCurve2dSet::Read`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinCurve2dError {
    NotACurve2dTable,
    Eof,
    UnknownType(u8),
    BadGeometry,
}

impl std::fmt::Display for BinCurve2dError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotACurve2dTable => {
                write!(f, "BinTools_Curve2dSet::Read: Not a Curve2d table")
            }
            Self::Eof => write!(f, "BinTools_Curve2dSet::Read: unexpected EOF"),
            Self::UnknownType(t) => write!(f, "UNKNOWN CURVE2d TYPE {t}"),
            Self::BadGeometry => write!(f, "BinTools_Curve2dSet: bad geometry"),
        }
    }
}

impl std::error::Error for BinCurve2dError {}

impl From<BinStreamError> for BinCurve2dError {
    fn from(e: BinStreamError) -> Self {
        match e {
            BinStreamError::Eof => Self::Eof,
            _ => Self::BadGeometry,
        }
    }
}

/// `BinTools_Curve2dSet::WriteCurve2d` — Circle before Line.
pub fn write_curve2d(c: &dyn Curve2d, out: &mut BinOStream) {
    if let Some(t) = c.trimmed_copy2d() {
        write_trimmed(&t, out);
        return;
    }
    if let (Some(basis), Some(off)) = (c.offset_basis(), c.offset_value()) {
        write_offset(basis, off, out);
        return;
    }
    if let Some(circ) = c.gp_circ2d() {
        write_circle(&circ, out);
        return;
    }
    if let Some(lin) = c.gp_lin2d() {
        write_line(&lin, out);
        return;
    }
    if let Some(el) = c.gp_elips2d() {
        write_ellipse(&el, out);
        return;
    }
    if let Some(pr) = c.gp_parab2d() {
        write_parabola(&pr, out);
        return;
    }
    if let Some(hy) = c.gp_hypr2d() {
        write_hyperbola(&hy, out);
        return;
    }
    if let Some(n) = c.bezier_nb_poles() {
        if let Some(poles) = c.poles2d() {
            write_bezier(&poles[..n.min(poles.len())], c.bezier_weights2d(), out);
            return;
        }
    }
    if let Some(bs) = c.bspline_copy2d() {
        write_bspline(&bs, out);
        return;
    }
    // `BinTools_Curve2dSet`: same throw path as 3D (`UNKNOWN CURVE2d TYPE`).
    let _ = out;
    panic!("UNKNOWN CURVE2d TYPE");
}

/// `BinTools_Curve2dSet::ReadCurve2d`.
pub fn read_curve2d(is: &mut BinIStream<'_>) -> Result<Arc<dyn Curve2d>, BinCurve2dError> {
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
            let basis = read_curve2d(is)?;
            Ok(Arc::new(Geom2dTrimmedCurve::new(basis, p1, p2)))
        }
        OFFSET => {
            let offset = is.read_real()?;
            let basis = read_curve2d(is)?;
            Ok(Arc::new(Geom2dOffsetCurve::new(basis, offset)))
        }
        t => Err(BinCurve2dError::UnknownType(t)),
    }
}

fn write_line(lin: &GpLin2d, out: &mut BinOStream) {
    out.write_byte(LINE);
    out.write_pnt2d(&lin.location());
    out.write_dir2d(lin.direction());
}

fn write_circle(c: &GpCirc2d, out: &mut BinOStream) {
    out.write_byte(CIRCLE);
    out.write_pnt2d(&c.location());
    let xa = c.x_axis();
    let ya = c.y_axis();
    out.write_dir2d(xa.direction());
    out.write_dir2d(ya.direction());
    out.write_real(c.radius());
}

fn write_ellipse(e: &GpElips2d, out: &mut BinOStream) {
    out.write_byte(ELLIPSE);
    out.write_pnt2d(&e.pos.point);
    let xa = e.x_axis();
    let ya = e.y_axis();
    out.write_dir2d(xa.direction());
    out.write_dir2d(ya.direction());
    out.write_real(e.major_radius);
    out.write_real(e.minor_radius);
}

fn write_parabola(p: &GpParab2d, out: &mut BinOStream) {
    out.write_byte(PARABOLA);
    out.write_pnt2d(&p.pos.point);
    out.write_dir2d(p.axis().x_direction());
    out.write_dir2d(p.axis().y_direction());
    out.write_real(p.focal);
}

fn write_hyperbola(h: &GpHypr2d, out: &mut BinOStream) {
    out.write_byte(HYPERBOLA);
    out.write_pnt2d(&h.pos.point);
    let xa = h.x_axis();
    let ya = h.y_axis();
    out.write_dir2d(xa.direction());
    out.write_dir2d(ya.direction());
    out.write_real(h.major_radius);
    out.write_real(h.minor_radius);
}

fn write_bezier(poles: &[GpPnt2d], weights: Option<&[f64]>, out: &mut BinOStream) {
    out.write_byte(BEZIER);
    let rational = weights.is_some();
    out.write_bool(rational);
    out.write_ext_char(poles.len().saturating_sub(1) as i16);
    for (i, p) in poles.iter().enumerate() {
        out.write_pnt2d(p);
        if let Some(w) = weights {
            out.write_real(w[i]);
        }
    }
}

fn write_bspline(b: &Geom2dBSplineCurve, out: &mut BinOStream) {
    out.write_byte(BSPLINE);
    out.write_bool(b.is_rational());
    out.write_bool(b.periodic);
    out.write_ext_char(b.degree() as i16);
    out.write_integer(b.nb_poles() as i32);
    let (dknots, dmults) = b.distinct_knots_and_mults();
    out.write_integer(dknots.len() as i32);
    for i in 0..b.nb_poles() {
        if let Some(p) = b.pole(i) {
            out.write_pnt2d(&p);
        } else {
            out.write_pnt2d(&GpPnt2d::new(0.0, 0.0));
        }
        if b.is_rational() {
            out.write_real(b.weight(i + 1));
        }
    }
    for i in 0..dknots.len() {
        out.write_real(dknots[i]);
        out.write_integer(dmults[i]);
    }
}

fn write_trimmed(t: &Geom2dTrimmedCurve, out: &mut BinOStream) {
    out.write_byte(TRIMMED);
    out.write_real(t.first_parameter());
    out.write_real(t.last_parameter());
    write_curve2d(t.basis_curve().as_ref(), out);
}

fn write_offset(basis: &dyn Curve2d, offset: f64, out: &mut BinOStream) {
    out.write_byte(OFFSET);
    out.write_real(offset);
    write_curve2d(basis, out);
}

fn read_dir2d(is: &mut BinIStream<'_>) -> Result<GpDir2d, BinCurve2dError> {
    let x = is.read_real()?;
    let y = is.read_real()?;
    GpDir2d::new(x, y).map_err(|_| BinCurve2dError::BadGeometry)
}

fn read_pnt2d(is: &mut BinIStream<'_>) -> Result<GpPnt2d, BinCurve2dError> {
    let x = is.read_real()?;
    let y = is.read_real()?;
    Ok(GpPnt2d::new(x, y))
}

fn read_line(is: &mut BinIStream<'_>) -> Result<Geom2dLine, BinCurve2dError> {
    let p = read_pnt2d(is)?;
    let ax = read_dir2d(is)?;
    Ok(Geom2dLine::from_pnt_dir(p, ax))
}

fn read_ax22d(is: &mut BinIStream<'_>) -> Result<GpAx22d, BinCurve2dError> {
    let p = read_pnt2d(is)?;
    let ax = read_dir2d(is)?;
    let ay = read_dir2d(is)?;
    GpAx22d::new(p, ax, ay).map_err(|_| BinCurve2dError::BadGeometry)
}

fn read_circle(is: &mut BinIStream<'_>) -> Result<Geom2dCircle, BinCurve2dError> {
    let pos = read_ax22d(is)?;
    let r = is.read_real()?;
    Ok(Geom2dCircle::new(GpCirc2d::new(pos, r)))
}

fn read_ellipse(is: &mut BinIStream<'_>) -> Result<Geom2dEllipse, BinCurve2dError> {
    let pos = read_ax22d(is)?;
    let r1 = is.read_real()?;
    let r2 = is.read_real()?;
    Ok(Geom2dEllipse::new(GpElips2d::new(pos, r1, r2)))
}

fn read_parabola(is: &mut BinIStream<'_>) -> Result<Geom2dParabola, BinCurve2dError> {
    let pos = read_ax22d(is)?;
    let f = is.read_real()?;
    Ok(Geom2dParabola::new(GpParab2d::new(pos, f)))
}

fn read_hyperbola(is: &mut BinIStream<'_>) -> Result<Geom2dHyperbola, BinCurve2dError> {
    let pos = read_ax22d(is)?;
    let r1 = is.read_real()?;
    let r2 = is.read_real()?;
    Ok(Geom2dHyperbola::new(GpHypr2d::new(pos, r1, r2)))
}

fn read_bezier(is: &mut BinIStream<'_>) -> Result<Geom2dBezierCurve, BinCurve2dError> {
    let rational = is.read_bool()?;
    let degree = is.read_ext_char()? as usize;
    let mut poles = Vec::with_capacity(degree + 1);
    let mut weights = Vec::with_capacity(degree + 1);
    for _ in 0..=degree {
        poles.push(read_pnt2d(is)?);
        if rational {
            weights.push(is.read_real()?);
        }
    }
    if rational {
        Geom2dBezierCurve::rational(poles, weights).map_err(|_| BinCurve2dError::BadGeometry)
    } else {
        Geom2dBezierCurve::new(poles).map_err(|_| BinCurve2dError::BadGeometry)
    }
}

fn read_bspline(is: &mut BinIStream<'_>) -> Result<Geom2dBSplineCurve, BinCurve2dError> {
    let rational = is.read_bool()?;
    let periodic = is.read_bool()?;
    let degree = is.read_ext_char()? as usize;
    let nbpoles = is.read_integer()? as usize;
    let nbknots = is.read_integer()? as usize;
    let mut xs = Vec::with_capacity(nbpoles);
    let mut ys = Vec::with_capacity(nbpoles);
    let mut weights = Vec::with_capacity(nbpoles);
    for _ in 0..nbpoles {
        let p = read_pnt2d(is)?;
        xs.push(p.x());
        ys.push(p.y());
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
    Geom2dBSplineCurve::from_flat(xs, ys, w, flat, degree, periodic)
        .map_err(|_| BinCurve2dError::BadGeometry)
}
