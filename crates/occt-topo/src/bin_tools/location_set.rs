//! `BinTools_LocationSet` — binary location table (ASCII header + binary body).
//! Source: `BinTools_LocationSet.cxx`.
//!
//! Write emits FirstPower `1` for compound links (same as ASCII `LocationSet`
//! port; `TopLocLocation` does not retain non-unit powers).

use occt_core::toploc::TopLocLocation;

use super::istream::BinIStream;
use super::ostream::BinOStream;

/// Indexed location table for binary `.brep` (`BinTools_LocationSet`).
#[derive(Default, Clone)]
pub struct BinLocationSet {
    locs: Vec<TopLocLocation>,
}

impl BinLocationSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.locs.clear();
    }

    /// `BinTools_LocationSet::Add` — identity → 0.
    pub fn add(&mut self, l: &TopLocLocation) -> usize {
        if l.is_identity() {
            return 0;
        }
        if let Some(i) = self.index_non_id(l) {
            return i;
        }
        let mut n = l.clone();
        loop {
            self.add_raw(&first_datum(&n));
            n = next_location(&n);
            if n.is_identity() {
                break;
            }
        }
        self.add_raw(l)
    }

    fn add_raw(&mut self, l: &TopLocLocation) -> usize {
        if l.is_identity() {
            return 0;
        }
        if let Some(i) = self.index_non_id(l) {
            return i;
        }
        self.locs.push(l.clone());
        self.locs.len()
    }

    pub fn location(&self, i: usize) -> TopLocLocation {
        if i == 0 || i > self.locs.len() {
            return TopLocLocation::identity();
        }
        self.locs[i - 1].clone()
    }

    pub fn index(&self, l: &TopLocLocation) -> Option<usize> {
        if l.is_identity() {
            return Some(0);
        }
        self.index_non_id(l)
    }

    fn index_non_id(&self, l: &TopLocLocation) -> Option<usize> {
        self.locs
            .iter()
            .position(|x| x.is_equal(l))
            .map(|p| p + 1)
    }

    pub fn nb_locations(&self) -> usize {
        self.locs.len()
    }

    /// `Write` — `"Locations N\n"` then per-entry type byte + payload.
    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("Locations {}\n", self.locs.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for loc in &self.locs {
            let next = next_location(loc);
            let elementary = next.is_identity();
            if elementary {
                out.write_byte(1);
                out.write_trsf(&loc.transformation());
            } else {
                out.write_byte(2);
                let mut cur = loc.clone();
                loop {
                    let d = first_datum(&cur);
                    let idx = self.index(&d).unwrap_or(0) as i32;
                    out.write_integer(idx);
                    out.write_integer(1); // FirstPower always 1 in the port
                    cur = next_location(&cur);
                    if cur.is_identity() {
                        break;
                    }
                }
                out.write_integer(0);
            }
        }
    }

    /// `Read` — parse ASCII header then binary body from `data`.
    pub fn read(&mut self, data: &[u8]) -> Result<(), BinLocError> {
        let mut is = BinIStream::new(data);
        self.read_stream(&mut is)
    }

    /// `Read` advancing `is` (used by `BinTools_ShapeSet::Read`).
    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinLocError> {
        self.clear();
        let nb = super::ascii_header::read_named_count(is, "Locations")
            .map_err(|_| BinLocError::NotALocationTable)?;
        for _ in 0..nb {
            let typ = is.read_byte().map_err(|_| BinLocError::Eof)?;
            let l = if typ == 1 {
                let t = is.read_trsf().map_err(|_| BinLocError::BadTrsf)?;
                TopLocLocation::composed(&t, TopLocLocation::identity())
            } else if typ == 2 {
                let mut acc = TopLocLocation::identity();
                let mut l1 = read_i32(is)?;
                while l1 != 0 {
                    let p = read_i32(is)?;
                    let base = self.location(l1 as usize);
                    let powered = powered_location(&base, p);
                    acc = powered.multiplied(&acc);
                    l1 = read_i32(is)?;
                }
                acc
            } else {
                return Err(BinLocError::UnexpectedType(typ));
            };
            if !l.is_identity() {
                self.locs.push(l);
            }
        }
        Ok(())
    }
}

/// Errors from `BinLocationSet::Read`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinLocError {
    NotALocationTable,
    Eof,
    BadTrsf,
    UnexpectedType(u8),
}

impl std::fmt::Display for BinLocError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotALocationTable => write!(f, "BinTools_LocationSet::Read: Not a location table"),
            Self::Eof => write!(f, "BinTools_LocationSet::Read: unexpected EOF"),
            Self::BadTrsf => write!(f, "BinTools_LocationSet::Read: bad Trsf"),
            Self::UnexpectedType(t) => write!(f, "Unexpected location type = {t}"),
        }
    }
}

impl std::error::Error for BinLocError {}

fn read_i32(is: &mut BinIStream<'_>) -> Result<i32, BinLocError> {
    is.read_integer().map_err(|_| BinLocError::Eof)
}

fn first_datum(l: &TopLocLocation) -> TopLocLocation {
    let transforms = l.elementary_transforms();
    match transforms.first() {
        Some(t) => TopLocLocation::composed(t, TopLocLocation::identity()),
        None => TopLocLocation::identity(),
    }
}

fn next_location(l: &TopLocLocation) -> TopLocLocation {
    let transforms = l.elementary_transforms();
    if transforms.len() <= 1 {
        return TopLocLocation::identity();
    }
    let mut acc = TopLocLocation::identity();
    for t in transforms.iter().skip(1).rev() {
        acc = TopLocLocation::composed(t, acc);
    }
    acc
}

fn powered_location(l: &TopLocLocation, p: i32) -> TopLocLocation {
    if p == 0 || l.is_identity() {
        return TopLocLocation::identity();
    }
    if p == 1 {
        return l.clone();
    }
    let mut t = l.transformation();
    if t.power(p).is_err() {
        return l.clone();
    }
    TopLocLocation::composed(&t, TopLocLocation::identity())
}
