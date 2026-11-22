//! `TopTools_LocationSet` — ASCII Write/Read of `TopLoc_Location` tables.
//!
//! Source: `TopTools_LocationSet.cxx`.
//!
//! Complex locations with `FirstPower != 1` are supported on Read via
//! `gp_Trsf::Power`. Write emits power `1` for every stored datum link
//! (the port's `TopLocLocation` does not retain non-unit powers on links).

use crate::gp::GpTrsf;
use crate::toploc::TopLocLocation;

/// Indexed location table (`TopTools_LocationSet`).
#[derive(Default, Clone)]
pub struct LocationSet {
    locs: Vec<TopLocLocation>,
}

impl LocationSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.locs.clear();
    }

    /// `TopTools_LocationSet::Add` (`cxx:36-50`). Identity → 0.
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

    /// 1-based index; identity → `Some(0)`.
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

    pub fn extent(&self) -> usize {
        self.locs.len()
    }

    /// Compact write (`cxx:154-194`).
    pub fn write(&self, out: &mut String) {
        out.push_str("Locations ");
        out.push_str(&self.locs.len().to_string());
        out.push('\n');
        for loc in &self.locs {
            let next = next_location(loc);
            let simple = next.is_identity();
            // Port stores unit-power links only.
            let elementary = simple;
            if elementary {
                out.push_str("1\n");
                write_trsf(&loc.transformation(), out);
            } else {
                out.push_str("2 ");
                let mut cur = loc.clone();
                loop {
                    let d = first_datum(&cur);
                    let idx = self.index(&d).unwrap_or(0);
                    out.push(' ');
                    out.push_str(&idx.to_string());
                    out.push(' ');
                    out.push('1'); // FirstPower always 1 in the port
                    cur = next_location(&cur);
                    if cur.is_identity() {
                        break;
                    }
                }
                out.push_str(" 0\n");
            }
        }
    }

    /// Compact read (`cxx:224-273`).
    pub fn read(&mut self, input: &str) {
        self.clear();
        let mut tokens = input.split_whitespace().map(|s| s.to_string());
        let Some(hdr) = tokens.next() else {
            return;
        };
        if hdr != "Locations" {
            return;
        }
        let nb = parse_real(tokens.next().as_deref().unwrap_or("0")) as i32;
        for _ in 0..nb {
            let typ = parse_real(tokens.next().as_deref().unwrap_or("0")) as i32;
            let l = if typ == 1 {
                let t = read_trsf(&mut tokens);
                TopLocLocation::composed(&t, TopLocLocation::identity())
            } else if typ == 2 {
                let mut acc = TopLocLocation::identity();
                loop {
                    let l1 = parse_real(tokens.next().as_deref().unwrap_or("0")) as i32;
                    if l1 == 0 {
                        break;
                    }
                    let p = parse_real(tokens.next().as_deref().unwrap_or("1")) as i32;
                    let base = self.location(l1 as usize);
                    let powered = powered_location(&base, p);
                    // `L1.Powered(p) * L` — Other applied first.
                    acc = powered.multiplied(&acc);
                }
                acc
            } else {
                TopLocLocation::identity()
            };
            if !l.is_identity() {
                self.locs.push(l);
            }
        }
    }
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
    // Rebuild inner chain: outermost-first list without the first link.
    // Inner locations multiply as (t2 * (t3 * ...)); composed(t, parent) is t * parent.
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

fn write_trsf(t: &GpTrsf, out: &mut String) {
    let m = t.vectorial_part();
    let v = t.translation_part();
    // Row-major write matching WriteTrsf compact (`cxx:73-105`).
    // `gp_Mat::Value` is 1-based; `gp_XYZ::Coord` in OCCT is 1-based, but
    // `GpXyz::coord` in this port is 0-based — use x/y/z explicitly.
    let tx_ty_tz = [v.x(), v.y(), v.z()];
    for row in 1..=3 {
        write_real(m.value(row, 1), out);
        out.push(' ');
        write_real(m.value(row, 2), out);
        out.push(' ');
        write_real(m.value(row, 3), out);
        out.push(' ');
        write_real(tx_ty_tz[row - 1], out);
        out.push('\n');
    }
}

fn read_trsf(tokens: &mut dyn Iterator<Item = String>) -> GpTrsf {
    let a11 = parse_real_tok(tokens);
    let a12 = parse_real_tok(tokens);
    let a13 = parse_real_tok(tokens);
    let a14 = parse_real_tok(tokens);
    let a21 = parse_real_tok(tokens);
    let a22 = parse_real_tok(tokens);
    let a23 = parse_real_tok(tokens);
    let a24 = parse_real_tok(tokens);
    let a31 = parse_real_tok(tokens);
    let a32 = parse_real_tok(tokens);
    let a33 = parse_real_tok(tokens);
    let a34 = parse_real_tok(tokens);
    let mut t = GpTrsf::identity();
    let _ = t.set_values(a11, a12, a13, a14, a21, a22, a23, a24, a31, a32, a33, a34);
    t
}

fn write_real(v: f64, out: &mut String) {
    out.push_str(&format!("{:.15}", v));
}

fn parse_real(s: &str) -> f64 {
    s.parse().unwrap_or(0.0)
}

fn parse_real_tok(tokens: &mut dyn Iterator<Item = String>) -> f64 {
    parse_real(tokens.next().as_deref().unwrap_or("0"))
}
