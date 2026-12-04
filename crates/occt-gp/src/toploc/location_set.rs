//! `TopTools_LocationSet` — ASCII Write/Read of `TopLoc_Location` tables.
//!
//! Source: `TopTools_LocationSet.cxx`.
//!
//! Per-link `FirstPower` is retained on [`TopLocLocation`] (`LocNode::power`)
//! so Read of `Power=2/3` round-trips on Write (audit S-03).

use std::collections::HashMap;

use crate::gp::GpTrsf;
use crate::toploc::{LocationKey, TopLocLocation};

/// Indexed location table (`TopTools_LocationSet`).
#[derive(Default, Clone)]
pub struct LocationSet {
    locs: Vec<TopLocLocation>,
    /// `myMap` (`TopTools_LocationSet.cxx:36-50`): location -> 1-based index.
    /// [`TopLocLocation::key`] is exactly `IsEqual`'s identity (datum handles
    /// plus powers), so the map answers what the linear `is_equal` scan did.
    by_key: HashMap<LocationKey, usize>,
}

impl LocationSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.locs.clear();
        self.by_key.clear();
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
            self.add_raw(&n.first_datum());
            n = n.next_location();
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
        let key = l.key();
        if let Some(&i) = self.by_key.get(&key) {
            return i;
        }
        self.locs.push(l.clone());
        let i = self.locs.len();
        self.by_key.insert(key, i);
        i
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
        self.by_key.get(&l.key()).copied()
    }

    pub fn extent(&self) -> usize {
        self.locs.len()
    }

    /// Compact write (`cxx:181-219`).
    pub fn write(&self, out: &mut String) {
        out.push_str("Locations ");
        out.push_str(&self.locs.len().to_string());
        out.push('\n');
        for loc in &self.locs {
            let next = loc.next_location();
            let p = loc.first_power();
            let elementary = next.is_identity() && p == 1;
            if elementary {
                out.push_str("1\n");
                write_trsf(&loc.transformation(), out);
            } else {
                out.push_str("2 ");
                let mut cur = loc.clone();
                loop {
                    let d = cur.first_datum();
                    let idx = self.index(&d).unwrap_or(0);
                    let power = cur.first_power();
                    out.push(' ');
                    out.push_str(&idx.to_string());
                    out.push(' ');
                    out.push_str(&power.to_string());
                    cur = cur.next_location();
                    if cur.is_identity() {
                        break;
                    }
                }
                out.push_str(" 0\n");
            }
        }
    }

    /// Compact read (`cxx:250-295`).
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
                // `L = L1.Powered(p) * L` (`cxx:286-291`).
                let mut acc = TopLocLocation::identity();
                loop {
                    let l1 = parse_real(tokens.next().as_deref().unwrap_or("0")) as i32;
                    if l1 == 0 {
                        break;
                    }
                    let p = parse_real(tokens.next().as_deref().unwrap_or("1")) as i32;
                    let base = self.location(l1 as usize);
                    acc = base.powered(p).multiplied(&acc);
                }
                acc
            } else {
                TopLocLocation::identity()
            };
            if !l.is_identity() {
                self.locs.push(l);
            }
        }
        // Rebuild the lookup: first occurrence wins, like the old scan.
        self.by_key.clear();
        for (i, l) in self.locs.iter().enumerate() {
            self.by_key.entry(l.key()).or_insert(i + 1);
        }
    }
}

fn write_trsf(t: &GpTrsf, out: &mut String) {
    let m = t.vectorial_part();
    let v = t.translation_part();
    // Row-major write matching WriteTrsf compact (`cxx:73-105`).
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
    // `TopTools_LocationSet::Write` sets `OS.precision(15)`
    // (`TopTools_LocationSet.cxx:187`), i.e. `%g` with 15 significant digits.
    out.push_str(&occt_foundation::precision::format_ostream_real_precision(
        v, 15,
    ));
}

fn parse_real(s: &str) -> f64 {
    s.parse().unwrap_or(0.0)
}

fn parse_real_tok(tokens: &mut dyn Iterator<Item = String>) -> f64 {
    parse_real(tokens.next().as_deref().unwrap_or("0"))
}
