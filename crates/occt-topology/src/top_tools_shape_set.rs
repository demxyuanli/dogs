//! `TopTools_ShapeSet` — ASCII topology Write/Read for `.brep`.
//!
//! Source: `TopTools_ShapeSet.cxx`.
//! Geometry hooks are empty here; `BRepTools_ShapeSet` supplies them via
//! [`ShapeSetGeomHooks`].

use std::collections::HashMap;
use std::iter::Peekable;

use occt_core::toploc::{LocationSet, TopLocLocation};

use crate::abs::{Orientation, ShapeType};
use crate::shape::TopoShape;

/// `TopTools_FormatVersion` strings (`cxx:36-40`).
pub const ASCII_VERSIONS: [&str; 4] = [
    "",
    "CASCADE Topology V1, (c) Matra-Datavision",
    "CASCADE Topology V2, (c) Matra-Datavision",
    "CASCADE Topology V3, (c) Open Cascade",
];

pub const FORMAT_VERSION_CURRENT: i32 = 3;

/// Geometry / AddShapes hooks overridden by `BRepTools_ShapeSet`.
pub trait ShapeSetGeomHooks {
    fn clear_geometry(&mut self) {}

    fn add_geometry(&mut self, _s: &TopoShape, _locations: &mut LocationSet) {}

    fn write_geometry(&self, _out: &mut String) {}

    fn write_geometry_of(&self, _s: &TopoShape, _locations: &LocationSet, _out: &mut String) {}

    /// `BRepTools_ShapeSet::ReadGeometry` — called after `FormatNb` is set from
    /// the file banner (`TopTools_ShapeSet.cxx` Read), so `format_nb` is the
    /// file's version (not the ShapeSet default).
    fn read_geometry<I: Iterator<Item = String>>(
        &mut self,
        _tokens: &mut Peekable<I>,
        _format_nb: i32,
    ) {
    }

    fn read_geometry_of<I: Iterator<Item = String>>(
        &mut self,
        _t: ShapeType,
        _tokens: &mut Peekable<I>,
        _s: &mut TopoShape,
        _locations: &LocationSet,
        _format_nb: i32,
    ) {
    }

    /// `BRepTools_ShapeSet::AddShapes` → `BRep_Builder::Add`.
    fn add_shapes(&self, _parent: &mut TopoShape, _child: &TopoShape) {}
}

/// No-op geometry (base `TopTools_ShapeSet`).
pub struct EmptyGeomHooks;

impl ShapeSetGeomHooks for EmptyGeomHooks {}

/// Shape + locations table (`TopTools_ShapeSet`).
pub struct ShapeSet {
    shapes: Vec<TopoShape>,
    locations: LocationSet,
    format_nb: i32,
    /// `myShapes` (`NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>`):
    /// `TShape` address -> 1-based index. Every entry stored here is
    /// identity-located (`Add` pushes `s.Located(TopLoc_Location())`), so the
    /// location never enters the key: [`Self::index`] matches one stored entry
    /// per `TShape`, which is what the old `IsSame` scan over the located query
    /// answered.
    by_tshape: HashMap<usize, usize>,
}

impl Default for ShapeSet {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeSet {
    pub fn new() -> Self {
        Self {
            shapes: Vec::new(),
            locations: LocationSet::new(),
            format_nb: FORMAT_VERSION_CURRENT,
            by_tshape: HashMap::new(),
        }
    }

    pub fn set_format_nb(&mut self, n: i32) {
        if (1..=3).contains(&n) {
            self.format_nb = n;
        }
    }

    pub fn format_nb(&self) -> i32 {
        self.format_nb
    }

    pub fn clear(&mut self) {
        self.shapes.clear();
        self.locations.clear();
        self.by_tshape.clear();
    }

    pub fn locations(&self) -> &LocationSet {
        &self.locations
    }

    pub fn locations_mut(&mut self) -> &mut LocationSet {
        &mut self.locations
    }

    pub fn extent(&self) -> usize {
        self.shapes.len()
    }

    pub fn shape(&self, i: usize) -> Option<&TopoShape> {
        if i == 0 {
            return None;
        }
        self.shapes.get(i - 1)
    }

    /// 1-based index; null / missing → 0.
    ///
    /// `TopTools_ShapeSet::Index(s)` hashes `s.Located(TopLoc_Location())`
    /// (`cxx:100-104`), so only the `TShape` decides the match; the query's own
    /// location is ignored, as the identity-located key makes explicit.
    pub fn index(&self, s: &TopoShape) -> usize {
        if s.is_null() {
            return 0;
        }
        self.by_tshape.get(&s.shape_addr()).copied().unwrap_or(0)
    }

    /// `TopTools_ShapeSet::Add` with empty geometry.
    pub fn add(&mut self, s: &TopoShape) -> usize {
        self.add_with(s, &mut EmptyGeomHooks)
    }

    /// `TopTools_ShapeSet::Add` (`cxx:79-96`) with geometry hooks.
    pub fn add_with<G: ShapeSetGeomHooks>(&mut self, s: &TopoShape, geom: &mut G) -> usize {
        if s.is_null() {
            return 0;
        }
        self.locations.add(s.location());
        let s2 = s.located(&TopLocLocation::identity());
        let existing = self.index(&s2);
        if existing != 0 {
            return existing;
        }
        geom.add_geometry(&s2, &mut self.locations);
        let children = {
            let lock = s2.tshape.read().expect("poisoned TShape");
            lock.children.clone()
        };
        for child in &children {
            self.add_with(child, geom);
        }
        let existing = self.index(&s2);
        if existing != 0 {
            return existing;
        }
        let addr = s2.shape_addr();
        self.shapes.push(s2);
        let i = self.shapes.len();
        self.by_tshape.insert(addr, i);
        i
    }

    /// Virtual — base ShapeSet stores no geometry (`cxx` empty overrides).
    pub fn add_geometry(&mut self, _s: &TopoShape) {}

    pub fn write_geometry(&self, _out: &mut String) {}

    pub fn write_geometry_of(&self, _s: &TopoShape, _out: &mut String) {}

    pub fn read_geometry(&mut self, _tokens: &mut dyn Iterator<Item = String>) {}

    pub fn read_geometry_of(
        &mut self,
        _t: ShapeType,
        _tokens: &mut dyn Iterator<Item = String>,
        _s: &mut TopoShape,
    ) {
    }

    /// `TopTools_ShapeSet::Write` with empty geometry.
    pub fn write(&self, out: &mut String) {
        self.write_with(out, &EmptyGeomHooks);
    }

    /// `TopTools_ShapeSet::Write` (`cxx:454-550`).
    pub fn write_with<G: ShapeSetGeomHooks>(&self, out: &mut String, geom: &G) {
        out.push('\n');
        out.push_str(ASCII_VERSIONS[self.format_nb as usize]);
        out.push('\n');
        self.locations.write(out);
        geom.write_geometry(out);
        let nb = self.shapes.len();
        out.push_str(&format!("\nTShapes {}\n", nb));
        for s in &self.shapes {
            print_shape_enum(s.shape_type(), out, true);
            out.push('\n');
            geom.write_geometry_of(s, &self.locations, out);
            out.push('\n');
            write_flags(s, out);
            out.push('\n');
            let children = {
                let lock = s.tshape.read().expect("poisoned TShape");
                lock.children.clone()
            };
            let mut col = 0;
            for child in &children {
                self.write_shape_ref(child, out);
                col += 1;
                if col == 10 {
                    out.push('\n');
                    col = 0;
                }
            }
            out.push('*');
            out.push('\n');
        }
        out.push('\n');
    }

    /// `TopTools_ShapeSet::Write(const TopoDS_Shape&)` (`cxx:748-758`).
    pub fn write_shape_ref(&self, s: &TopoShape, out: &mut String) {
        if s.is_null() {
            out.push('*');
            return;
        }
        print_orientation(s.orientation(), out, true);
        let idx = self.index(&s.located(&TopLocLocation::identity()));
        let rev = self.shapes.len() + 1 - idx;
        out.push_str(&rev.to_string());
        out.push(' ');
        out.push_str(&self.locations.index(s.location()).unwrap_or(0).to_string());
        out.push(' ');
    }

    /// `TopTools_ShapeSet::Read` with empty geometry.
    /// Returns leftover tokens (typically the root shape ref after `TShapes`).
    pub fn read(&mut self, input: &str) -> Vec<String> {
        self.read_with(input, &mut EmptyGeomHooks)
    }

    /// Resolve a compact shape ref (`+3 0`) against this set
    /// (`TopTools_ShapeSet::Read(TopoDS_Shape&)`, `cxx:762-809`).
    pub fn shape_from_ref(&self, ori_idx: &str, loc_i: usize) -> Option<TopoShape> {
        resolve_shape_ref(
            &self.shapes,
            self.shapes.len(),
            ori_idx,
            loc_i,
            &self.locations,
        )
    }

    /// `TopTools_ShapeSet::Read` (`cxx:591-730`) with geometry + AddShapes hooks.
    /// Leftover whitespace tokens after `TShapes` are returned (root ref).
    pub fn read_with<G: ShapeSetGeomHooks>(
        &mut self,
        input: &str,
        geom: &mut G,
    ) -> Vec<String> {
        self.clear();
        geom.clear_geometry();
        let mut lines = input.lines().map(|l| l.to_string());
        let mut format = None;
        while let Some(line) = lines.next() {
            let trimmed = line.trim_end_matches(['\r', '\n']).trim();
            if trimmed.is_empty() {
                continue;
            }
            for (i, v) in ASCII_VERSIONS.iter().enumerate().skip(1) {
                if trimmed == *v {
                    format = Some(i as i32);
                    break;
                }
            }
            if format.is_some() {
                break;
            }
        }
        let Some(fmt) = format else {
            return Vec::new();
        };
        self.format_nb = fmt;

        let rest: String = lines.collect::<Vec<_>>().join("\n");
        let mut tokens = rest.split_whitespace().map(|s| s.to_string()).peekable();

        let mut loc_buf = String::new();
        if tokens.peek().map(|s| s.as_str()) == Some("Locations") {
            loc_buf.push_str("Locations ");
            tokens.next();
            let nb = tokens.next().unwrap_or_else(|| "0".into());
            loc_buf.push_str(&nb);
            loc_buf.push('\n');
            let n = nb.parse::<i32>().unwrap_or(0);
            for _ in 0..n {
                let typ = tokens.next().unwrap_or_else(|| "1".into());
                loc_buf.push_str(&typ);
                loc_buf.push('\n');
                if typ == "1" {
                    for _ in 0..12 {
                        if let Some(t) = tokens.next() {
                            loc_buf.push_str(&t);
                            loc_buf.push(' ');
                        }
                    }
                    loc_buf.push('\n');
                } else {
                    loop {
                        let l1 = tokens.next().unwrap_or_else(|| "0".into());
                        loc_buf.push_str(&l1);
                        loc_buf.push(' ');
                        if l1 == "0" {
                            break;
                        }
                        if let Some(p) = tokens.next() {
                            loc_buf.push_str(&p);
                            loc_buf.push(' ');
                        }
                    }
                    loc_buf.push('\n');
                }
            }
            self.locations.read(&loc_buf);
        }

        // `cxx`: FormatNb already set from the banner; triangulation / V2 UV
        // tables must see that version (`BRepTools_ShapeSet::ReadTriangulation`).
        geom.read_geometry(&mut tokens, self.format_nb);

        let Some(hdr) = tokens.next() else {
            return Vec::new();
        };
        if hdr != "TShapes" {
            return Vec::new();
        }
        let nb = tokens
            .next()
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(0);

        for _ in 0..nb {
            let t = read_shape_enum(&mut tokens);
            let mut s = TopoShape::new(t);
            geom.read_geometry_of(t, &mut tokens, &mut s, &self.locations, self.format_nb);
            let flags = tokens.next().unwrap_or_else(|| "0000000".into());
            loop {
                let Some(tok) = tokens.peek().cloned() else {
                    break;
                };
                if tok.starts_with('*') || tok == "*" {
                    tokens.next();
                    break;
                }
                let ori_idx = tokens.next().unwrap_or_default();
                let loc_i = tokens
                    .next()
                    .and_then(|s| s.parse::<usize>().ok())
                    .unwrap_or(0);
                if let Some(child) =
                    resolve_shape_ref(&self.shapes, nb, &ori_idx, loc_i, &self.locations)
                {
                    geom.add_shapes(&mut s, &child);
                }
            }
            apply_flags(&mut s, &flags, self.format_nb);
            self.shapes.push(s);
        }
        // Rebuild the `TShape` index the `Add` path maintains incrementally;
        // first occurrence wins, like the old scan.
        self.by_tshape.clear();
        for (i, s) in self.shapes.iter().enumerate() {
            self.by_tshape.entry(s.shape_addr()).or_insert(i + 1);
        }
        tokens.collect()
    }
}

/// `TopTools_ShapeSet::Read(TopoDS_Shape&, IS, nbshapes)` (`cxx:769-809`).
fn resolve_shape_ref(
    shapes: &[TopoShape],
    nb_shapes: usize,
    ori_idx: &str,
    loc_i: usize,
    locations: &LocationSet,
) -> Option<TopoShape> {
    let mut chars = ori_idx.chars();
    let ori_c = chars.next()?;
    if ori_c == '*' {
        return None;
    }
    let idx_str: String = chars.collect();
    let rev = idx_str.parse::<usize>().ok()?;
    if rev == 0 || nb_shapes < rev {
        return None;
    }
    // 1-based: myShapes(nbshapes - atoi + 1)
    let one_based = nb_shapes - rev + 1;
    let base = shapes.get(one_based - 1)?.clone();
    let ori = match ori_c {
        '+' => Orientation::Forward,
        '-' => Orientation::Reversed,
        'i' => Orientation::Internal,
        'e' => Orientation::External,
        _ => Orientation::Forward,
    };
    let mut child = base.oriented(ori);
    child.set_location(&locations.location(loc_i));
    Some(child)
}

fn write_flags(s: &TopoShape, out: &mut String) {
    let f = s.tshape.read().expect("poisoned").flags;
    out.push(if f.free { '1' } else { '0' });
    out.push(if f.modified { '1' } else { '0' });
    out.push(if f.check { '1' } else { '0' });
    out.push(if f.oriented { '1' } else { '0' });
    out.push(if f.closed { '1' } else { '0' });
    out.push(if f.infinite { '1' } else { '0' });
    out.push(if f.convex { '1' } else { '0' });
}

fn apply_flags(s: &mut TopoShape, flags: &str, format_nb: i32) {
    let b: Vec<char> = flags.chars().collect();
    let get = |i: usize| b.get(i).copied().unwrap_or('0') == '1';
    let mut lock = s.tshape.write().expect("poisoned");
    lock.flags.free = get(0);
    lock.flags.modified = get(1);
    lock.flags.check = if format_nb >= 2 { get(2) } else { false };
    lock.flags.oriented = get(3);
    lock.flags.closed = get(4);
    lock.flags.infinite = get(5);
    lock.flags.convex = get(6);
}

fn print_shape_enum(t: ShapeType, out: &mut String, compact: bool) {
    let s = if compact {
        match t {
            ShapeType::Vertex => "Ve",
            ShapeType::Edge => "Ed",
            ShapeType::Wire => "Wi",
            ShapeType::Face => "Fa",
            ShapeType::Shell => "Sh",
            ShapeType::Solid => "So",
            ShapeType::CompSolid => "CS",
            ShapeType::Compound => "Co",
            ShapeType::Shape => "Sp",
        }
    } else {
        t.to_str()
    };
    out.push_str(s);
}

fn print_orientation(o: Orientation, out: &mut String, compact: bool) {
    if compact {
        out.push(match o {
            Orientation::Forward => '+',
            Orientation::Reversed => '-',
            Orientation::Internal => 'i',
            Orientation::External => 'e',
        });
    } else {
        out.push_str(o.to_str());
    }
}

fn read_shape_enum(tokens: &mut dyn Iterator<Item = String>) -> ShapeType {
    let buf = tokens.next().unwrap_or_else(|| "Co".into());
    match buf.chars().next().unwrap_or('C') {
        'V' => ShapeType::Vertex,
        'E' => ShapeType::Edge,
        'W' => ShapeType::Wire,
        'F' => ShapeType::Face,
        'S' if buf.chars().nth(1) == Some('h') => ShapeType::Shell,
        'S' => ShapeType::Solid,
        'C' if buf.chars().nth(1) == Some('S') => ShapeType::CompSolid,
        _ => ShapeType::Compound,
    }
}
