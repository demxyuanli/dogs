//! `BinTools_ShapeSet` — binary topology + BRep geometry tables.
//! Source: `ModelingData/TKBRep/BinTools/BinTools_ShapeSet.cxx` (OCCT 8.0.1).

mod read_geom;
mod write_geom;

use occt_core::toploc::TopLocLocation;
use occt_topology::abs::{Orientation, ShapeType};
use occt_topology::builder::TopoBuilder;
use occt_topology::shape::TopoShape;
use occt_topology::topo_tools::is_same_occurrence;

use super::curve2d_set::BinCurve2dSet;
use super::curve_set::BinCurveSet;
use super::format_version::FORMAT_VERSION_CURRENT;
use super::istream::BinIStream;
use super::location_set::BinLocationSet;
use super::mesh_sets::{BinPolygon2DSet, BinPolygon3DSet, BinPotSet, BinTriangulationSet};
use super::ostream::BinOStream;
use super::surface_set::BinSurfaceSet;

/// ASCII version banners embedded in binary streams (`BinTools_ShapeSetBase`).
pub const BIN_ASCII_VERSIONS: [&str; 5] = [
    "",
    "Open CASCADE Topology V1 (c)",
    "Open CASCADE Topology V2 (c)",
    "Open CASCADE Topology V3 (c)",
    "Open CASCADE Topology V4, (c) Open Cascade",
];

/// `BinTools_ShapeSet`.
pub struct BinShapeSet {
    shapes: Vec<TopoShape>,
    locations: BinLocationSet,
    curves: BinCurveSet,
    curves2d: BinCurve2dSet,
    surfaces: BinSurfaceSet,
    polygons3d: BinPolygon3DSet,
    pots: BinPotSet,
    triangulations: BinTriangulationSet,
    /// AddGeometry-only; no stream Write/Read in OCCT 8.0.1.
    polygons2d: BinPolygon2DSet,
    format_nb: i32,
    with_triangles: bool,
    with_normals: bool,
}

impl Default for BinShapeSet {
    fn default() -> Self {
        Self::new()
    }
}

impl BinShapeSet {
    pub fn new() -> Self {
        Self {
            shapes: Vec::new(),
            locations: BinLocationSet::new(),
            curves: BinCurveSet::new(),
            curves2d: BinCurve2dSet::new(),
            surfaces: BinSurfaceSet::new(),
            polygons3d: BinPolygon3DSet::new(),
            pots: BinPotSet::new(),
            triangulations: BinTriangulationSet::new(),
            polygons2d: BinPolygon2DSet::new(),
            format_nb: FORMAT_VERSION_CURRENT.as_i32(),
            with_triangles: false,
            with_normals: false,
        }
    }

    pub fn with_triangles(mut self, v: bool) -> Self {
        self.with_triangles = v;
        self
    }

    pub fn with_normals(mut self, v: bool) -> Self {
        self.with_normals = v;
        self
    }

    pub fn set_format_nb(&mut self, n: i32) {
        if (1..=4).contains(&n) {
            self.format_nb = n;
        }
    }

    pub fn format_nb(&self) -> i32 {
        self.format_nb
    }

    pub fn clear(&mut self) {
        self.curves.clear();
        self.curves2d.clear();
        self.surfaces.clear();
        self.polygons3d.clear();
        self.pots.clear();
        self.triangulations.clear();
        self.polygons2d.clear();
        self.shapes.clear();
        self.locations.clear();
    }

    pub fn nb_shapes(&self) -> usize {
        self.shapes.len()
    }

    pub fn shape(&self, i: usize) -> Option<&TopoShape> {
        if i == 0 {
            return None;
        }
        self.shapes.get(i - 1)
    }

    pub fn index(&self, s: &TopoShape) -> usize {
        if s.is_null() {
            return 0;
        }
        let key = s.located(&TopLocLocation::identity());
        self.shapes
            .iter()
            .position(|x| is_same_occurrence(x, &key))
            .map(|p| p + 1)
            .unwrap_or(0)
    }

    /// `BinTools_ShapeSet::Add`.
    pub fn add(&mut self, s: &TopoShape) -> usize {
        if s.is_null() {
            return 0;
        }
        self.locations.add(s.location());
        let s2 = s.located(&TopLocLocation::identity());
        let existing = self.index(&s2);
        if existing != 0 {
            return existing;
        }
        write_geom::add_geometry(
            &s2,
            &mut self.locations,
            &mut self.curves,
            &mut self.curves2d,
            &mut self.surfaces,
            &mut self.polygons3d,
            &mut self.pots,
            &mut self.triangulations,
            &mut self.polygons2d,
            self.with_triangles,
            self.with_normals,
        );
        let children = {
            let lock = s2.tshape.read().expect("poisoned");
            lock.children.clone()
        };
        for child in &children {
            self.add(child);
        }
        let existing = self.index(&s2);
        if existing != 0 {
            return existing;
        }
        self.shapes.push(s2);
        self.shapes.len()
    }

    /// Full table Write (`BinTools_ShapeSet::Write(OS)`).
    pub fn write(&self, out: &mut BinOStream) {
        out.write_byte(b'\n');
        let ver = BIN_ASCII_VERSIONS
            .get(self.format_nb as usize)
            .copied()
            .unwrap_or(BIN_ASCII_VERSIONS[3]);
        for b in ver.bytes() {
            out.write_byte(b);
        }
        out.write_byte(b'\n');

        self.locations.write(out);
        self.write_geometry(out);

        let nb = self.shapes.len();
        let hdr = format!("\nTShapes {nb}\n");
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for s in &self.shapes {
            out.write_byte(s.shape_type() as u8);
            write_geom::write_shape_geom(
                s,
                &self.locations,
                &self.curves,
                &self.curves2d,
                &self.surfaces,
                &self.polygons3d,
                &self.pots,
                &self.triangulations,
                self.with_triangles,
                self.format_nb,
                out,
            );
            write_flags(s, out);
            let children = {
                let lock = s.tshape.read().expect("poisoned");
                lock.children.clone()
            };
            for child in &children {
                self.write_shape_ref(child, out);
            }
            self.write_shape_ref(&TopoShape::new(ShapeType::Shape), out);
        }
    }

    /// Root shape ref (`BinTools_ShapeSet::Write(S, OS)`).
    pub fn write_shape_ref(&self, s: &TopoShape, out: &mut BinOStream) {
        if s.is_null() {
            out.write_byte(b'*');
            return;
        }
        out.write_byte(s.orientation() as u8);
        let idx = self.index(&s.located(&TopLocLocation::identity()));
        let rev = (self.shapes.len() + 1 - idx) as i32;
        out.write_integer(rev);
        out.write_integer(self.locations.index(s.location()).unwrap_or(0) as i32);
    }

    fn write_geometry(&self, out: &mut BinOStream) {
        self.curves2d.write(out);
        self.curves.write(out);
        self.polygons3d.write(out);
        self.pots.write(out);
        self.surfaces.write(out);
        self.triangulations.write(out, self.format_nb);
    }

    /// Full table Read; returns whether a trailing root ref remains in `is`.
    pub fn read(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinShapeError> {
        self.clear();
        let format = read_format_banner(is)?;
        self.format_nb = format;

        self.locations
            .read_stream(is)
            .map_err(|_| BinShapeError::Locations)?;
        self.read_geometry(is)?;

        let word = super::ascii_header::read_word(is).map_err(|_| BinShapeError::NotTShapes)?;
        if word != "TShapes" {
            return Err(BinShapeError::NotTShapes);
        }
        let nb = super::ascii_header::read_i32_ascii(is).map_err(|_| BinShapeError::NotTShapes)?;
        super::ascii_header::consume_one(is).map_err(|_| BinShapeError::Eof)?;

        for _ in 0..nb {
            let tbyte = is.read_byte().map_err(|_| BinShapeError::Eof)?;
            let t = shape_type_from_u8(tbyte).ok_or(BinShapeError::BadShapeType)?;
            let mut s = TopoShape::new(t);
            read_geom::read_shape_geom(
                t,
                is,
                &mut s,
                &self.locations,
                &self.curves,
                &self.curves2d,
                &self.surfaces,
                &self.polygons3d,
                &self.pots,
                &self.triangulations,
                self.with_triangles,
                self.format_nb,
            )?;
            read_flags_and_subs(&mut s, is, nb as usize, &self.shapes, &self.locations)?;
            self.shapes.push(s);
        }
        Ok(())
    }

    fn read_geometry(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinShapeError> {
        self.curves2d
            .read_stream(is)
            .map_err(|_| BinShapeError::Curves2d)?;
        self.curves
            .read_stream(is)
            .map_err(|_| BinShapeError::Curves)?;
        self.polygons3d
            .read_stream(is)
            .map_err(|_| BinShapeError::Polygons)?;
        self.pots
            .read_stream(is)
            .map_err(|_| BinShapeError::Polygons)?;
        self.surfaces
            .read_stream(is)
            .map_err(|_| BinShapeError::Surfaces)?;
        self.triangulations
            .read_stream(is, self.format_nb)
            .map_err(|_| BinShapeError::Triangles)?;
        Ok(())
    }

    /// Read root shape ref after tables (`BinTools::Read` → `ReadSubs`).
    pub fn read_root(&self, is: &mut BinIStream<'_>) -> Result<TopoShape, BinShapeError> {
        read_sub_ref(is, self.shapes.len(), &self.shapes, &self.locations)?
            .ok_or(BinShapeError::NullRoot)
    }
}

/// Errors from binary ShapeSet IO.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinShapeError {
    Eof,
    BadVersion,
    Locations,
    Curves,
    Curves2d,
    Surfaces,
    Polygons,
    Triangles,
    NotTShapes,
    BadShapeType,
    NullRoot,
    Geometry,
}

impl std::fmt::Display for BinShapeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "BinTools_ShapeSet: {self:?}")
    }
}

impl std::error::Error for BinShapeError {}

fn write_flags(s: &TopoShape, out: &mut BinOStream) {
    let f = s.tshape.read().expect("poisoned").flags;
    out.write_bool(f.free);
    out.write_bool(f.modified);
    out.write_bool(f.check);
    out.write_bool(f.oriented);
    out.write_bool(f.closed);
    out.write_bool(f.infinite);
    out.write_bool(f.convex);
}

fn read_flags_and_subs(
    s: &mut TopoShape,
    is: &mut BinIStream<'_>,
    nb_shapes: usize,
    shapes: &[TopoShape],
    locations: &BinLocationSet,
) -> Result<(), BinShapeError> {
    let free = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let modified = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let checked = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let orientable = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let closed = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let infinite = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let convex = is.read_bool().map_err(|_| BinShapeError::Eof)?;

    loop {
        let Some(child) = read_sub_ref(is, nb_shapes, shapes, locations)? else {
            break;
        };
        TopoBuilder::new().add(s, &child);
    }

    {
        let mut lock = s.tshape.write().expect("poisoned");
        lock.flags.free = free;
        lock.flags.modified = modified;
        lock.flags.check = checked;
        lock.flags.oriented = orientable;
        lock.flags.closed = closed;
        lock.flags.infinite = infinite;
        lock.flags.convex = convex;
    }
    Ok(())
}

fn read_sub_ref(
    is: &mut BinIStream<'_>,
    nb_shapes: usize,
    shapes: &[TopoShape],
    locations: &BinLocationSet,
) -> Result<Option<TopoShape>, BinShapeError> {
    // OCCT: `IS >> aChar` — for `*` terminator; else orientation byte.
    // Prefer raw byte to avoid whitespace quirks on binary 0.
    let a = is.read_byte().map_err(|_| BinShapeError::Eof)?;
    if a == b'*' {
        return Ok(None);
    }
    let ori = match a {
        0 => Orientation::Forward,
        1 => Orientation::Reversed,
        2 => Orientation::Internal,
        3 => Orientation::External,
        _ => Orientation::Forward,
    };
    let rev = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
    let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
    if rev == 0 || nb_shapes < rev {
        return Ok(None);
    }
    let one_based = nb_shapes - rev + 1;
    let base = shapes
        .get(one_based - 1)
        .cloned()
        .ok_or(BinShapeError::Geometry)?;
    let mut child = base.oriented(ori);
    child.set_location(&locations.location(l));
    Ok(Some(child))
}

fn read_format_banner(is: &mut BinIStream<'_>) -> Result<i32, BinShapeError> {
    loop {
        let mut line = Vec::new();
        loop {
            let b = match is.read_byte() {
                Ok(b) => b,
                Err(_) => return Err(BinShapeError::BadVersion),
            };
            if b == b'\n' {
                break;
            }
            if b != b'\r' {
                line.push(b);
            }
        }
        while line.last() == Some(&b'\r') {
            line.pop();
        }
        let s = std::str::from_utf8(&line).unwrap_or("");
        if s.is_empty() {
            continue;
        }
        for (i, v) in BIN_ASCII_VERSIONS.iter().enumerate().skip(1) {
            if s == *v {
                return Ok(i as i32);
            }
        }
    }
}

fn shape_type_from_u8(b: u8) -> Option<ShapeType> {
    match b {
        0 => Some(ShapeType::Compound),
        1 => Some(ShapeType::CompSolid),
        2 => Some(ShapeType::Solid),
        3 => Some(ShapeType::Shell),
        4 => Some(ShapeType::Face),
        5 => Some(ShapeType::Wire),
        6 => Some(ShapeType::Edge),
        7 => Some(ShapeType::Vertex),
        8 => Some(ShapeType::Shape),
        _ => None,
    }
}
