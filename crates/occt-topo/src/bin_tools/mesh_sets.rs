//! Binary Polygon3D / PolygonOnTriangulation / Triangulation tables.
//! Source: `BinTools_ShapeSet::{Write,Read}Polygon3D|PolygonOnTriangulation|Triangulation`
//! (OCCT 8.0.1).
//!
//! `myPolygons2D` (`BinPolygon2DSet`) is Add/Clear only — no stream Write/Read
//! for PolygonOnSurface in BinTools_ShapeSet.cxx (8.0.1).

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_core::poly::triangulation::Triangle;

use super::istream::{BinIStream, BinStreamError};
use super::ostream::BinOStream;

/// `myPolygons3D` (`NCollection_IndexedMap` of `Poly_Polygon3D`).
#[derive(Default, Clone)]
pub struct BinPolygon3DSet {
    items: Vec<Arc<Polygon3D>>,
}

impl BinPolygon3DSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }

    pub fn add(&mut self, p: Arc<Polygon3D>) -> usize {
        if let Some(i) = self.index(&p) {
            return i;
        }
        self.items.push(p);
        self.items.len()
    }

    pub fn index(&self, p: &Arc<Polygon3D>) -> Option<usize> {
        self.items
            .iter()
            .position(|x| Arc::ptr_eq(x, p))
            .map(|i| i + 1)
    }

    pub fn get(&self, i: usize) -> Option<Arc<Polygon3D>> {
        if i == 0 {
            return None;
        }
        self.items.get(i - 1).cloned()
    }

    pub fn extent(&self) -> usize {
        self.items.len()
    }

    /// `WritePolygon3D` (`cxx:1375-1418`).
    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("Polygon3D {}\n", self.items.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for poly in &self.items {
            out.write_integer(poly.nb_nodes() as i32);
            out.write_bool(poly.params.is_some());
            out.write_real(poly.deflection);
            for n in &poly.nodes {
                out.write_real(n.x());
                out.write_real(n.y());
                out.write_real(n.z());
            }
            if let Some(params) = &poly.params {
                for &u in params {
                    out.write_real(u);
                }
            }
        }
    }

    /// `ReadPolygon3D` (`cxx:1423-1480`).
    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinStreamError> {
        self.clear();
        let n = super::ascii_header::read_named_count(is, "Polygon3D")?;
        for _ in 0..n {
            let nb = is.read_integer()? as usize;
            let has_params = is.read_bool()?;
            let defl = is.read_real()?;
            let mut nodes = Vec::with_capacity(nb);
            for _ in 0..nb {
                let x = is.read_real()?;
                let y = is.read_real()?;
                let z = is.read_real()?;
                nodes.push(GpPnt::new(x, y, z));
            }
            let mut poly = Polygon3D::new(nodes);
            poly.deflection = defl;
            if has_params {
                let mut params = Vec::with_capacity(nb);
                for _ in 0..nb {
                    params.push(is.read_real()?);
                }
                poly.params = Some(params);
            }
            self.items.push(Arc::new(poly));
        }
        Ok(())
    }
}

/// `myNodes` — polygons on triangulation.
#[derive(Default, Clone)]
pub struct BinPotSet {
    items: Vec<Arc<PolyPolygonOnTriangulation>>,
}

impl BinPotSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }

    pub fn add(&mut self, p: Arc<PolyPolygonOnTriangulation>) -> usize {
        if let Some(i) = self.index(&p) {
            return i;
        }
        self.items.push(p);
        self.items.len()
    }

    pub fn index(&self, p: &Arc<PolyPolygonOnTriangulation>) -> Option<usize> {
        self.items
            .iter()
            .position(|x| Arc::ptr_eq(x, p))
            .map(|i| i + 1)
    }

    pub fn get(&self, i: usize) -> Option<Arc<PolyPolygonOnTriangulation>> {
        if i == 0 {
            return None;
        }
        self.items.get(i - 1).cloned()
    }

    pub fn extent(&self) -> usize {
        self.items.len()
    }

    /// `WritePolygonOnTriangulation` (`cxx:1266-1309`).
    pub fn write(&self, out: &mut BinOStream) {
        let hdr = format!("PolygonOnTriangulations {}\n", self.items.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for poly in &self.items {
            out.write_integer(poly.nb_nodes() as i32);
            for &node in &poly.nodes {
                out.write_integer(node as i32);
            }
            out.write_real(poly.deflection());
            if let Some(params) = &poly.parameters {
                out.write_bool(true);
                for &u in params {
                    out.write_real(u);
                }
            } else {
                out.write_bool(false);
            }
        }
    }

    /// `ReadPolygonOnTriangulation` (`cxx:1314-1370`).
    pub fn read_stream(&mut self, is: &mut BinIStream<'_>) -> Result<(), BinStreamError> {
        self.clear();
        let n = super::ascii_header::read_named_count(is, "PolygonOnTriangulations")?;
        for _ in 0..n {
            let nb = is.read_integer()? as usize;
            let mut poly = PolyPolygonOnTriangulation::new(nb, false);
            for i in 0..nb {
                let node = is.read_integer()? as usize;
                poly.set_node(i, node);
            }
            poly.set_deflection(is.read_real()?);
            if is.read_bool()? {
                let mut params = Vec::with_capacity(nb);
                for _ in 0..nb {
                    params.push(is.read_real()?);
                }
                let _ = poly.set_parameters(params);
            }
            self.items.push(Arc::new(poly));
        }
        Ok(())
    }
}

/// `myTriangulations` — triangulation + whether normals should be written.
#[derive(Default, Clone)]
pub struct BinTriangulationSet {
    items: Vec<(Arc<Triangulation>, bool)>,
}

impl BinTriangulationSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }

    /// `Add(Tr, needNormals)` — first insert wins for the normals flag.
    pub fn add(&mut self, tri: Arc<Triangulation>, need_normals: bool) -> usize {
        if let Some(i) = self.index(&tri) {
            return i;
        }
        self.items.push((tri, need_normals));
        self.items.len()
    }

    pub fn index(&self, tri: &Arc<Triangulation>) -> Option<usize> {
        self.items
            .iter()
            .position(|(x, _)| Arc::ptr_eq(x, tri))
            .map(|i| i + 1)
    }

    pub fn get(&self, i: usize) -> Option<Arc<Triangulation>> {
        if i == 0 {
            return None;
        }
        self.items.get(i - 1).map(|(t, _)| t.clone())
    }

    pub fn extent(&self) -> usize {
        self.items.len()
    }

    /// `WriteTriangulation` (`cxx:1485-1561`).
    pub fn write(&self, out: &mut BinOStream, format_nb: i32) {
        let hdr = format!("Triangulations {}\n", self.items.len());
        for b in hdr.bytes() {
            out.write_byte(b);
        }
        for (tri, need_normals) in &self.items {
            let nb_nodes = tri.nb_nodes();
            let nb_tris = tri.nb_triangles();
            let has_uv = tri.uv_nodes.as_ref().is_some_and(|v| !v.is_empty());
            let write_normals =
                format_nb >= 4 && *need_normals && tri.normals.as_ref().is_some_and(|v| !v.is_empty());
            out.write_integer(nb_nodes as i32);
            out.write_integer(nb_tris as i32);
            out.write_bool(has_uv);
            if format_nb >= 4 {
                out.write_bool(write_normals);
            }
            out.write_real(tri.deflection());
            for n in &tri.nodes {
                out.write_real(n.x());
                out.write_real(n.y());
                out.write_real(n.z());
            }
            if has_uv {
                if let Some(uv) = &tri.uv_nodes {
                    for &(u, v) in uv {
                        out.write_real(u);
                        out.write_real(v);
                    }
                }
            }
            for t in &tri.triangles {
                // OCCT Poly_Triangle values are 1-based.
                out.write_integer((t.n0 + 1) as i32);
                out.write_integer((t.n1 + 1) as i32);
                out.write_integer((t.n2 + 1) as i32);
            }
            if write_normals {
                if let Some(normals) = &tri.normals {
                    for n in normals {
                        out.write_short_real(n.x() as f32);
                        out.write_short_real(n.y() as f32);
                        out.write_short_real(n.z() as f32);
                    }
                }
            }
        }
    }

    /// `ReadTriangulation` (`cxx:1566-1656`).
    pub fn read_stream(
        &mut self,
        is: &mut BinIStream<'_>,
        format_nb: i32,
    ) -> Result<(), BinStreamError> {
        self.clear();
        let n = super::ascii_header::read_named_count(is, "Triangulations")?;
        for _ in 0..n {
            let nb_nodes = is.read_integer()? as usize;
            let nb_tris = is.read_integer()? as usize;
            let has_uv = is.read_bool()?;
            let has_normals = if format_nb >= 4 {
                is.read_bool()?
            } else {
                false
            };
            let defl = is.read_real()?;
            let mut nodes = Vec::with_capacity(nb_nodes);
            for _ in 0..nb_nodes {
                nodes.push(GpPnt::new(is.read_real()?, is.read_real()?, is.read_real()?));
            }
            let uv_nodes = if has_uv {
                let mut uv = Vec::with_capacity(nb_nodes);
                for _ in 0..nb_nodes {
                    uv.push((is.read_real()?, is.read_real()?));
                }
                Some(uv)
            } else {
                None
            };
            let mut triangles = Vec::with_capacity(nb_tris);
            for _ in 0..nb_tris {
                let a = is.read_integer()? as usize;
                let b = is.read_integer()? as usize;
                let c = is.read_integer()? as usize;
                triangles.push(Triangle::new(a.saturating_sub(1), b.saturating_sub(1), c.saturating_sub(1)));
            }
            let normals = if has_normals {
                let mut ns = Vec::with_capacity(nb_nodes);
                for _ in 0..nb_nodes {
                    let x = is.read_short_real()? as f64;
                    let y = is.read_short_real()? as f64;
                    let z = is.read_short_real()? as f64;
                    ns.push(GpPnt::new(x, y, z));
                }
                Some(ns)
            } else {
                None
            };
            let mut tri = Triangulation::new(nodes, triangles);
            tri.set_deflection(defl);
            if let Some(uv) = uv_nodes {
                tri.uv_nodes = Some(uv);
            }
            if let Some(ns) = normals {
                tri.normals = Some(ns);
            }
            self.items.push((Arc::new(tri), has_normals));
        }
        Ok(())
    }
}

/// `myPolygons2D` — AddGeometry only; no stream Write/Read in OCCT 8.0.1.
#[derive(Default, Clone)]
pub struct BinPolygon2DSet {
    items: Vec<Arc<Polygon2D>>,
}

impl BinPolygon2DSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }

    pub fn add(&mut self, p: Arc<Polygon2D>) -> usize {
        if let Some(i) = self.index(&p) {
            return i;
        }
        self.items.push(p);
        self.items.len()
    }

    pub fn index(&self, p: &Arc<Polygon2D>) -> Option<usize> {
        self.items
            .iter()
            .position(|x| Arc::ptr_eq(x, p))
            .map(|i| i + 1)
    }

    pub fn get(&self, i: usize) -> Option<Arc<Polygon2D>> {
        if i == 0 {
            return None;
        }
        self.items.get(i - 1).cloned()
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }
}
