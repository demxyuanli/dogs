//! ASCII Polygon3D / PolygonOnTriangulation / Triangulation tables.
//! Source: `BRepTools_ShapeSet::{Write,Read}Polygon3D|PolygonOnTriangulation|Triangulation`
//! (OCCT 8.0.1, compact / `.brep` path only).
//!
//! `myPolygons2D` (`AsciiPolygon2DSet`) is Add/Clear only — ShapeSet.cxx has no
//! Write/Read stream arm for PolygonOnSurface (8.0.1).

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::poly::triangulation::Triangle;
use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_geom::geom_tools::{get_real, write_real_at};

/// `WritePolygon3D` / `WritePolygonOnTriangulation` / `WriteTriangulation`
/// (`BRepTools_ShapeSet.cxx:1264-1780`) inherit the `precision(15)` that
/// `TopTools_ShapeSet::Write` sets (`TopTools_ShapeSet.cxx:513`); only the
/// `GeomTools_*Set` tables raise it to 17 for their own bodies.
fn write_real(v: f64, out: &mut String) {
    write_real_at(v, 15, out);
}

/// `myPolygons2D` — AddGeometry only; no stream Write/Read in OCCT 8.0.1.
#[derive(Default, Clone)]
pub struct AsciiPolygon2DSet {
    items: Vec<Arc<Polygon2D>>,
}

impl AsciiPolygon2DSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear()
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

/// `myPolygons3D`.
#[derive(Default, Clone)]
pub struct AsciiPolygon3DSet {
    items: Vec<Arc<Polygon3D>>,
}

impl AsciiPolygon3DSet {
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

    /// Compact `WritePolygon3D` (`cxx:1419-1513`).
    pub fn write(&self, out: &mut String) {
        out.push_str(&format!("Polygon3D {}\n", self.items.len()));
        for poly in &self.items {
            out.push_str(&format!("{} ", poly.nb_nodes()));
            out.push_str(if poly.params.is_some() { "1\n" } else { "0\n" });
            write_real(poly.deflection, out);
            out.push('\n');
            for n in &poly.nodes {
                write_real(n.x(), out);
                out.push(' ');
                write_real(n.y(), out);
                out.push(' ');
                write_real(n.z(), out);
                out.push(' ');
            }
            out.push('\n');
            if let Some(params) = &poly.params {
                for &u in params {
                    write_real(u, out);
                    out.push(' ');
                }
                out.push('\n');
            }
        }
    }

    /// Compact `ReadPolygon3D` (`cxx:1525-1570`).
    pub fn read(&mut self, tokens: &mut dyn Iterator<Item = String>) {
        self.clear();
        let Some(hdr) = tokens.next() else {
            return;
        };
        if !hdr.contains("Polygon3D") {
            return;
        }
        let nb = get_real(tokens) as i32;
        for _ in 0..nb {
            let nbnodes = get_real(tokens) as usize;
            let has_params = get_real(tokens) as i32 != 0;
            let defl = get_real(tokens);
            let mut nodes = Vec::with_capacity(nbnodes);
            for _ in 0..nbnodes {
                nodes.push(GpPnt::new(get_real(tokens), get_real(tokens), get_real(tokens)));
            }
            let mut poly = Polygon3D::new(nodes);
            poly.deflection = defl;
            if has_params {
                let mut params = Vec::with_capacity(nbnodes);
                for _ in 0..nbnodes {
                    params.push(get_real(tokens));
                }
                poly.params = Some(params);
            }
            self.items.push(Arc::new(poly));
        }
    }
}

/// `myNodes` — polygons on triangulation.
#[derive(Default, Clone)]
pub struct AsciiPotSet {
    items: Vec<Arc<PolyPolygonOnTriangulation>>,
}

impl AsciiPotSet {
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

    /// Compact `WritePolygonOnTriangulation` (`cxx:1264-1348`).
    pub fn write(&self, out: &mut String) {
        out.push_str(&format!("PolygonOnTriangulations {}\n", self.items.len()));
        for poly in &self.items {
            out.push_str(&format!("{} ", poly.nb_nodes()));
            for &node in &poly.nodes {
                out.push_str(&format!("{} ", node));
            }
            out.push('\n');
            out.push_str("p ");
            write_real(poly.deflection(), out);
            out.push(' ');
            if let Some(params) = &poly.parameters {
                out.push_str("1 ");
                for &u in params {
                    write_real(u, out);
                    out.push(' ');
                }
                out.push('\n');
            } else {
                out.push_str("0 \n");
            }
        }
    }

    /// Compact `ReadPolygonOnTriangulation` (`cxx:1360+`).
    pub fn read(&mut self, tokens: &mut dyn Iterator<Item = String>) {
        self.clear();
        let Some(hdr) = tokens.next() else {
            return;
        };
        if !hdr.contains("PolygonOnTriangulations") {
            return;
        }
        let nb = get_real(tokens) as i32;
        for _ in 0..nb {
            let nbn = get_real(tokens) as usize;
            let mut poly = PolyPolygonOnTriangulation::new(nbn, false);
            for i in 0..nbn {
                poly.set_node(i, get_real(tokens) as usize);
            }
            // compact: token "p" then deflection
            let maybe_p = tokens.next();
            let defl = if maybe_p.as_deref() == Some("p") {
                get_real(tokens)
            } else if let Some(t) = maybe_p {
                t.parse().unwrap_or(0.0)
            } else {
                0.0
            };
            poly.set_deflection(defl);
            let has_params = get_real(tokens) as i32 != 0;
            if has_params {
                let mut params = Vec::with_capacity(nbn);
                for _ in 0..nbn {
                    params.push(get_real(tokens));
                }
                let _ = poly.set_parameters(params);
            }
            self.items.push(Arc::new(poly));
        }
    }
}

/// `myTriangulations`.
#[derive(Default, Clone)]
pub struct AsciiTriangulationSet {
    items: Vec<(Arc<Triangulation>, bool)>,
}

impl AsciiTriangulationSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.items.clear();
    }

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

    /// Compact `WriteTriangulation` (`cxx:1575+`).
    pub fn write(&self, out: &mut String, format_nb: i32) {
        out.push_str(&format!("Triangulations {}\n", self.items.len()));
        for (tri, need_normals) in &self.items {
            let nb_nodes = tri.nb_nodes();
            let nb_tris = tri.nb_triangles();
            let has_uv = tri.uv_nodes.as_ref().is_some_and(|v| !v.is_empty());
            let write_normals = format_nb >= 3
                && *need_normals
                && tri.normals.as_ref().is_some_and(|v| !v.is_empty());
            out.push_str(&format!("{} {} ", nb_nodes, nb_tris));
            out.push_str(if has_uv { "1 " } else { "0 " });
            if format_nb >= 3 {
                out.push_str(if write_normals { "1 " } else { "0 " });
            }
            write_real(tri.deflection(), out);
            out.push('\n');
            for n in &tri.nodes {
                write_real(n.x(), out);
                out.push(' ');
                write_real(n.y(), out);
                out.push(' ');
                write_real(n.z(), out);
                out.push(' ');
            }
            if has_uv {
                if let Some(uv) = &tri.uv_nodes {
                    for &(u, v) in uv {
                        write_real(u, out);
                        out.push(' ');
                        write_real(v, out);
                        out.push(' ');
                    }
                }
            }
            for t in &tri.triangles {
                out.push_str(&format!("{} {} {} ", t.n0 + 1, t.n1 + 1, t.n2 + 1));
            }
            out.push('\n');
            if write_normals {
                if let Some(normals) = &tri.normals {
                    for n in normals {
                        write_real(n.x(), out);
                        out.push(' ');
                        write_real(n.y(), out);
                        out.push(' ');
                        write_real(n.z(), out);
                        out.push(' ');
                    }
                    out.push('\n');
                }
            }
        }
    }

    /// Compact `ReadTriangulation`.
    pub fn read(&mut self, tokens: &mut dyn Iterator<Item = String>, format_nb: i32) {
        self.clear();
        let Some(hdr) = tokens.next() else {
            return;
        };
        if !hdr.contains("Triangulations") {
            return;
        }
        let nb = get_real(tokens) as i32;
        for _ in 0..nb {
            let nb_nodes = get_real(tokens) as usize;
            let nb_tris = get_real(tokens) as usize;
            let has_uv = get_real(tokens) as i32 != 0;
            let has_normals = if format_nb >= 3 {
                get_real(tokens) as i32 != 0
            } else {
                false
            };
            let defl = get_real(tokens);
            let mut nodes = Vec::with_capacity(nb_nodes);
            for _ in 0..nb_nodes {
                nodes.push(GpPnt::new(get_real(tokens), get_real(tokens), get_real(tokens)));
            }
            let uv_nodes = if has_uv {
                let mut uv = Vec::with_capacity(nb_nodes);
                for _ in 0..nb_nodes {
                    uv.push((get_real(tokens), get_real(tokens)));
                }
                Some(uv)
            } else {
                None
            };
            let mut triangles = Vec::with_capacity(nb_tris);
            for _ in 0..nb_tris {
                let a = get_real(tokens) as usize;
                let b = get_real(tokens) as usize;
                let c = get_real(tokens) as usize;
                triangles.push(Triangle::new(
                    a.saturating_sub(1),
                    b.saturating_sub(1),
                    c.saturating_sub(1),
                ));
            }
            let normals = if has_normals {
                let mut ns = Vec::with_capacity(nb_nodes);
                for _ in 0..nb_nodes {
                    ns.push(GpPnt::new(get_real(tokens), get_real(tokens), get_real(tokens)));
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
    }
}
