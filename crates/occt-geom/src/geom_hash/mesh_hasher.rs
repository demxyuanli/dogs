//! Mesh GeomHash: Triangulation / Polygon3D / Polygon2D / PolygonOnTri
//! (`GeomHash_TriangulationHasher.cxx`, `Polygon*Hasher.cxx`).

use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_core::precision::Precision;

use super::hash_utils::{occt_hash_i32, occt_hash_i64, occt_hash_words, quantized_hash};

/// `GeomHash_TriangulationHasher` (`GeomHash_TriangulationHasher.hxx` / `.cxx`).
#[derive(Debug, Clone, Copy)]
pub struct TriangulationHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for TriangulationHasher {
    fn default() -> Self {
        // Defaults: `Precision::Confusion` style for Comp/Hash in cxx ctor;
        // mesh hashers in hxx use Computational for PolygonOnTri only.
        Self::new(Precision::COMPUTATIONAL, Precision::COMPUTATIONAL)
    }
}

impl TriangulationHasher {
    /// `GeomHash_TriangulationHasher(theCompTolerance, theHashTolerance)`
    /// (`cxx:33-38`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(Handle(Poly_Triangulation))` hash (`cxx:40-92`).
    pub fn hash(&self, tri: Option<&Arc<Triangulation>>) -> u64 {
        let Some(tri) = tri else {
            return 0;
        };
        let ht = self.hash_tolerance;
        let mut combined = [0_u64; 20];
        combined[0] = occt_hash_i32(tri.nodes.len() as i32);
        combined[1] = occt_hash_i32(tri.triangles.len() as i32);
        combined[2] = occt_hash_i32(if tri.uv_nodes.is_some() { 1 } else { 0 });
        combined[3] = quantized_hash(tri.deflection(), ht);
        if !tri.nodes.is_empty() {
            let first = &tri.nodes[0];
            let last = &tri.nodes[tri.nodes.len() - 1];
            combined[4] = quantized_hash(first.x(), ht);
            combined[5] = quantized_hash(first.y(), ht);
            combined[6] = quantized_hash(first.z(), ht);
            combined[7] = quantized_hash(last.x(), ht);
            combined[8] = quantized_hash(last.y(), ht);
            combined[9] = quantized_hash(last.z(), ht);
        }
        if !tri.triangles.is_empty() {
            let t0 = &tri.triangles[0];
            let tn = &tri.triangles[tri.triangles.len() - 1];
            // OCCT triangle indices are 1-based; Dogs stores 0-based.
            combined[10] = occt_hash_i32((t0.n0 + 1) as i32);
            combined[11] = occt_hash_i32((t0.n1 + 1) as i32);
            combined[12] = occt_hash_i32((t0.n2 + 1) as i32);
            combined[13] = occt_hash_i32((tn.n0 + 1) as i32);
            combined[14] = occt_hash_i32((tn.n1 + 1) as i32);
            combined[15] = occt_hash_i32((tn.n2 + 1) as i32);
        }
        if let Some(uv) = &tri.uv_nodes {
            if !uv.is_empty() {
                let (fx, fy) = uv[0];
                let (lx, ly) = uv[uv.len() - 1];
                combined[16] = quantized_hash(fx, ht);
                combined[17] = quantized_hash(fy, ht);
                combined[18] = quantized_hash(lx, ht);
                combined[19] = quantized_hash(ly, ht);
            }
        }
        occt_hash_words(&combined)
    }

    /// `operator()(Handle, Handle)` equal (`cxx:94-158`).
    pub fn eq(&self, a: Option<&Arc<Triangulation>>, b: Option<&Arc<Triangulation>>) -> bool {
        match (a, b) {
            (None, None) => true,
            (None, Some(_)) | (Some(_), None) => false,
            (Some(a), Some(b)) => {
                if a.nodes.len() != b.nodes.len()
                    || a.triangles.len() != b.triangles.len()
                    || a.uv_nodes.is_some() != b.uv_nodes.is_some()
                {
                    return false;
                }
                if (a.deflection() - b.deflection()).abs() > self.comp_tolerance {
                    return false;
                }
                for (pa, pb) in a.nodes.iter().zip(b.nodes.iter()) {
                    if (pa.x() - pb.x()).abs() > self.comp_tolerance
                        || (pa.y() - pb.y()).abs() > self.comp_tolerance
                        || (pa.z() - pb.z()).abs() > self.comp_tolerance
                    {
                        return false;
                    }
                }
                for (ta, tb) in a.triangles.iter().zip(b.triangles.iter()) {
                    if ta.n0 != tb.n0 || ta.n1 != tb.n1 || ta.n2 != tb.n2 {
                        return false;
                    }
                }
                if let (Some(ua), Some(ub)) = (&a.uv_nodes, &b.uv_nodes) {
                    for ((ax, ay), (bx, by)) in ua.iter().zip(ub.iter()) {
                        if (ax - bx).abs() > self.comp_tolerance
                            || (ay - by).abs() > self.comp_tolerance
                        {
                            return false;
                        }
                    }
                }
                true
            }
        }
    }
}

/// `GeomHash_Polygon3DHasher` (`GeomHash_Polygon3DHasher.cxx`).
#[derive(Debug, Clone, Copy)]
pub struct Polygon3DHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for Polygon3DHasher {
    fn default() -> Self {
        Self::new(Precision::COMPUTATIONAL, Precision::COMPUTATIONAL)
    }
}

impl Polygon3DHasher {
    /// `GeomHash_Polygon3DHasher(...)` (`cxx:32-37`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(Handle(Poly_Polygon3D))` hash (`cxx:39-72`).
    pub fn hash(&self, poly: Option<&Arc<Polygon3D>>) -> u64 {
        let Some(poly) = poly else {
            return 0;
        };
        let ht = self.hash_tolerance;
        let mut combined = [0_u64; 11];
        combined[0] = occt_hash_i32(poly.nodes.len() as i32);
        combined[1] = occt_hash_i32(if poly.params.is_some() { 1 } else { 0 });
        combined[2] = quantized_hash(poly.deflection, ht);
        if !poly.nodes.is_empty() {
            let first = &poly.nodes[0];
            let last = &poly.nodes[poly.nodes.len() - 1];
            combined[3] = quantized_hash(first.x(), ht);
            combined[4] = quantized_hash(first.y(), ht);
            combined[5] = quantized_hash(first.z(), ht);
            combined[6] = quantized_hash(last.x(), ht);
            combined[7] = quantized_hash(last.y(), ht);
            combined[8] = quantized_hash(last.z(), ht);
            if let Some(params) = &poly.params {
                if !params.is_empty() {
                    combined[9] = quantized_hash(params[0], ht);
                    combined[10] = quantized_hash(params[params.len() - 1], ht);
                }
            }
        }
        occt_hash_words(&combined)
    }

    /// `operator()(Handle, Handle)` equal (`cxx:74-123`).
    pub fn eq(&self, a: Option<&Arc<Polygon3D>>, b: Option<&Arc<Polygon3D>>) -> bool {
        match (a, b) {
            (None, None) => true,
            (None, Some(_)) | (Some(_), None) => false,
            (Some(a), Some(b)) => {
                if a.nodes.len() != b.nodes.len() || a.params.is_some() != b.params.is_some() {
                    return false;
                }
                if (a.deflection - b.deflection).abs() > self.comp_tolerance {
                    return false;
                }
                for (pa, pb) in a.nodes.iter().zip(b.nodes.iter()) {
                    if (pa.x() - pb.x()).abs() > self.comp_tolerance
                        || (pa.y() - pb.y()).abs() > self.comp_tolerance
                        || (pa.z() - pb.z()).abs() > self.comp_tolerance
                    {
                        return false;
                    }
                }
                if let (Some(pa), Some(pb)) = (&a.params, &b.params) {
                    for (x, y) in pa.iter().zip(pb.iter()) {
                        if (x - y).abs() > self.comp_tolerance {
                            return false;
                        }
                    }
                }
                true
            }
        }
    }
}

/// `GeomHash_Polygon2DHasher` (`GeomHash_Polygon2DHasher.cxx`).
#[derive(Debug, Clone, Copy)]
pub struct Polygon2DHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for Polygon2DHasher {
    fn default() -> Self {
        Self::new(Precision::COMPUTATIONAL, Precision::COMPUTATIONAL)
    }
}

impl Polygon2DHasher {
    /// `GeomHash_Polygon2DHasher(...)` (`cxx:32-37`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(Handle(Poly_Polygon2D))` hash (`cxx:39-63`).
    pub fn hash(&self, poly: Option<&Arc<Polygon2D>>) -> u64 {
        let Some(poly) = poly else {
            return 0;
        };
        let ht = self.hash_tolerance;
        let mut combined = [0_u64; 6];
        combined[0] = occt_hash_i32(poly.nodes.len() as i32);
        combined[1] = quantized_hash(poly.deflection, ht);
        if !poly.nodes.is_empty() {
            let first = &poly.nodes[0];
            let last = &poly.nodes[poly.nodes.len() - 1];
            combined[2] = quantized_hash(first.x(), ht);
            combined[3] = quantized_hash(first.y(), ht);
            combined[4] = quantized_hash(last.x(), ht);
            combined[5] = quantized_hash(last.y(), ht);
        }
        occt_hash_words(&combined)
    }

    /// `operator()(Handle, Handle)` equal (`cxx:65-96`).
    pub fn eq(&self, a: Option<&Arc<Polygon2D>>, b: Option<&Arc<Polygon2D>>) -> bool {
        match (a, b) {
            (None, None) => true,
            (None, Some(_)) | (Some(_), None) => false,
            (Some(a), Some(b)) => {
                if a.nodes.len() != b.nodes.len() {
                    return false;
                }
                if (a.deflection - b.deflection).abs() > self.comp_tolerance {
                    return false;
                }
                for (pa, pb) in a.nodes.iter().zip(b.nodes.iter()) {
                    if (pa.x() - pb.x()).abs() > self.comp_tolerance
                        || (pa.y() - pb.y()).abs() > self.comp_tolerance
                    {
                        return false;
                    }
                }
                true
            }
        }
    }
}

/// `PolygonOnTriHashKey` (`GeomHash_PolygonOnTriHasher.hxx:25-29`).
#[derive(Clone)]
pub struct PolygonOnTriHashKey {
    pub poly: Option<Arc<PolyPolygonOnTriangulation>>,
    pub tri_rep_id: u32,
}

/// `GeomHash_PolygonOnTriHasher` (`GeomHash_PolygonOnTriHasher.cxx`).
#[derive(Debug, Clone, Copy)]
pub struct PolygonOnTriHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for PolygonOnTriHasher {
    fn default() -> Self {
        // `hxx:37-38`: Computational / Computational.
        Self::new(Precision::COMPUTATIONAL, Precision::COMPUTATIONAL)
    }
}

impl PolygonOnTriHasher {
    /// `GeomHash_PolygonOnTriHasher(...)` (`cxx:30-35`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(PolygonOnTriHashKey)` hash (`cxx:37-67`).
    pub fn hash(&self, key: &PolygonOnTriHashKey) -> u64 {
        let mut combined = [0_u64; 9];
        combined[0] = occt_hash_i64(key.tri_rep_id as i64);
        let Some(poly) = &key.poly else {
            combined[1] = occt_hash_i32(1);
            return occt_hash_words(&combined);
        };
        let ht = self.hash_tolerance;
        combined[2] = occt_hash_i32(poly.nodes.len() as i32);
        combined[3] = occt_hash_i32(if poly.has_parameters() { 1 } else { 0 });
        combined[4] = quantized_hash(poly.deflection, ht);
        if !poly.nodes.is_empty() {
            // Nodes are already OCCT 1-based indices in this port.
            combined[5] = occt_hash_i32(poly.nodes[0] as i32);
            combined[6] = occt_hash_i32(poly.nodes[poly.nodes.len() - 1] as i32);
            if let Some(params) = &poly.parameters {
                if !params.is_empty() {
                    combined[7] = quantized_hash(params[0], ht);
                    combined[8] = quantized_hash(params[params.len() - 1], ht);
                }
            }
        }
        occt_hash_words(&combined)
    }

    /// `operator()(key, key)` equal (`cxx:69-117`).
    pub fn eq(&self, a: &PolygonOnTriHashKey, b: &PolygonOnTriHashKey) -> bool {
        if a.tri_rep_id != b.tri_rep_id {
            return false;
        }
        match (&a.poly, &b.poly) {
            (None, None) => true,
            (None, Some(_)) | (Some(_), None) => false,
            (Some(pa), Some(pb)) => {
                if pa.nodes.len() != pb.nodes.len()
                    || pa.has_parameters() != pb.has_parameters()
                {
                    return false;
                }
                if (pa.deflection - pb.deflection).abs() > self.comp_tolerance {
                    return false;
                }
                if pa.nodes != pb.nodes {
                    return false;
                }
                if let (Some(aa), Some(bb)) = (&pa.parameters, &pb.parameters) {
                    for (x, y) in aa.iter().zip(bb.iter()) {
                        if (x - y).abs() > self.comp_tolerance {
                            return false;
                        }
                    }
                }
                true
            }
        }
    }
}
