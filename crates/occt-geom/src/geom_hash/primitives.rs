//! Foundational GeomHash primitives.
//! Sources: `GeomHash_PointHasher.pxx`, `DirectionHasher.pxx`, `VectorHasher.pxx`,
//! `AxisPlacement.pxx`.

use occt_core::gp::{GpAx2, GpDir, GpPnt, GpVec};
use occt_core::precision::{ANGULAR, CONFUSION};

use super::hash_utils::{occt_hash_words, quantized_hash};

/// `GeomHash_PointHasher` (`GeomHash_PointHasher.pxx:24-226`).
#[derive(Debug, Clone, Copy)]
pub struct PointHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for PointHasher {
    fn default() -> Self {
        Self::new(ANGULAR, CONFUSION)
    }
}

impl PointHasher {
    /// `GeomHash_PointHasher(theCompTolerance, theHashTolerance)` (`pxx:49-54`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(gp_Pnt)` hash (`pxx:207-217`).
    pub fn hash(&self, p: &GpPnt) -> u64 {
        let ht = self.hash_tolerance;
        occt_hash_words(&[
            quantized_hash(p.x(), ht),
            quantized_hash(p.y(), ht),
            quantized_hash(p.z(), ht),
        ])
    }

    /// `operator()(gp_Pnt, gp_Pnt)` equal (`pxx:220-225`).
    pub fn eq(&self, a: &GpPnt, b: &GpPnt) -> bool {
        (a.x() - b.x()).abs() <= self.comp_tolerance
            && (a.y() - b.y()).abs() <= self.comp_tolerance
            && (a.z() - b.z()).abs() <= self.comp_tolerance
    }
}

/// `GeomHash_DirectionHasher` (`GeomHash_DirectionHasher.pxx:24-738`).
#[derive(Debug, Clone, Copy)]
pub struct DirectionHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for DirectionHasher {
    fn default() -> Self {
        Self::new(ANGULAR, CONFUSION)
    }
}

impl DirectionHasher {
    /// `GeomHash_DirectionHasher(...)` (`pxx:61-66`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(gp_Dir)` hash (`pxx:719-729`).
    pub fn hash(&self, d: &GpDir) -> u64 {
        let ht = self.hash_tolerance;
        occt_hash_words(&[
            quantized_hash(d.x(), ht),
            quantized_hash(d.y(), ht),
            quantized_hash(d.z(), ht),
        ])
    }

    /// `operator()(gp_Dir, gp_Dir)` equal (`pxx:732-737`).
    pub fn eq(&self, a: &GpDir, b: &GpDir) -> bool {
        (a.x() - b.x()).abs() <= self.comp_tolerance
            && (a.y() - b.y()).abs() <= self.comp_tolerance
            && (a.z() - b.z()).abs() <= self.comp_tolerance
    }
}

/// `GeomHash_VectorHasher` (`GeomHash_VectorHasher.pxx:24-1682`).
#[derive(Debug, Clone, Copy)]
pub struct VectorHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for VectorHasher {
    fn default() -> Self {
        Self::new(ANGULAR, CONFUSION)
    }
}

impl VectorHasher {
    /// `GeomHash_VectorHasher(...)` (`pxx:55-60`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(gp_Vec)` hash (`pxx:1663-1673`).
    pub fn hash(&self, v: &GpVec) -> u64 {
        let ht = self.hash_tolerance;
        occt_hash_words(&[
            quantized_hash(v.x(), ht),
            quantized_hash(v.y(), ht),
            quantized_hash(v.z(), ht),
        ])
    }

    /// `operator()(gp_Vec, gp_Vec)` equal (`pxx:1676-1681`).
    pub fn eq(&self, a: &GpVec, b: &GpVec) -> bool {
        (a.x() - b.x()).abs() <= self.comp_tolerance
            && (a.y() - b.y()).abs() <= self.comp_tolerance
            && (a.z() - b.z()).abs() <= self.comp_tolerance
    }
}

/// `GeomHash_AxisPlacement` (`GeomHash_AxisPlacement.pxx:27-62`).
#[derive(Debug, Clone, Copy)]
pub struct AxisPlacementHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for AxisPlacementHasher {
    fn default() -> Self {
        Self::new(ANGULAR, CONFUSION)
    }
}

impl AxisPlacementHasher {
    /// `GeomHash_AxisPlacement(...)` (`pxx:32-37`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(gp_Ax2)` hash (`pxx:40-50`).
    pub fn hash(&self, ax: &GpAx2) -> u64 {
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ph.hash(&ax.location()),
            dh.hash(&ax.direction()),
            dh.hash(ax.x_direction()),
        ])
    }

    /// `operator()(gp_Ax2, gp_Ax2)` equal (`pxx:53-61`).
    pub fn eq(&self, a: &GpAx2, b: &GpAx2) -> bool {
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        ph.eq(&a.location(), &b.location())
            && dh.eq(&a.direction(), &b.direction())
            && dh.eq(a.x_direction(), b.x_direction())
    }
}
