//! `StepToTopoDS_PointPair` (`StepToTopoDS_PointPair.hxx`).

/// Unordered pair of STEP `CARTESIAN_POINT` entity ids used as the edge-bind
/// key in `StepToTopoDS_Tool::IsEdgeBound` / `BindEdge` / `FindEdge`.
///
/// Equality matches OCCT (`hxx:39-43`): `(a,b) == (b,a)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PointPair {
    a: usize,
    b: usize,
}

impl PointPair {
    /// `StepToTopoDS_PointPair(P1, P2)` — stores the ordered pair; hash/eq are
    /// commutative (`hxx:55-66` sorts hash inputs).
    pub fn new(p1: usize, p2: usize) -> Self {
        Self { a: p1, b: p2 }
    }

    pub fn point1(&self) -> usize {
        self.a
    }

    pub fn point2(&self) -> usize {
        self.b
    }

    /// Canonical key for `HashMap` storage (min, max), matching OCCT's
    /// commutative hash.
    pub fn map_key(&self) -> (usize, usize) {
        if self.a <= self.b {
            (self.a, self.b)
        } else {
            (self.b, self.a)
        }
    }
}
