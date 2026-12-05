//! `BRepPrim_Direction` and the index tables of `BRepPrim_GWedge`.
//!
//! Source: `BRepPrim_Direction.hxx` (31 lines) and `BRepPrim_GWedge.cxx:33-152`,
//! OCCT 8.0.1.
//!
//! | OCCT function (`cxx`)            | Rust function   |
//! |----------------------------------|-----------------|
//! | `BRepPrim_Wedge_NumDir1` (`:50`) | [`num_dir1`]    |
//! | `BRepPrim_Wedge_NumDir2` (`:60`) | [`num_dir2`]    |
//! | `BRepPrim_Wedge_NumDir3` (`:76`) | [`num_dir3`]    |
//! | `BRepPrim_Wedge_Check` (`:96`)   | [`wedge_check`] |
//! | `BRepPrim_Wedge_Init` (`:130`)   | [`WedgeInit`]   |

/// `BRepPrim_Direction` (`BRepPrim_Direction.hxx:21-28`).
///
/// The discriminants follow the declaration order, which the index tables
/// `num` / `val` / `tab` of `BRepPrim_GWedge.cxx:37-43` are built on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Direction {
    /// `BRepPrim_XMin` (`hxx:23`).
    XMin = 0,
    /// `BRepPrim_XMax` (`hxx:24`).
    XMax = 1,
    /// `BRepPrim_YMin` (`hxx:25`).
    YMin = 2,
    /// `BRepPrim_YMax` (`hxx:26`).
    YMax = 3,
    /// `BRepPrim_ZMin` (`hxx:27`).
    ZMin = 4,
    /// `BRepPrim_ZMax` (`hxx:28`).
    ZMax = 5,
}

/// `NBFACES` / `NBWIRES` (`BRepPrim_GWedge.cxx:33-34`).
pub(super) const NBFACES: usize = 6;
/// `NBEDGES` (`BRepPrim_GWedge.cxx:35`).
pub(super) const NBEDGES: usize = 12;
/// `NBVERTICES` (`BRepPrim_GWedge.cxx:36`).
pub(super) const NBVERTICES: usize = 8;

/// `num[6]` (`BRepPrim_GWedge.cxx:37`) — direction to face index.
const NUM: [usize; NBFACES] = [0, 1, 2, 3, 4, 5];

/// `val[6]` (`BRepPrim_GWedge.cxx:38`) — direction to vertex index contribution.
const VAL: [usize; NBFACES] = [0, 4, 0, 2, 0, 1];

/// `tab[6][6]` (`BRepPrim_GWedge.cxx:39-43`) — direction pair to edge index.
const TAB: [[i32; NBFACES]; NBFACES] = [
    [-1, -1, 0, 1, 8, 9],
    [-1, -1, 2, 3, 10, 11],
    [0, 2, -1, -1, 4, 5],
    [1, 3, -1, -1, 6, 7],
    [8, 10, 4, 6, -1, -1],
    [9, 11, 5, 7, -1, -1],
];

/// `BRepPrim_Wedge_NumDir1(d1)` (`BRepPrim_GWedge.cxx:50-53`) — the face index
/// of a direction.
pub fn num_dir1(d1: Direction) -> usize {
    NUM[d1 as usize]
}

/// `BRepPrim_Wedge_NumDir2(d1, d2)` (`BRepPrim_GWedge.cxx:60-70`) — the edge
/// index of a direction pair. `None` is the `Standard_DomainError` arm for two
/// directions of the same axis.
pub fn num_dir2(d1: Direction, d2: Direction) -> Option<usize> {
    let i1 = num_dir1(d1);
    let i2 = num_dir1(d2);
    if i1 / 2 == i2 / 2 {
        return None;
    }
    let t = TAB[i1][i2];
    if t < 0 {
        None
    } else {
        Some(t as usize)
    }
}

/// `BRepPrim_Wedge_NumDir3(d1, d2, d3)` (`BRepPrim_GWedge.cxx:76-89`) — the
/// vertex index of a direction triple. `None` is the `Standard_DomainError`
/// arm for two directions of the same axis.
pub fn num_dir3(d1: Direction, d2: Direction, d3: Direction) -> Option<usize> {
    let i1 = num_dir1(d1);
    let i2 = num_dir1(d2);
    let i3 = num_dir1(d3);
    if (i1 / 2 == i2 / 2) || (i2 / 2 == i3 / 2) || (i3 / 2 == i1 / 2) {
        return None;
    }
    Some(VAL[i1] + VAL[i2] + VAL[i3])
}

/// `BRepPrim_Wedge_Check` (`BRepPrim_GWedge.cxx:96-126`) — raise
/// `Standard_DomainError` if something was built. Returns true when it would.
pub(super) fn wedge_check(
    v: &[bool; NBVERTICES],
    e: &[bool; NBEDGES],
    w: &[bool; NBFACES],
    f: &[bool; NBFACES],
) -> bool {
    v.iter().any(|&b| b) || e.iter().any(|&b| b) || w.iter().any(|&b| b) || f.iter().any(|&b| b)
}

/// `BRepPrim_Wedge_Init` (`BRepPrim_GWedge.cxx:130-152`) — clear every built
/// flag and the shell flag.
pub(super) struct WedgeInit {
    pub(super) shell_built: bool,
    pub(super) vertices_built: [bool; NBVERTICES],
    pub(super) edges_built: [bool; NBEDGES],
    pub(super) wires_built: [bool; NBFACES],
    pub(super) faces_built: [bool; NBFACES],
}

impl WedgeInit {
    pub(super) fn new() -> Self {
        Self {
            shell_built: false,
            vertices_built: [false; NBVERTICES],
            edges_built: [false; NBEDGES],
            wires_built: [false; NBFACES],
            faces_built: [false; NBFACES],
        }
    }
}
