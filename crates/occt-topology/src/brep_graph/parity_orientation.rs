//! `BRepGraphInc::ParityOrientation` — forward/reversed storage bit.
//!
//! Source: `BRepGraphInc_ParityOrientation.hxx`.

use crate::abs::Orientation;

/// `BRepGraphInc::ParityOrientation` (`hxx:27-60`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ParityOrientation {
    /// `false` = Forward, `true` = Reversed (`hxx:30`).
    pub is_reversed: bool,
}

impl ParityOrientation {
    pub fn forward() -> Self {
        Self { is_reversed: false }
    }

    pub fn reversed() -> Self {
        Self { is_reversed: true }
    }

    /// From a core Forward/Reversed orientation (`hxx:36-39`).
    pub fn from_orientation(ori: Orientation) -> Self {
        assert!(
            matches!(ori, Orientation::Forward | Orientation::Reversed),
            "BRepGraphInc::ParityOrientation stores only FORWARD/REVERSED"
        );
        Self {
            is_reversed: ori == Orientation::Reversed,
        }
    }

    pub fn to_orientation(self) -> Orientation {
        if self.is_reversed {
            Orientation::Reversed
        } else {
            Orientation::Forward
        }
    }
}

impl From<Orientation> for ParityOrientation {
    fn from(ori: Orientation) -> Self {
        Self::from_orientation(ori)
    }
}

impl From<ParityOrientation> for Orientation {
    fn from(p: ParityOrientation) -> Self {
        p.to_orientation()
    }
}
