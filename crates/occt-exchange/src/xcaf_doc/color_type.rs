//! `XCAFDoc_ColorType` (`XCAFDoc_ColorType.hxx:29-34`).

/// Color assignment role on a shape label.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ColorType {
    /// Default color for surfaces and curves (`XCAFDoc_ColorGen`).
    Gen,
    /// Surface color override (`XCAFDoc_ColorSurf`).
    Surf,
    /// Curve color override (`XCAFDoc_ColorCurv`).
    Curv,
}

impl ColorType {
    /// Index used for the three TreeNode slots on a label.
    pub fn index(self) -> usize {
        match self {
            ColorType::Gen => 0,
            ColorType::Surf => 1,
            ColorType::Curv => 2,
        }
    }

    pub fn all() -> [ColorType; 3] {
        [ColorType::Gen, ColorType::Surf, ColorType::Curv]
    }
}
