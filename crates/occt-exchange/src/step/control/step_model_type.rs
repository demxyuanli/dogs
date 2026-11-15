//! `STEPControl_StepModelType` (`STEPControl_StepModelType.hxx`).

/// Write mode selecting TopoDSToStep maker family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StepModelType {
    #[default]
    AsIs,
    ManifoldSolidBrep,
    BrepWithVoids,
    FacetedBrep,
    FacetedBrepAndBrepWithVoids,
    ShellBasedSurfaceModel,
    GeometricCurveSet,
    /// Not implemented in OCCT ActorWrite (`Hybrid` -> ModeTrans 0).
    Hybrid,
}

impl StepModelType {
    /// Map from `Transfer_ActorOfFinderProcess::ModeTrans` (`ActorWrite.cxx:443-465`).
    pub fn from_mode_trans(mode: i32) -> Self {
        match mode {
            0 => Self::AsIs,
            1 => Self::FacetedBrep,
            2 => Self::ShellBasedSurfaceModel,
            3 => Self::ManifoldSolidBrep,
            4 => Self::GeometricCurveSet,
            5 => Self::BrepWithVoids,
            6 => Self::FacetedBrepAndBrepWithVoids,
            _ => Self::AsIs,
        }
    }

    /// Inverse of [`Self::from_mode_trans`] (`ActorWrite.cxx:408-439`).
    pub fn to_mode_trans(self) -> i32 {
        match self {
            Self::AsIs | Self::Hybrid => 0,
            Self::FacetedBrep => 1,
            Self::ShellBasedSurfaceModel => 2,
            Self::ManifoldSolidBrep => 3,
            Self::GeometricCurveSet => 4,
            Self::BrepWithVoids => 5,
            Self::FacetedBrepAndBrepWithVoids => 6,
        }
    }
}
