//! `StepToTopoDS::Decode*` message tables (`StepToTopoDS.cxx:20-178`).
//!
//! Error enums match the `StepToTopoDS_*Error.hxx` headers; decode strings match
//! the `Decode*` switch bodies in `StepToTopoDS.cxx`.
//!
//! `DecodeMakeEdgeError` (`TranslateEdge.cxx:68-117`) is the local MakeEdge
//! fail/warn table wired through the translate_edge path.

use occt_topo::brep_lib_make_edge::MakeEdgeError;

use super::BuilderError;

/// `StepToTopoDS_TranslateShellError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateShellError {
    TranslateShellDone,
    TranslateShellOther,
}

/// `StepToTopoDS_TranslateFaceError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateFaceError {
    TranslateFaceDone,
    TranslateFaceOther,
}

/// `StepToTopoDS_TranslateEdgeError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateEdgeError {
    TranslateEdgeDone,
    TranslateEdgeOther,
}

/// `StepToTopoDS_TranslateVertexError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateVertexError {
    TranslateVertexDone,
    TranslateVertexOther,
}

/// `StepToTopoDS_TranslateVertexLoopError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateVertexLoopError {
    TranslateVertexLoopDone,
    TranslateVertexLoopOther,
}

/// `StepToTopoDS_TranslatePolyLoopError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslatePolyLoopError {
    TranslatePolyLoopDone,
    TranslatePolyLoopOther,
}

/// `StepToTopoDS_TranslateEdgeLoopError` (header only; no Decode* in cxx).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateEdgeLoopError {
    TranslateEdgeLoopDone,
    TranslateEdgeLoopOther,
}

/// `StepToTopoDS_TranslateSolidError` (header only; no Decode* in cxx).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranslateSolidError {
    TranslateSolidDone,
    TranslateSolidOther,
}

/// `StepToTopoDS_GeometricToolError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeometricToolError {
    GeometricToolDone,
    GeometricToolIsDegenerated,
    GeometricToolHasNoPCurve,
    GeometricToolWrong3dParameters,
    GeometricToolNoProjectiOnCurve,
    GeometricToolOther,
}

/// `StepToTopoDS::DecodeBuilderError` (`cxx:20-36`).
///
/// Local extension [`BuilderError::NoFaceMapped`] maps to `"Builder Other"`.
pub fn decode_builder_error(error: BuilderError) -> &'static str {
    match error {
        BuilderError::BuilderDone => "Builder Done",
        BuilderError::BuilderOther | BuilderError::NoFaceMapped => "Builder Other",
    }
}

/// `StepToTopoDS::DecodeShellError` (`cxx:38-54`).
pub fn decode_shell_error(error: TranslateShellError) -> &'static str {
    match error {
        TranslateShellError::TranslateShellDone => "Translate Shell Done",
        TranslateShellError::TranslateShellOther => "Translate Shell Other",
    }
}

/// `StepToTopoDS::DecodeFaceError` (`cxx:56-72`).
pub fn decode_face_error(error: TranslateFaceError) -> &'static str {
    match error {
        TranslateFaceError::TranslateFaceDone => "Translate Face Done",
        TranslateFaceError::TranslateFaceOther => "Translate Face Other",
    }
}

/// `StepToTopoDS::DecodeEdgeError` (`cxx:74-90`).
pub fn decode_edge_error(error: TranslateEdgeError) -> &'static str {
    match error {
        TranslateEdgeError::TranslateEdgeDone => "Translate Edge Done",
        TranslateEdgeError::TranslateEdgeOther => "Translate Edge Other",
    }
}

/// `StepToTopoDS::DecodeVertexError` (`cxx:92-108`).
pub fn decode_vertex_error(error: TranslateVertexError) -> &'static str {
    match error {
        TranslateVertexError::TranslateVertexDone => "Translate Vertex Done",
        TranslateVertexError::TranslateVertexOther => "Translate Vertex Other",
    }
}

/// `StepToTopoDS::DecodeVertexLoopError` (`cxx:110-126`).
pub fn decode_vertex_loop_error(error: TranslateVertexLoopError) -> &'static str {
    match error {
        TranslateVertexLoopError::TranslateVertexLoopDone => "Translate VertexLoop Done",
        TranslateVertexLoopError::TranslateVertexLoopOther => "Translate VertexLoop Other",
    }
}

/// `StepToTopoDS::DecodePolyLoopError` (`cxx:128-144`).
pub fn decode_poly_loop_error(error: TranslatePolyLoopError) -> &'static str {
    match error {
        TranslatePolyLoopError::TranslatePolyLoopDone => "Translate PolyLoop Done",
        TranslatePolyLoopError::TranslatePolyLoopOther => "Translate PolyLoop Other",
    }
}

/// `StepToTopoDS::DecodeGeometricToolError` (`cxx:146-178`).
pub fn decode_geometric_tool_error(error: GeometricToolError) -> &'static str {
    match error {
        GeometricToolError::GeometricToolDone => " Geometric Tool is done",
        GeometricToolError::GeometricToolIsDegenerated => " an Edge is degenerated",
        GeometricToolError::GeometricToolHasNoPCurve => {
            " SurfaceCurve does not contain a PCurve lying on the BasisSurface"
        }
        GeometricToolError::GeometricToolWrong3dParameters => {
            " the update of 3D-Parameters failed"
        }
        GeometricToolError::GeometricToolNoProjectiOnCurve => {
            " the projection of a VertexPoint on the curve3d failed"
        }
        GeometricToolError::GeometricToolOther => " GeometricTool failed",
    }
}

/// Outcome of `DecodeMakeEdgeError` (`TranslateEdge.cxx:87-117`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DecodeMakeEdgeAction {
    /// `BRepLib_EdgeDone`: no message.
    None,
    /// `TP->AddFail(orig, ...)`.
    Fail(&'static str),
    /// `TP->AddWarning(orig, ...)` after a successful `AdjustCurve`.
    Warn(&'static str),
}

/// `DecodeMakeEdgeError` (`TranslateEdge.cxx:87-117`) without the
/// `OCCT_DEBUG` dump. `adjusted` is the `AdjustCurve` result for
/// `DifferentsPointAndParameter` (`cxx:104-112`); ignored for other codes.
pub fn decode_make_edge_error(error: MakeEdgeError, adjusted: bool) -> DecodeMakeEdgeAction {
    match error {
        MakeEdgeError::EdgeDone => DecodeMakeEdgeAction::None,
        MakeEdgeError::PointProjectionFailed => {
            DecodeMakeEdgeAction::Fail(" Point Projection failed")
        }
        MakeEdgeError::ParameterOutOfRange => {
            DecodeMakeEdgeAction::Fail(" Parameter Out Of Range")
        }
        MakeEdgeError::DifferentPointsOnClosedCurve => {
            DecodeMakeEdgeAction::Fail(" Different Points on Closed Curve")
        }
        MakeEdgeError::PointWithInfiniteParameter => {
            DecodeMakeEdgeAction::Fail(" Point with infinite Parameter")
        }
        MakeEdgeError::DifferentsPointAndParameter => {
            if adjusted {
                DecodeMakeEdgeAction::Warn("Different Points and Parameters, adjusted")
            } else {
                DecodeMakeEdgeAction::Fail(" Different Points and Parameters")
            }
        }
        MakeEdgeError::LineThroughIdenticPoints => {
            DecodeMakeEdgeAction::Fail(" Line through identic Points")
        }
    }
}
