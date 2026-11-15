//! TopoDSToStep error enums (`TopoDSToStep_*Error.hxx`).

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BuilderError {
    BuilderDone,
    NoFaceMapped,
    BuilderOther,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MakeFaceError {
    FaceDone,
    FaceOther,
    InfiniteFace,
    NonManifoldFace,
    NoWireMapped,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MakeWireError {
    WireDone,
    WireOther,
    NonManifoldWire,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MakeEdgeError {
    EdgeDone,
    EdgeOther,
    NonManifoldEdge,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MakeVertexError {
    VertexDone,
    VertexOther,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FacetedToolError {
    FacetedDone,
    SurfaceNotPlane,
    CurveNotLine,
}

pub fn decode_builder_error(e: BuilderError) -> &'static str {
    match e {
        BuilderError::BuilderDone => "Builder Done",
        BuilderError::NoFaceMapped => "None of the Shell Faces has been mapped",
        BuilderError::BuilderOther => "Other Error in Builder",
    }
}

pub fn decode_face_error(e: MakeFaceError) -> &'static str {
    match e {
        MakeFaceError::FaceDone => "Face Done",
        MakeFaceError::FaceOther => "Other Error in Make STEP face",
        MakeFaceError::InfiniteFace => "The Face has no Outer Wire",
        MakeFaceError::NonManifoldFace => "The Face is Internal or External",
        MakeFaceError::NoWireMapped => "None of the Face Wires has been mapped",
    }
}

pub fn decode_wire_error(e: MakeWireError) -> &'static str {
    match e {
        MakeWireError::WireDone => "Wire Done",
        MakeWireError::WireOther => "Other Error in Make STEP wire",
        MakeWireError::NonManifoldWire => "The Wire is Internal or External",
    }
}

pub fn decode_edge_error(e: MakeEdgeError) -> &'static str {
    match e {
        MakeEdgeError::EdgeDone => "Edge Done",
        MakeEdgeError::EdgeOther => "Other Error in Make STEP Edge",
        MakeEdgeError::NonManifoldEdge => "The Edge is Internal or External",
    }
}

pub fn decode_vertex_error(e: MakeVertexError) -> &'static str {
    match e {
        MakeVertexError::VertexDone => "Vertex Done",
        MakeVertexError::VertexOther => "Other Error in Make STEP Vertex",
    }
}
