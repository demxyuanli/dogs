//! `BinTools_ObjectType` — tagged values written ahead of referenced objects.
//! Source: `BinTools_ObjectType.hxx`.

/// Discriminant written as a single byte before typed objects.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ObjectType {
    Unknown = 0,
    Reference8 = 1,
    Reference16 = 2,
    Reference32 = 3,
    Reference64 = 4,
    Location = 5,
    SimpleLocation = 6,
    EmptyLocation = 7,
    LocationEnd = 8,
    Curve = 9,
    EmptyCurve = 10,
    Curve2d = 11,
    EmptyCurve2d = 12,
    Surface = 13,
    EmptySurface = 14,
    Polygon3d = 15,
    EmptyPolygon3d = 16,
    PolygonOnTriangulation = 17,
    EmptyPolygonOnTriangulation = 18,
    Triangulation = 19,
    EmptyTriangulation = 20,
    EmptyShape = 21,
    EndShape = 22,
}

impl ObjectType {
    pub fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Unknown),
            1 => Some(Self::Reference8),
            2 => Some(Self::Reference16),
            3 => Some(Self::Reference32),
            4 => Some(Self::Reference64),
            5 => Some(Self::Location),
            6 => Some(Self::SimpleLocation),
            7 => Some(Self::EmptyLocation),
            8 => Some(Self::LocationEnd),
            9 => Some(Self::Curve),
            10 => Some(Self::EmptyCurve),
            11 => Some(Self::Curve2d),
            12 => Some(Self::EmptyCurve2d),
            13 => Some(Self::Surface),
            14 => Some(Self::EmptySurface),
            15 => Some(Self::Polygon3d),
            16 => Some(Self::EmptyPolygon3d),
            17 => Some(Self::PolygonOnTriangulation),
            18 => Some(Self::EmptyPolygonOnTriangulation),
            19 => Some(Self::Triangulation),
            20 => Some(Self::EmptyTriangulation),
            21 => Some(Self::EmptyShape),
            22 => Some(Self::EndShape),
            _ => None,
        }
    }
}
