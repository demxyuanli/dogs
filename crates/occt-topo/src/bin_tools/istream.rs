//! `BinTools_IStream` — position-tracked binary reader.
//! Source: `BinTools_IStream.cxx` / `.hxx` (no `DO_INVERSE`).

use occt_core::gp::{GpPnt, GpTrsf};
use occt_topology::abs::{Orientation, ShapeType};

use super::object_type::ObjectType;

/// Error from binary stream decode.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinStreamError {
    Eof,
    InvalidReference,
    BadShapeType,
    BadOrientation,
    TrsfSetValues,
}

impl std::fmt::Display for BinStreamError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Eof => write!(f, "BinTools_IStream: unexpected EOF"),
            Self::InvalidReference => {
                write!(f, "BinTools_IStream::ReadReference: invalid reference")
            }
            Self::BadShapeType => write!(f, "cannot decode ShapeType from last type"),
            Self::BadOrientation => write!(f, "cannot decode Orientation from last type"),
            Self::TrsfSetValues => write!(f, "gp_Trsf::SetValues failed"),
        }
    }
}

impl std::error::Error for BinStreamError {}

/// Binary input stream over a byte slice.
///
/// `last_type_byte` mirrors OCCT `myLastType` stored as the raw byte (may be a
/// packed shape id beyond named [`ObjectType`] variants).
pub struct BinIStream<'a> {
    data: &'a [u8],
    position: u64,
    last_type_byte: u8,
}

impl<'a> BinIStream<'a> {
    /// `BinTools_IStream` starting at offset 0 of `data`.
    pub fn new(data: &'a [u8]) -> Self {
        Self {
            data,
            position: 0,
            last_type_byte: ObjectType::Unknown as u8,
        }
    }

    pub fn position(&self) -> u64 {
        self.position
    }

    /// Underlying buffer length in bytes.
    pub fn buffer_len(&self) -> u64 {
        self.data.len() as u64
    }

    /// Peek next byte without advancing.
    pub fn peek_byte(&self) -> Result<u8, BinStreamError> {
        let i = self.position as usize;
        if i >= self.data.len() {
            return Err(BinStreamError::Eof);
        }
        Ok(self.data[i])
    }

    /// Raw last type byte (`myLastType`).
    pub fn last_type_byte(&self) -> u8 {
        self.last_type_byte
    }

    /// Named object type when the last byte is one of [`ObjectType`]; else `None`.
    pub fn last_type(&self) -> Option<ObjectType> {
        ObjectType::from_u8(self.last_type_byte)
    }

    pub fn is_ok(&self) -> bool {
        (self.position as usize) <= self.data.len()
    }

    /// `UpdatePosition` — sync after external seeks into the same buffer.
    pub fn update_position(&mut self, pos: u64) {
        self.position = pos;
    }

    /// `ReadType` — consume one byte into `last_type_byte`.
    pub fn read_type(&mut self) -> Result<u8, BinStreamError> {
        let b = self.read_byte()?;
        self.last_type_byte = b;
        Ok(b)
    }

    /// `IsReference`.
    pub fn is_reference(&self) -> bool {
        matches!(
            ObjectType::from_u8(self.last_type_byte),
            Some(
                ObjectType::Reference8
                    | ObjectType::Reference16
                    | ObjectType::Reference32
                    | ObjectType::Reference64
            )
        )
    }

    /// `ReadReference` — absolute target position of the referenced object.
    pub fn read_reference(&mut self) -> Result<u64, BinStreamError> {
        // OCCT: aCurrentPos = tellg() after type already consumed in ReadType.
        let current_pos = self.position;
        let delta = match ObjectType::from_u8(self.last_type_byte) {
            Some(ObjectType::Reference8) => self.read_byte()? as u64,
            Some(ObjectType::Reference16) => {
                let mut buf = [0u8; 2];
                self.read_exact(&mut buf)?;
                u16::from_ne_bytes(buf) as u64
            }
            Some(ObjectType::Reference32) => {
                let mut buf = [0u8; 4];
                self.read_exact(&mut buf)?;
                u32::from_ne_bytes(buf) as u64
            }
            Some(ObjectType::Reference64) => {
                let mut buf = [0u8; 8];
                self.read_exact(&mut buf)?;
                u64::from_ne_bytes(buf)
            }
            _ => 0,
        };
        if delta == 0 {
            return Err(BinStreamError::InvalidReference);
        }
        // return aCurrentPos - aDelta - 1  (type-byte)
        Ok(current_pos - delta - 1)
    }

    /// `GoTo`.
    pub fn go_to(&mut self, the_position: u64) -> Result<(), BinStreamError> {
        if the_position as usize > self.data.len() {
            return Err(BinStreamError::Eof);
        }
        self.position = the_position;
        Ok(())
    }

    /// `ShapeType` from last type byte (`WriteShape` encoding).
    pub fn shape_type(&self) -> Result<ShapeType, BinStreamError> {
        let code = self
            .last_type_byte
            .wrapping_sub(ObjectType::EndShape as u8)
            .wrapping_sub(1);
        match code >> 2 {
            0 => Ok(ShapeType::Compound),
            1 => Ok(ShapeType::CompSolid),
            2 => Ok(ShapeType::Solid),
            3 => Ok(ShapeType::Shell),
            4 => Ok(ShapeType::Face),
            5 => Ok(ShapeType::Wire),
            6 => Ok(ShapeType::Edge),
            7 => Ok(ShapeType::Vertex),
            8 => Ok(ShapeType::Shape),
            _ => Err(BinStreamError::BadShapeType),
        }
    }

    /// `ShapeOrientation` from last type byte.
    pub fn shape_orientation(&self) -> Result<Orientation, BinStreamError> {
        let code = self
            .last_type_byte
            .wrapping_sub(ObjectType::EndShape as u8)
            .wrapping_sub(1);
        match code & 3 {
            0 => Ok(Orientation::Forward),
            1 => Ok(Orientation::Reversed),
            2 => Ok(Orientation::Internal),
            3 => Ok(Orientation::External),
            _ => Err(BinStreamError::BadOrientation),
        }
    }

    pub fn read_byte(&mut self) -> Result<u8, BinStreamError> {
        let i = self.position as usize;
        if i >= self.data.len() {
            return Err(BinStreamError::Eof);
        }
        let b = self.data[i];
        self.position += 1;
        Ok(b)
    }

    pub fn read_bool(&mut self) -> Result<bool, BinStreamError> {
        Ok(self.read_byte()? != 0)
    }

    pub fn read_real(&mut self) -> Result<f64, BinStreamError> {
        let mut buf = [0u8; 8];
        self.read_exact(&mut buf)?;
        Ok(f64::from_ne_bytes(buf))
    }

    pub fn read_integer(&mut self) -> Result<i32, BinStreamError> {
        let mut buf = [0u8; 4];
        self.read_exact(&mut buf)?;
        Ok(i32::from_ne_bytes(buf))
    }

    pub fn read_short_real(&mut self) -> Result<f32, BinStreamError> {
        let mut buf = [0u8; 4];
        self.read_exact(&mut buf)?;
        Ok(f32::from_ne_bytes(buf))
    }

    /// `Standard_ExtCharacter` — native `i16`.
    pub fn read_ext_char(&mut self) -> Result<i16, BinStreamError> {
        let mut buf = [0u8; 2];
        self.read_exact(&mut buf)?;
        Ok(i16::from_ne_bytes(buf))
    }

    pub fn read_pnt(&mut self) -> Result<GpPnt, BinStreamError> {
        let x = self.read_real()?;
        let y = self.read_real()?;
        let z = self.read_real()?;
        Ok(GpPnt::new(x, y, z))
    }

    /// `operator>>(gp_Trsf)`.
    pub fn read_trsf(&mut self) -> Result<GpTrsf, BinStreamError> {
        let a11 = self.read_real()?;
        let a12 = self.read_real()?;
        let a13 = self.read_real()?;
        let a14 = self.read_real()?;
        let a21 = self.read_real()?;
        let a22 = self.read_real()?;
        let a23 = self.read_real()?;
        let a24 = self.read_real()?;
        let a31 = self.read_real()?;
        let a32 = self.read_real()?;
        let a33 = self.read_real()?;
        let a34 = self.read_real()?;
        let mut t = GpTrsf::identity();
        t.set_values(a11, a12, a13, a14, a21, a22, a23, a24, a31, a32, a33, a34)
            .map_err(|_| BinStreamError::TrsfSetValues)?;
        Ok(t)
    }

    /// `ReadBools` — 3 flags from one byte.
    pub fn read_bools3(&mut self) -> Result<(bool, bool, bool), BinStreamError> {
        let b = self.read_byte()?;
        Ok(((b & 1) != 0, (b & 2) != 0, (b & 4) != 0))
    }

    /// `ReadBools` — 7 flags from one byte.
    pub fn read_bools7(
        &mut self,
    ) -> Result<(bool, bool, bool, bool, bool, bool, bool), BinStreamError> {
        let b = self.read_byte()?;
        Ok((
            (b & 1) != 0,
            (b & 2) != 0,
            (b & 4) != 0,
            (b & 8) != 0,
            (b & 16) != 0,
            (b & 32) != 0,
            (b & 64) != 0,
        ))
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> Result<(), BinStreamError> {
        let i = self.position as usize;
        let end = i + buf.len();
        if end > self.data.len() {
            return Err(BinStreamError::Eof);
        }
        buf.copy_from_slice(&self.data[i..end]);
        self.position = end as u64;
        Ok(())
    }
}
