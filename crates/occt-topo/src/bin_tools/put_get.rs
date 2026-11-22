//! `BinTools::Put*` / `Get*` — native-endian scalar codecs.
//! Source: `BinTools.cxx` (no `DO_INVERSE` path).

use std::io::{Read, Write};

/// `BinTools::PutReal` — write `f64` native bytes.
pub fn put_real(w: &mut impl Write, value: f64) -> std::io::Result<()> {
    w.write_all(&value.to_ne_bytes())
}

/// `BinTools::PutShortReal` — write `f32` native bytes.
pub fn put_short_real(w: &mut impl Write, value: f32) -> std::io::Result<()> {
    w.write_all(&value.to_ne_bytes())
}

/// `BinTools::PutInteger` — write `i32` native bytes.
pub fn put_integer(w: &mut impl Write, value: i32) -> std::io::Result<()> {
    w.write_all(&value.to_ne_bytes())
}

/// `BinTools::PutBool` — write one byte 0/1.
pub fn put_bool(w: &mut impl Write, value: bool) -> std::io::Result<()> {
    w.write_all(&[u8::from(value)])
}

/// `BinTools::PutExtChar` — write `i16` native bytes (`Standard_ExtCharacter`).
pub fn put_ext_char(w: &mut impl Write, value: i16) -> std::io::Result<()> {
    w.write_all(&value.to_ne_bytes())
}

/// `BinTools::GetReal`.
pub fn get_real(r: &mut impl Read) -> std::io::Result<f64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(f64::from_ne_bytes(buf))
}

/// `BinTools::GetShortReal`.
pub fn get_short_real(r: &mut impl Read) -> std::io::Result<f32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(f32::from_ne_bytes(buf))
}

/// `BinTools::GetInteger`.
pub fn get_integer(r: &mut impl Read) -> std::io::Result<i32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(i32::from_ne_bytes(buf))
}

/// `BinTools::GetBool`.
pub fn get_bool(r: &mut impl Read) -> std::io::Result<bool> {
    let mut buf = [0u8; 1];
    r.read_exact(&mut buf)?;
    Ok(buf[0] != 0)
}

/// `BinTools::GetExtChar`.
pub fn get_ext_char(r: &mut impl Read) -> std::io::Result<i16> {
    let mut buf = [0u8; 2];
    r.read_exact(&mut buf)?;
    Ok(i16::from_ne_bytes(buf))
}
