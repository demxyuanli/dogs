//! Shared ASCII section headers used inside binary `.brep` streams
//! (`Locations`, `Curves`, `TShapes`, …). Source: BinTools_*::Write/Read (OCCT 8.0.1).

use super::istream::{BinIStream, BinStreamError};

/// Skip ASCII whitespace the way C++ `operator>>` does (`isspace`, including LF).
/// Needed after sections such as `Triangulations 0\n` before `\nTShapes N\n`.
pub fn skip_spaces(is: &mut BinIStream<'_>) -> Result<(), BinStreamError> {
    while is.position() < is_data_len(is) {
        let b = peek_byte(is)?;
        if b == b' ' || b == b'\t' || b == b'\r' || b == b'\n' {
            let _ = is.read_byte()?;
            continue;
        }
        break;
    }
    Ok(())
}

/// `IS >> word` — non-whitespace token.
pub fn read_word(is: &mut BinIStream<'_>) -> Result<String, BinStreamError> {
    skip_spaces(is)?;
    let mut bytes = Vec::new();
    while is.position() < is_data_len(is) {
        let b = peek_byte(is)?;
        if b == b' ' || b == b'\t' || b == b'\n' || b == b'\r' {
            break;
        }
        bytes.push(is.read_byte()?);
    }
    if bytes.is_empty() {
        return Err(BinStreamError::Eof);
    }
    String::from_utf8(bytes).map_err(|_| BinStreamError::Eof)
}

/// `IS >> int` then typically `IS.get()` for LF.
pub fn read_i32_ascii(is: &mut BinIStream<'_>) -> Result<i32, BinStreamError> {
    skip_spaces(is)?;
    let mut bytes = Vec::new();
    while is.position() < is_data_len(is) {
        let b = peek_byte(is)?;
        if b == b'-' || b.is_ascii_digit() {
            bytes.push(is.read_byte()?);
            continue;
        }
        break;
    }
    if bytes.is_empty() {
        return Err(BinStreamError::Eof);
    }
    let s = std::str::from_utf8(&bytes).map_err(|_| BinStreamError::Eof)?;
    s.parse().map_err(|_| BinStreamError::Eof)
}

/// Consume one byte after an ASCII count (the LF from `"Name N\n"`).
pub fn consume_one(is: &mut BinIStream<'_>) -> Result<(), BinStreamError> {
    let _ = is.read_byte()?;
    Ok(())
}

/// Read `"Name N\n"` section header; returns `N`.
pub fn read_named_count(is: &mut BinIStream<'_>, expected: &str) -> Result<i32, BinStreamError> {
    let word = read_word(is)?;
    if word != expected {
        return Err(BinStreamError::Eof);
    }
    let n = read_i32_ascii(is)?;
    consume_one(is)?;
    Ok(n)
}

fn is_data_len(is: &BinIStream<'_>) -> u64 {
    // BinIStream does not expose len; peek via read attempt is awkward —
    // store via position check against a helper. Use try_peek through position.
    // We encode len by reading until Eof on peek.
    is.buffer_len()
}

fn peek_byte(is: &BinIStream<'_>) -> Result<u8, BinStreamError> {
    is.peek_byte()
}
