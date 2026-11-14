//! OCCT `opencascade::MurmurHash` / `hash` / `hashBytes`
//! (`Standard_HashUtils.hxx:26-105`, `.lxx:75-100`).

/// Default 64-bit Murmur seed (`Standard_HashUtils.hxx:38`).
const MURMUR_SEED_64: u64 = 0xA329F1D3A586;

#[inline]
fn shift_mix(v: u64) -> u64 {
    // `MurmurHashUtils::shift_mix` (`Standard_HashUtils.lxx:22-25`).
    v ^ (v >> 47)
}

/// `MurmurHash::MurmurHash64A` (`Standard_HashUtils.lxx:75-100`).
pub fn murmur_hash64a(key: &[u8], seed: u64) -> u64 {
    const MUL: u64 = ((0xc6a4a793_u64) << 32) + 0x5bd1e995_u64;
    let len = key.len() as u64;
    let len_aligned = len & !0x7;
    let mut hash = seed ^ (len * MUL);
    let mut i = 0_usize;
    while (i as u64) < len_aligned {
        let mut data = u64::from_ne_bytes([
            key[i],
            key[i + 1],
            key[i + 2],
            key[i + 3],
            key[i + 4],
            key[i + 5],
            key[i + 6],
            key[i + 7],
        ]);
        data = shift_mix(data.wrapping_mul(MUL)).wrapping_mul(MUL);
        hash ^= data;
        hash = hash.wrapping_mul(MUL);
        i += 8;
    }
    let rem = (len & 0x7) as usize;
    if rem != 0 {
        let end = len_aligned as usize;
        let mut data = 0_u64;
        // `load_bytes` fall-through (`lxx:34-59`), little-endian byte order.
        for k in (0..rem).rev() {
            data |= (key[end + k] as u64) << (8 * k);
        }
        hash ^= data;
        hash = hash.wrapping_mul(MUL);
    }
    hash = shift_mix(hash).wrapping_mul(MUL);
    shift_mix(hash)
}

/// `opencascade::hash(int64_t)`.
#[inline]
pub fn occt_hash_i64(v: i64) -> u64 {
    murmur_hash64a(&v.to_ne_bytes(), MURMUR_SEED_64)
}

/// `opencascade::hash(int)`.
#[inline]
pub fn occt_hash_i32(v: i32) -> u64 {
    murmur_hash64a(&v.to_ne_bytes(), MURMUR_SEED_64)
}

/// `opencascade::hashBytes(aHashes, sizeof(aHashes))` (`hxx:101-105`).
#[inline]
pub fn occt_hash_words(words: &[u64]) -> u64 {
    let mut bytes = Vec::with_capacity(words.len() * 8);
    for w in words {
        bytes.extend_from_slice(&w.to_ne_bytes());
    }
    murmur_hash64a(&bytes, MURMUR_SEED_64)
}

/// Quantize a scalar for hashing (`1.0 / HashTolerance` then `round`).
#[inline]
pub fn quantized_hash(value: f64, hash_tolerance: f64) -> u64 {
    let factor = 1.0 / hash_tolerance;
    occt_hash_i64((value * factor).round() as i64)
}
