//! `BinTools_OStream` — position-tracked binary writer.
//! Source: `BinTools_OStream.cxx` / `.hxx` (no `DO_INVERSE`).

use occt_core::gp::{GpDir, GpDir2d, GpPnt, GpPnt2d, GpTrsf};
use occt_topology::abs::{Orientation, ShapeType};

use super::object_type::ObjectType;
use super::put_get::{put_bool, put_ext_char, put_integer, put_real, put_short_real};

/// Binary output stream wrapping an in-memory buffer (or any `Write` via Vec).
pub struct BinOStream {
    buf: Vec<u8>,
    /// Absolute byte offset from buffer start (`myPosition` when stream starts at 0).
    position: u64,
}

impl BinOStream {
    /// `BinTools_OStream(Standard_OStream&)` with empty buffer at position 0.
    pub fn new() -> Self {
        Self {
            buf: Vec::new(),
            position: 0,
        }
    }

    /// Wrap an existing buffer; `position` continues from `buf.len()`.
    pub fn from_vec(buf: Vec<u8>) -> Self {
        let position = buf.len() as u64;
        Self { buf, position }
    }

    pub fn position(&self) -> u64 {
        self.position
    }

    pub fn as_slice(&self) -> &[u8] {
        &self.buf
    }

    pub fn into_vec(self) -> Vec<u8> {
        self.buf
    }

    pub fn buffer_mut(&mut self) -> &mut Vec<u8> {
        &mut self.buf
    }

    /// `WriteReference` — write relative back-reference to `the_position`.
    pub fn write_reference(&mut self, the_position: u64) {
        let delta = self.position.wrapping_sub(the_position);
        if delta <= 0xFF {
            self.write_object_type(ObjectType::Reference8);
            self.write_byte(delta as u8);
        } else if delta <= 0xFFFF {
            self.write_object_type(ObjectType::Reference16);
            let d16 = delta as u16;
            self.buf.extend_from_slice(&d16.to_ne_bytes());
            self.position += 2;
        } else if delta <= 0xFFFF_FFFF {
            self.write_object_type(ObjectType::Reference32);
            let d32 = delta as u32;
            self.buf.extend_from_slice(&d32.to_ne_bytes());
            self.position += 4;
        } else {
            self.write_object_type(ObjectType::Reference64);
            self.buf.extend_from_slice(&delta.to_ne_bytes());
            self.position += 8;
        }
    }

    /// `WriteShape` — pack shape type + orientation into one byte after EndShape.
    pub fn write_shape(&mut self, shape_type: ShapeType, orientation: Orientation) {
        let t = shape_type as u8;
        let o = orientation as u8;
        let encoded = (ObjectType::EndShape as u8) + 1 + (t << 2) + o;
        self.write_byte(encoded);
    }

    pub fn write_object_type(&mut self, ty: ObjectType) {
        self.write_byte(ty as u8);
    }

    pub fn write_byte(&mut self, value: u8) {
        self.buf.push(value);
        self.position += 1;
    }

    pub fn write_real(&mut self, value: f64) {
        put_real(&mut self.buf, value).expect("Vec Write");
        self.position += 8;
    }

    pub fn write_bool(&mut self, value: bool) {
        put_bool(&mut self.buf, value).expect("Vec Write");
        self.position += 1;
    }

    pub fn write_integer(&mut self, value: i32) {
        put_integer(&mut self.buf, value).expect("Vec Write");
        self.position += 4;
    }

    pub fn write_ext_char(&mut self, value: i16) {
        put_ext_char(&mut self.buf, value).expect("Vec Write");
        self.position += 2;
    }

    pub fn write_short_real(&mut self, value: f32) {
        put_short_real(&mut self.buf, value).expect("Vec Write");
        self.position += 4;
    }

    pub fn write_pnt(&mut self, p: &GpPnt) {
        self.write_real(p.x());
        self.write_real(p.y());
        self.write_real(p.z());
    }

    pub fn write_dir(&mut self, d: &GpDir) {
        self.write_real(d.x());
        self.write_real(d.y());
        self.write_real(d.z());
    }

    pub fn write_pnt2d(&mut self, p: &GpPnt2d) {
        self.write_real(p.x());
        self.write_real(p.y());
    }

    pub fn write_dir2d(&mut self, d: &GpDir2d) {
        self.write_real(d.x());
        self.write_real(d.y());
    }

    /// `operator<<(gp_Trsf)` — 12 reals, row-major with translation last in each row.
    /// Uses `x/y/z` for translation (`GpXyz::coord` is 0-based in this port).
    pub fn write_trsf(&mut self, t: &GpTrsf) {
        let m = t.vectorial_part();
        let v = t.translation_part();
        let tr = [v.x(), v.y(), v.z()];
        for row in 1..=3 {
            self.write_real(m.value(row, 1));
            self.write_real(m.value(row, 2));
            self.write_real(m.value(row, 3));
            self.write_real(tr[row - 1]);
        }
    }

    /// `operator<<(Poly_Triangle)` — three 1-based node indices as `i32`.
    pub fn write_triangle(&mut self, n1: i32, n2: i32, n3: i32) {
        self.write_integer(n1);
        self.write_integer(n2);
        self.write_integer(n3);
    }

    /// `operator<<(gp_Vec3f)`.
    pub fn write_vec3f(&mut self, x: f32, y: f32, z: f32) {
        self.write_short_real(x);
        self.write_short_real(y);
        self.write_short_real(z);
    }

    /// `PutBools` — pack 3 booleans into one byte.
    pub fn put_bools3(&mut self, b1: bool, b2: bool, b3: bool) {
        let mut v = 0u8;
        if b1 {
            v |= 1;
        }
        if b2 {
            v |= 2;
        }
        if b3 {
            v |= 4;
        }
        self.write_byte(v);
    }

    /// `PutBools` — pack 7 booleans into one byte.
    pub fn put_bools7(
        &mut self,
        b1: bool,
        b2: bool,
        b3: bool,
        b4: bool,
        b5: bool,
        b6: bool,
        b7: bool,
    ) {
        let mut v = 0u8;
        if b1 {
            v |= 1;
        }
        if b2 {
            v |= 2;
        }
        if b3 {
            v |= 4;
        }
        if b4 {
            v |= 8;
        }
        if b5 {
            v |= 16;
        }
        if b6 {
            v |= 32;
        }
        if b7 {
            v |= 64;
        }
        self.write_byte(v);
    }
}

impl Default for BinOStream {
    fn default() -> Self {
        Self::new()
    }
}
