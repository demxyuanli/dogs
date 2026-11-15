//! `IGESCAFControl::DecodeColor` / `EncodeColor` (`IGESCAFControl.cxx`).

use occt_core::quantity::Color;

/// `IGESCAFControl::DecodeColor` (`cxx:20-42`).
pub fn decode_color(rank: i32) -> Color {
    match rank {
        1 => Color::BLACK,
        2 => Color::RED,
        3 => Color::GREEN,
        4 => Color::BLUE,
        5 => Color::YELLOW,
        6 => Color::MAGENTA,
        7 => Color::CYAN,
        _ => Color::WHITE,
    }
}

/// `IGESCAFControl::EncodeColor` (`cxx:46-`).
pub fn encode_color(col: &Color) -> i32 {
    let eps = 1.0e-6_f32;
    let mut code = 0i32;
    if (col.r - 1.0).abs() <= eps {
        code |= 0x001;
    } else if col.r.abs() > eps {
        return 0;
    }
    if (col.g - 1.0).abs() <= eps {
        code |= 0x010;
    } else if col.g.abs() > eps {
        return 0;
    }
    if (col.b - 1.0).abs() <= eps {
        code |= 0x100;
    } else if col.b.abs() > eps {
        return 0;
    }
    match code {
        0x000 => 1,
        0x001 => 2,
        0x010 => 3,
        0x100 => 4,
        0x011 => 5,
        0x101 => 6,
        0x110 => 7,
        _ => 8,
    }
}
