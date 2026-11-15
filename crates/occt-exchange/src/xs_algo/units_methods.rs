//! `UnitsMethods` cascade length unit (`UnitsMethods.cxx:24-75`).

use std::sync::atomic::{AtomicU64, Ordering};

use crate::if_select::interface::Static;

/// Cascade length in millimetres (`UnitsMethods_CascadeLengthUnit`).
static CASCADE_MM: AtomicU64 = AtomicU64::new(1.0f64.to_bits());

/// `UnitsMethods::GetCasCadeLengthUnit` (millimetre base).
pub fn get_cascade_length_unit() -> f64 {
    f64::from_bits(CASCADE_MM.load(Ordering::Relaxed))
}

/// `UnitsMethods::SetCasCadeLengthUnit(theUnit)` with length-factor enum.
pub fn set_cascade_length_unit(unit_code: i32) {
    let factor = length_factor_value(unit_code);
    CASCADE_MM.store(factor.to_bits(), Ordering::Relaxed);
}

/// `UnitsMethods::GetLengthFactorValue` (`cxx:48-75`).
fn length_factor_value(the_unit: i32) -> f64 {
    match the_unit {
        1 => 25.4,
        2 => 1.0,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1_000_000.0,
        8 => 0.0254,
        9 => 0.001,
        10 => 10.0,
        11 => 0.000_025_4,
        _ => 1.0,
    }
}

/// Map `xstep.cascade.unit` text / ival to UnitsMethods unit code.
pub(crate) fn cascade_unit_code_from_static() -> i32 {
    let c = Static::cval("xstep.cascade.unit").to_ascii_uppercase();
    match c.as_str() {
        "INCH" | "IN" => 1,
        "MM" | "MILLIMETER" | "MILLIMETRE" => 2,
        "FT" | "FOOT" => 4,
        "MI" | "MILE" => 5,
        "M" | "METER" | "METRE" => 6,
        "KM" | "KILOMETER" | "KILOMETRE" => 7,
        "MIL" => 8,
        "UM" | "MICRON" => 9,
        "CM" | "CENTIMETER" | "CENTIMETRE" => 10,
        "UIN" | "MICROINCH" => 11,
        _ => {
            let i = Static::ival("xstep.cascade.unit");
            if i != 0 {
                i
            } else {
                2
            }
        }
    }
}
