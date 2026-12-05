//! Dimension tolerance class <-> `LIMITS_AND_FITS` letters
//! (`STEPCAFControl_GDTProperty.cxx:448-674` read, `:1076-1196` write).

use super::enums::{DimensionFormVariance, DimensionGrade};

/// `STEPCAFControl_GDTProperty::GetDimClassOfTolerance` (`cxx:448-674`).
///
/// The two-pass compare mirrors OCCT exactly: pass 0 matches case
/// insensitively, pass 1 (case sensitive, uppercase forms) decides the hole
/// flag. A form that matches nothing in the case-sensitive pass yields
/// `theHolle = true` (`cxx:665-668`).
pub fn get_dim_class_of_tolerance(form_variance: &str, grade: &str) -> (bool, i32, i32) {
    let mut form = DimensionFormVariance::None;
    let mut is_hole = false;
    for pass in 0..=1i32 {
        let case_sensitive = pass == 1;
        let mut found = false;
        // Candidate order follows `cxx:464-664` literally, including the
        // repeated `"b"` probe after `"y"`.
        const CANDIDATES: &[(&str, DimensionFormVariance)] = &[
            ("a", DimensionFormVariance::A),
            ("b", DimensionFormVariance::B),
            ("c", DimensionFormVariance::C),
            ("cd", DimensionFormVariance::Cd),
            ("d", DimensionFormVariance::D),
            ("e", DimensionFormVariance::E),
            ("ef", DimensionFormVariance::Ef),
            ("f", DimensionFormVariance::F),
            ("fg", DimensionFormVariance::Fg),
            ("g", DimensionFormVariance::G),
            ("h", DimensionFormVariance::H),
            ("js", DimensionFormVariance::Js),
            ("k", DimensionFormVariance::K),
            ("m", DimensionFormVariance::M),
            ("n", DimensionFormVariance::N),
            ("p", DimensionFormVariance::P),
            ("r", DimensionFormVariance::R),
            ("s", DimensionFormVariance::S),
            ("t", DimensionFormVariance::T),
            ("u", DimensionFormVariance::U),
            ("v", DimensionFormVariance::V),
            ("x", DimensionFormVariance::X),
            ("y", DimensionFormVariance::Y),
            ("b", DimensionFormVariance::B),
            ("z", DimensionFormVariance::Z),
            ("za", DimensionFormVariance::Za),
            ("zb", DimensionFormVariance::Zb),
            ("zc", DimensionFormVariance::Zc),
        ];
        for (text, value) in CANDIDATES {
            if is_same_string(form_variance, text, case_sensitive) {
                form = *value;
                found = true;
                break;
            }
        }
        if pass == 1 && !found {
            is_hole = true;
        }
    }

    // `cxx:670-674`: grade defaults to IT01; integer grades map to
    // `(value + 1)` in the enum, where IT01 is index 0.
    let mut grade_code = DimensionGrade::IT01 as i32;
    let trimmed = grade.trim();
    if !trimmed.is_empty() && trimmed != "01" && trimmed.chars().all(|c| c.is_ascii_digit()) {
        if let Ok(value) = trimmed.parse::<i32>() {
            grade_code = value + 1;
        }
    }
    (is_hole, form as i32, grade_code)
}

/// `TCollection_HAsciiString::IsSameString` (case sensitive when
/// `case_sensitive`, otherwise `TCollection_AsciiString::IsEqual`).
fn is_same_string(actual: &str, expected: &str, case_sensitive: bool) -> bool {
    if case_sensitive {
        actual == expected
    } else {
        actual.eq_ignore_ascii_case(expected)
    }
}

/// `STEPCAFControl_GDTProperty::GetLimitsAndFits` (`cxx:1076-1196`):
/// `(form_variance, zone, grade)` attribute strings.
pub fn get_limits_and_fits(is_hole: bool, form: i32, grade: i32) -> (String, &'static str, String) {
    // `cxx:1084-1093`.
    let grade_str = if grade == DimensionGrade::IT01 as i32 {
        "01".to_string()
    } else {
        // `(int)theGrade + 1`, cast back through the HAsciiString(int) ctor.
        format!("{}", grade + 1)
    };

    let form_code = form_variance_from_code(form);
    let mut form_str = form_variance_name(form_code).to_string();
    let zone = if is_hole { "hole" } else { "shaft" };
    if !is_hole {
        // `cxx:1189-1191`: shafts lowercase the form letter.
        form_str = form_str.to_ascii_lowercase();
    }
    (form_str, zone, grade_str)
}

/// `XCAFDimTolObjects_DimensionFormVariance` switch of `GetLimitsAndFits`
/// (`cxx:1095-1182`).
pub fn form_variance_name(form: DimensionFormVariance) -> &'static str {
    use DimensionFormVariance as V;
    match form {
        V::None => "",
        V::A => "A",
        V::B => "B",
        V::C => "C",
        V::Cd => "CD",
        V::D => "D",
        V::E => "E",
        V::Ef => "EF",
        V::F => "F",
        V::Fg => "FG",
        V::G => "G",
        V::H => "H",
        V::Js => "JS",
        V::J => "J",
        V::K => "K",
        V::M => "M",
        V::N => "N",
        V::P => "P",
        V::R => "R",
        V::S => "S",
        V::T => "T",
        V::U => "U",
        V::V => "V",
        V::X => "X",
        V::Y => "Y",
        V::Z => "Z",
        V::Za => "ZA",
        V::Zb => "ZB",
        V::Zc => "ZC",
        // The port enum carries one extra tail member that OCCT's
        // `DimensionFormVariance` does not define.
        V::Zd => "",
    }
}

/// Discriminant -> `DimensionFormVariance` (OCCT enum order).
pub fn form_variance_from_code(code: i32) -> DimensionFormVariance {
    use DimensionFormVariance as V;
    match code {
        1 => V::A,
        2 => V::B,
        3 => V::C,
        4 => V::Cd,
        5 => V::D,
        6 => V::E,
        7 => V::Ef,
        8 => V::F,
        9 => V::Fg,
        10 => V::G,
        11 => V::H,
        12 => V::Js,
        13 => V::J,
        14 => V::K,
        15 => V::M,
        16 => V::N,
        17 => V::P,
        18 => V::R,
        19 => V::S,
        20 => V::T,
        21 => V::U,
        22 => V::V,
        23 => V::X,
        24 => V::Y,
        25 => V::Z,
        26 => V::Za,
        27 => V::Zb,
        28 => V::Zc,
        29 => V::Zd,
        _ => V::None,
    }
}

/// Discriminant -> `DimensionGrade` (OCCT enum order).
pub fn grade_from_code(code: i32) -> DimensionGrade {
    use DimensionGrade as G;
    match code {
        0 => G::IT01,
        1 => G::IT0,
        2 => G::IT1,
        3 => G::IT2,
        4 => G::IT3,
        5 => G::IT4,
        6 => G::IT5,
        7 => G::IT6,
        8 => G::IT7,
        9 => G::IT8,
        10 => G::IT9,
        11 => G::IT10,
        12 => G::IT11,
        13 => G::IT12,
        14 => G::IT13,
        15 => G::IT14,
        16 => G::IT15,
        17 => G::IT16,
        18 => G::IT17,
        _ => G::IT18,
    }
}
