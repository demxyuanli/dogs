//! Dimension modifier / class-of-tolerance tables (`cxx:309-678`, `:1076-1195`).

use super::enums::{DimensionFormVariance, DimensionGrade, DimensionModif};

/// Parse one descriptive modifier string (`GetDimModifiers` body, `cxx:321-438`).
pub fn parse_dim_modifier(modif_str: &str) -> Option<DimensionModif> {
    match modif_str {
        "controlled radius" => Some(DimensionModif::ControlledRadius),
        "square" => Some(DimensionModif::Square),
        "statistical" => Some(DimensionModif::StatisticalTolerance),
        "continuous feature" => Some(DimensionModif::ContinuousFeature),
        "two point size" => Some(DimensionModif::TwoPointSize),
        "local size defined by a sphere" => Some(DimensionModif::LocalSizeDefinedBySphere),
        "least squares association criteria" => {
            Some(DimensionModif::LeastSquaresAssociationCriterion)
        }
        "maximum inscribed association criteria" => {
            Some(DimensionModif::MaximumInscribedAssociation)
        }
        "minimum circumscribed association criteria" => {
            Some(DimensionModif::MinimumCircumscribedAssociation)
        }
        "circumference diameter calculated size" => Some(DimensionModif::CircumferenceDiameter),
        "area diameter calculated size" => Some(DimensionModif::AreaDiameter),
        "volume diameter calculated size" => Some(DimensionModif::VolumeDiameter),
        "maximum rank order size" => Some(DimensionModif::MaximumSize),
        "minimum rank order size" => Some(DimensionModif::MinimumSize),
        "average rank order size" => Some(DimensionModif::AverageSize),
        "median rank order size" => Some(DimensionModif::MedianSize),
        "mid range rank order size" => Some(DimensionModif::MidRangeSize),
        "range rank order size" => Some(DimensionModif::RangeOfSizes),
        "any part of the feature" => Some(DimensionModif::AnyRestrictedPortionOfFeature),
        "any cross section" => Some(DimensionModif::AnyCrossSection),
        "specific fixed cross section" => Some(DimensionModif::SpecificFixedCrossSection),
        "common tolerance" => Some(DimensionModif::CommonTolerance),
        "free state condition" => Some(DimensionModif::FreeStateCondition),
        _ => None,
    }
}

/// `GetDimModifiers` over a list of description strings (`cxx:309-444`).
pub fn get_dim_modifiers(descriptions: &[String]) -> Vec<DimensionModif> {
    let mut out = Vec::new();
    for d in descriptions {
        if let Some(m) = parse_dim_modifier(d) {
            out.push(m);
        }
    }
    out
}

/// `GetDimClassOfTolerance` form-variance letter (`cxx:448-678` subset).
pub fn form_variance_from_letter(letter: &str) -> DimensionFormVariance {
    match letter.to_ascii_lowercase().as_str() {
        "a" => DimensionFormVariance::A,
        "b" => DimensionFormVariance::B,
        "c" => DimensionFormVariance::C,
        "cd" => DimensionFormVariance::Cd,
        "d" => DimensionFormVariance::D,
        "e" => DimensionFormVariance::E,
        "ef" => DimensionFormVariance::Ef,
        "f" => DimensionFormVariance::F,
        "fg" => DimensionFormVariance::Fg,
        "g" => DimensionFormVariance::G,
        "h" => DimensionFormVariance::H,
        "js" => DimensionFormVariance::Js,
        "j" => DimensionFormVariance::J,
        "k" => DimensionFormVariance::K,
        "m" => DimensionFormVariance::M,
        "n" => DimensionFormVariance::N,
        "p" => DimensionFormVariance::P,
        "r" => DimensionFormVariance::R,
        "s" => DimensionFormVariance::S,
        "t" => DimensionFormVariance::T,
        "u" => DimensionFormVariance::U,
        "v" => DimensionFormVariance::V,
        "x" => DimensionFormVariance::X,
        "y" => DimensionFormVariance::Y,
        "z" => DimensionFormVariance::Z,
        "za" => DimensionFormVariance::Za,
        "zb" => DimensionFormVariance::Zb,
        "zc" => DimensionFormVariance::Zc,
        "zd" => DimensionFormVariance::Zd,
        _ => DimensionFormVariance::None,
    }
}

/// ISO grade string -> enum (`cxx` IT table).
pub fn grade_from_name(name: &str) -> DimensionGrade {
    match name.to_ascii_uppercase().as_str() {
        "IT01" => DimensionGrade::IT01,
        "IT0" => DimensionGrade::IT0,
        "IT1" => DimensionGrade::IT1,
        "IT2" => DimensionGrade::IT2,
        "IT3" => DimensionGrade::IT3,
        "IT4" => DimensionGrade::IT4,
        "IT5" => DimensionGrade::IT5,
        "IT6" => DimensionGrade::IT6,
        "IT7" => DimensionGrade::IT7,
        "IT8" => DimensionGrade::IT8,
        "IT9" => DimensionGrade::IT9,
        "IT10" => DimensionGrade::IT10,
        "IT11" => DimensionGrade::IT11,
        "IT12" => DimensionGrade::IT12,
        "IT13" => DimensionGrade::IT13,
        "IT14" => DimensionGrade::IT14,
        "IT15" => DimensionGrade::IT15,
        "IT16" => DimensionGrade::IT16,
        "IT17" => DimensionGrade::IT17,
        "IT18" => DimensionGrade::IT18,
        _ => DimensionGrade::None,
    }
}

/// `GetLimitsAndFits` name parts (`cxx:1076+`) — returns (form, grade) labels.
pub fn limits_and_fits_names(
    hole: bool,
    form: DimensionFormVariance,
    grade: DimensionGrade,
) -> (String, String) {
    let form_s = match form {
        DimensionFormVariance::None => "",
        DimensionFormVariance::A => "a",
        DimensionFormVariance::B => "b",
        DimensionFormVariance::C => "c",
        DimensionFormVariance::Cd => "cd",
        DimensionFormVariance::D => "d",
        DimensionFormVariance::E => "e",
        DimensionFormVariance::Ef => "ef",
        DimensionFormVariance::F => "f",
        DimensionFormVariance::Fg => "fg",
        DimensionFormVariance::G => "g",
        DimensionFormVariance::H => "h",
        DimensionFormVariance::Js => "js",
        DimensionFormVariance::J => "j",
        DimensionFormVariance::K => "k",
        DimensionFormVariance::M => "m",
        DimensionFormVariance::N => "n",
        DimensionFormVariance::P => "p",
        DimensionFormVariance::R => "r",
        DimensionFormVariance::S => "s",
        DimensionFormVariance::T => "t",
        DimensionFormVariance::U => "u",
        DimensionFormVariance::V => "v",
        DimensionFormVariance::X => "x",
        DimensionFormVariance::Y => "y",
        DimensionFormVariance::Z => "z",
        DimensionFormVariance::Za => "za",
        DimensionFormVariance::Zb => "zb",
        DimensionFormVariance::Zc => "zc",
        DimensionFormVariance::Zd => "zd",
    };
    let form_s = if hole {
        form_s.to_ascii_uppercase()
    } else {
        form_s.to_string()
    };
    let grade_s = match grade {
        DimensionGrade::None => String::new(),
        DimensionGrade::IT01 => "01".into(),
        DimensionGrade::IT0 => "0".into(),
        DimensionGrade::IT1 => "1".into(),
        DimensionGrade::IT2 => "2".into(),
        DimensionGrade::IT3 => "3".into(),
        DimensionGrade::IT4 => "4".into(),
        DimensionGrade::IT5 => "5".into(),
        DimensionGrade::IT6 => "6".into(),
        DimensionGrade::IT7 => "7".into(),
        DimensionGrade::IT8 => "8".into(),
        DimensionGrade::IT9 => "9".into(),
        DimensionGrade::IT10 => "10".into(),
        DimensionGrade::IT11 => "11".into(),
        DimensionGrade::IT12 => "12".into(),
        DimensionGrade::IT13 => "13".into(),
        DimensionGrade::IT14 => "14".into(),
        DimensionGrade::IT15 => "15".into(),
        DimensionGrade::IT16 => "16".into(),
        DimensionGrade::IT17 => "17".into(),
        DimensionGrade::IT18 => "18".into(),
    };
    (form_s, grade_s)
}
