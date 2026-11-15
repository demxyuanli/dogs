//! `XCAFDoc::AttributeInfo` (`XCAFDoc.cxx:251-650`).
//!
//! Without a full `TDF_Attribute` RTTI table the port formats the flattened
//! [`crate::xcaf_doc::label::LabelData`] fields that correspond to the OCCT
//! attribute kinds handled in `AttributeInfo`.

use super::attrs::dim_tol::DgtAttr;
use super::label::{LabelData, XcafDocument};

/// Format attribute summary for a label (`XCAFDoc::AttributeInfo` control flow).
pub fn attribute_info(doc: &XcafDocument, lab: usize) -> String {
    let Some(l) = doc.get(lab) else {
        return String::new();
    };
    attribute_info_data(doc, lab, l)
}

fn attribute_info_data(doc: &XcafDocument, lab: usize, l: &LabelData) -> String {
    let mut parts = Vec::new();

    if let Some(ref_l) = l.shape_ref {
        parts.push(format!("Shape Instance Link ==> {}", doc.entry(ref_l)));
    } else if !l.shape_users.is_empty() {
        let refs: Vec<_> = l.shape_users.iter().map(|&u| doc.entry(u)).collect();
        parts.push(format!("Shape Instance Link <== ({})", refs.join(", ")));
    }

    for (i, link) in l.color_links.iter().enumerate() {
        if let Some(c) = link {
            let kind = match i {
                0 => "Generic Color Link",
                1 => "Surface Color Link",
                _ => "Curve Color Link",
            };
            parts.push(format!("{kind} ==> {}", doc.entry(*c)));
        }
    }

    if let Some(mat) = l.material_link {
        parts.push(format!("Material Link ==> {}", doc.entry(mat)));
    }

    if l.is_assembly {
        parts.push("is assembly".into());
    }
    if l.invisible {
        parts.push("invisible".into());
    }
    if let Some(v) = l.volume {
        parts.push(format!("{v}"));
    }
    if let Some(a) = l.area {
        parts.push(format!("{a}"));
    }
    if let Some((x, y, z)) = l.centroid {
        parts.push(format!("({x} , {y} , {z})"));
    }
    if let Some(c) = l.color_attr {
        parts.push(format!(
            "Color ({}, {}, {}, {})",
            c.r, c.g, c.b, c.a
        ));
    }
    if let Some(ref m) = l.material_attr {
        if m.density == 0.0 {
            parts.push(m.name.clone());
        } else {
            parts.push(format!("{}(density={}g/cu sm)", m.name, m.density));
        }
    }
    if let Some(ref dgt) = l.dgt {
        parts.push(format_dgt(dgt));
    }
    if let Some(ref name) = l.name {
        parts.push(name.clone());
    }
    if let Some(ref u) = l.length_unit_name {
        if let Some(v) = l.length_unit_value {
            parts.push(format!("{v} {u}"));
        }
    }
    if l.shape.is_some() {
        if let Some(s) = &l.shape {
            parts.push(format!("{:?}", s.shape_type()));
            if !s.location().is_identity() {
                parts.push("(located)".into());
            }
        }
    }

    let _ = lab;
    parts.join("; ")
}

fn format_dgt(dgt: &DgtAttr) -> String {
    match dgt {
        DgtAttr::DimTol(d) if d.kind < 20 => {
            let v1 = d.values.first().copied().unwrap_or(0.0);
            let v2 = d.values.get(1).copied().unwrap_or(0.0);
            format!("Diameter (ValueRange[{v1},{v2}])")
        }
        DgtAttr::DimTol(d) => {
            let name = dimtol_kind_name(d.kind);
            let v = d.values.first().copied().unwrap_or(0.0);
            format!("{name} (Value={v})")
        }
        DgtAttr::Dimension(_) => "Dimension".into(),
        DgtAttr::Datum(d) => d
            .name
            .clone()
            .unwrap_or_else(|| "Datum".into()),
        DgtAttr::GeomTolerance(_) => "GeomTolerance".into(),
    }
}

fn dimtol_kind_name(kind: i32) -> &'static str {
    match kind {
        21 => "GeoTolAndGeoTolWthDatRefAndModGeoTolAndPosTol_1",
        22 => "GeoTolAndGeoTolWthDatRefAndModGeoTolAndPosTol_2",
        23 => "GeoTolAndGeoTolWthDatRefAndModGeoTolAndPosTol_3",
        24 => "AngularityTolerance",
        25 => "CircularRunoutTolerance",
        26 => "CoaxialityTolerance",
        27 => "ConcentricityTolerance",
        28 => "ParallelismTolerance",
        29 => "PerpendicularityTolerance",
        30 => "SymmetryTolerance",
        31 => "TotalRunoutTolerance",
        35 => "ModifiedGeometricTolerance_1",
        36 => "ModifiedGeometricTolerance_2",
        37 => "ModifiedGeometricTolerance_3",
        38 => "CylindricityTolerance",
        39 => "FlatnessTolerance",
        40 => "LineProfileTolerance",
        41 => "PositionTolerance",
        42 => "RoundnessTolerance",
        43 => "StraightnessTolerance",
        44 => "SurfaceProfileTolerance",
        _ => "DimTol",
    }
}
