//! `STEPConstruct_ValidationProps` (`STEPConstruct_ValidationProps.cxx`).
//!
//! Property-definition inventory for area / volume / centroid without a live
//! WorkSession entity graph. Full `FindTarget` / `AddProp` WS attach stays
//! UNPORTED where cited.

use std::collections::HashMap;

use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;

/// One validation property candidate (`LoadProps` inventory).
#[derive(Debug, Clone, Default)]
pub struct ValidationProp {
    pub prop_def_id: usize,
    pub name: String,
    pub description: Option<String>,
    pub kind: ValidationPropKind,
    pub real_value: Option<f64>,
    pub point: Option<(f64, f64, f64)>,
    pub of_shape: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ValidationPropKind {
    #[default]
    Unknown,
    Volume,
    Area,
    Centroid,
}

/// `STEPConstruct_ValidationProps` table stand-in.
#[derive(Debug, Clone, Default)]
pub struct ValidationProps {
    pub props: Vec<ValidationProp>,
}

impl ValidationProps {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.props.clear();
    }

    pub fn nb_props(&self) -> usize {
        self.props.len()
    }

    /// `LoadProps` (`cxx` LoadProps walk): scan PROPERTY_DEFINITION /
    /// MEASURE_REPRESENTATION_ITEM chains for area/volume/centroid names.
    pub fn load_props(&mut self, records: &HashMap<usize, Record>) -> bool {
        self.props.clear();
        for (&id, rec) in records {
            let ty = type_upper(&rec.type_name);
            if ty != "PROPERTY_DEFINITION" && !ty.contains("PROPERTY_DEFINITION") {
                // Complex bodies may embed PROPERTY_DEFINITION.
                if !rec
                    .members
                    .iter()
                    .any(|(t, _)| type_upper(t) == "PROPERTY_DEFINITION")
                {
                    continue;
                }
            }
            let name = req_str(rec.args.first().map(String::as_str));
            let desc = rec
                .args
                .get(1)
                .map(|s| req_str(Some(s.as_str())))
                .filter(|s| !s.is_empty());
            let of_shape = opt_ref(rec.args.get(2).map(String::as_str));
            let kind = classify_prop_name(&name);
            if kind == ValidationPropKind::Unknown {
                continue;
            }
            let mut prop = ValidationProp {
                prop_def_id: id,
                name,
                description: desc,
                kind,
                real_value: None,
                point: None,
                of_shape,
            };
            // Follow sharings via records that reference this PD.
            fill_prop_values(records, id, &mut prop);
            self.props.push(prop);
        }
        !self.props.is_empty()
    }

    /// `GetPropReal` (`cxx`) — first matching real for kind.
    pub fn get_prop_real(&self, kind: ValidationPropKind) -> Option<f64> {
        self.props
            .iter()
            .find(|p| p.kind == kind)
            .and_then(|p| p.real_value)
    }

    /// `GetPropPnt` (`cxx`) — centroid point.
    pub fn get_prop_pnt(&self) -> Option<(f64, f64, f64)> {
        self.props
            .iter()
            .find(|p| p.kind == ValidationPropKind::Centroid)
            .and_then(|p| p.point)
    }
}

fn classify_prop_name(name: &str) -> ValidationPropKind {
    let n = name.to_ascii_lowercase();
    if n.contains("volume") {
        ValidationPropKind::Volume
    } else if n.contains("area") || n.contains("surface") {
        ValidationPropKind::Area
    } else if n.contains("centroid") || n.contains("centre of gravity") || n.contains("center of gravity")
    {
        ValidationPropKind::Centroid
    } else {
        ValidationPropKind::Unknown
    }
}

fn fill_prop_values(records: &HashMap<usize, Record>, pd_id: usize, prop: &mut ValidationProp) {
    for (&id, rec) in records {
        let refs = collect_top_refs(rec);
        if !refs.contains(&pd_id) {
            continue;
        }
        let ty = type_upper(&rec.type_name);
        if ty.contains("PROPERTY_DEFINITION_REPRESENTATION")
            || ty.contains("SHAPE_DEFINITION_REPRESENTATION")
        {
            for &repr in &refs {
                if repr == pd_id {
                    continue;
                }
                scrape_repr_items(records, repr, prop);
            }
        }
        if id != pd_id {
            scrape_measure_literal(rec, prop);
        }
    }
}

fn scrape_repr_items(records: &HashMap<usize, Record>, repr: usize, prop: &mut ValidationProp) {
    let Some(rec) = records.get(&repr) else {
        return;
    };
    let items = crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str));
    for item in items {
        if let Some(irec) = records.get(&item) {
            scrape_measure_literal(irec, prop);
            // Cartesian point for centroid.
            if type_upper(&irec.type_name).contains("CARTESIAN_POINT") {
                let coords: Vec<f64> = irec
                    .args
                    .iter()
                    .filter_map(|a| {
                        let t = a.trim();
                        if t.starts_with('(') {
                            None
                        } else {
                            t.parse().ok()
                        }
                    })
                    .collect();
                // CARTESIAN_POINT('name', (x,y,z))
                if let Some(list) = irec.args.get(1) {
                    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
                    let vals: Vec<f64> = inner
                        .split(',')
                        .filter_map(|s| s.trim().parse().ok())
                        .collect();
                    if vals.len() >= 3 {
                        prop.point = Some((vals[0], vals[1], vals[2]));
                    }
                } else if coords.len() >= 3 {
                    prop.point = Some((coords[0], coords[1], coords[2]));
                }
            }
        }
    }
}

fn scrape_measure_literal(rec: &Record, prop: &mut ValidationProp) {
    for a in &rec.args {
        if let Ok(v) = a.trim().parse::<f64>() {
            prop.real_value = Some(v);
            return;
        }
        if let Some(v) = measure_paren_value(a) {
            prop.real_value = Some(v);
            return;
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            if let Ok(v) = a.trim().parse::<f64>() {
                prop.real_value = Some(v);
                return;
            }
            if let Some(v) = measure_paren_value(a) {
                prop.real_value = Some(v);
                return;
            }
        }
    }
}

fn measure_paren_value(arg: &str) -> Option<f64> {
    let open = arg.find('(')?;
    let close = arg.rfind(')')?;
    arg[open + 1..close].trim().parse().ok()
}

fn collect_top_refs(rec: &Record) -> Vec<usize> {
    let mut out = crate::step::dim_tol::parse_util::collect_refs_in_args(&rec.args);
    for (_, margs) in &rec.members {
        out.extend(crate::step::dim_tol::parse_util::collect_refs_in_args(margs));
    }
    out.sort_unstable();
    out.dedup();
    out
}
